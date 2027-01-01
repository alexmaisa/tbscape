"""Companion VCF read-level quality parser and variant enrichment for TBScape."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any, TextIO

from tbscape.models import RawVariantInput, SampleAuditInput
from tbscape.rules_loader import RulesBundle

_OXIDATIVE_SUBS = {("G", "T"), ("C", "A")}


def _open_vcf(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _safe_float(raw: str | None) -> float | None:
    if raw is None or raw == "" or raw == ".":
        return None
    try:
        return float(raw)
    except ValueError:
        return None


def _safe_int(raw: str | None) -> int | None:
    if raw is None or raw == "" or raw == ".":
        return None
    try:
        return int(raw)
    except ValueError:
        try:
            return int(round(float(raw)))
        except ValueError:
            return None


def parse_vcf_info(info_raw: str) -> dict[str, str]:
    """Parse a VCF INFO field string into key-value pairs."""
    info: dict[str, str] = {}
    if not info_raw or info_raw == ".":
        return info
    for item in info_raw.split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            info[key] = val
    return info


def parse_vcf_format(fmt_keys_raw: str | None, fmt_vals_raw: str | None) -> dict[str, str]:
    """Parse VCF FORMAT keys and first-sample values into a dict."""
    if not fmt_keys_raw or not fmt_vals_raw or fmt_keys_raw == "." or fmt_vals_raw == ".":
        return {}
    keys = fmt_keys_raw.split(":")
    vals = fmt_vals_raw.split(":")
    return {k: v for k, v in zip(keys, vals, strict=False)}


def _pick_alt_value(raw: str | None, alt_idx: int, offset: int = 0) -> str | None:
    if raw is None or raw == "" or raw == ".":
        return None
    parts = raw.split(",")
    target = alt_idx + offset
    if 0 <= target < len(parts):
        return parts[target]
    return None


def extract_vcf_record_metrics(
    qual_raw: str,
    info: dict[str, str],
    fmt: dict[str, str],
    alt_idx: int,
) -> dict[str, Any]:
    """Extract allele-specific read-level quality metrics from a VCF record.

    Missing values always remain None rather than being coerced to zero.
    """
    qual = _safe_float(qual_raw)
    dp = _safe_int(fmt.get("DP")) if "DP" in fmt else _safe_int(info.get("DP"))
    if dp is None:
        dp = _safe_int(info.get("DP"))

    ao = _safe_int(_pick_alt_value(fmt.get("AO"), alt_idx))
    if ao is None:
        ao = _safe_int(_pick_alt_value(info.get("AO"), alt_idx))
    if ao is None:
        ao = _safe_int(_pick_alt_value(fmt.get("AD"), alt_idx, offset=1))

    qa = _safe_float(_pick_alt_value(fmt.get("QA"), alt_idx))
    if qa is None:
        qa = _safe_float(_pick_alt_value(info.get("QA"), alt_idx))

    mean_bq = round(qa / ao, 4) if (qa is not None and ao is not None and ao > 0) else None
    if mean_bq is None:
        mean_bq = _safe_float(info.get("BQ"))

    strand_fwd_alt = _safe_int(_pick_alt_value(info.get("SAF"), alt_idx))
    strand_rev_alt = _safe_int(_pick_alt_value(info.get("SAR"), alt_idx))
    mean_mq = _safe_float(_pick_alt_value(info.get("MQM"), alt_idx))
    af = _safe_float(_pick_alt_value(info.get("AF") or info.get("VAF"), alt_idx))
    if af is None and dp is not None and dp > 0 and ao is not None:
        af = round(ao / dp, 4)

    return {
        "qual": qual,
        "dp": dp,
        "ad_alt": ao,
        "mean_bq": mean_bq,
        "strand_fwd_alt": strand_fwd_alt,
        "strand_rev_alt": strand_rev_alt,
        "mean_mq": mean_mq,
        "vaf": af,
    }


def _build_vcf_index(
    vcf_path: Path,
    minor_upper_vaf: float,
) -> tuple[dict[tuple[int, str, str], dict[str, Any]], set[int], int, int]:
    """Index companion VCF records by (pos, ref, alt) and compute 8-oxoG SNP counts."""
    exact_index: dict[tuple[int, str, str], dict[str, Any]] = {}
    pos_index: set[int] = set()
    minor_snps = 0
    minor_gt_ca = 0

    with _open_vcf(vcf_path) as handle:
        for raw_line in handle:
            if not raw_line or raw_line.startswith("#"):
                continue
            parts = raw_line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            ref = parts[3]
            alts = parts[4].split(",")
            qual_raw = parts[5]
            info = parse_vcf_info(parts[7])
            fmt = parse_vcf_format(parts[8], parts[9]) if len(parts) >= 10 else {}
            pos_index.add(pos)

            for alt_idx, alt in enumerate(alts):
                if alt == ".":
                    continue
                metrics = extract_vcf_record_metrics(qual_raw, info, fmt, alt_idx)
                exact_index[(pos, ref, alt)] = metrics
                # Generic low-VAF oxidative transversion burst tally on SNPs.
                if len(ref) == 1 and len(alt) == 1:
                    dp = metrics["dp"]
                    ao = metrics["ad_alt"]
                    if dp is not None and dp > 0 and ao is not None:
                        obs_vaf = ao / dp
                        if 0.0 < obs_vaf < minor_upper_vaf:
                            minor_snps += 1
                            if (ref.upper(), alt.upper()) in _OXIDATIVE_SUBS:
                                minor_gt_ca += 1

    return exact_index, pos_index, minor_snps, minor_gt_ca


def _enrich_variant(raw: RawVariantInput, metrics: dict[str, Any]) -> RawVariantInput:
    """Fill missing read-level fields on RawVariantInput from exact VCF metrics."""
    updates: dict[str, Any] = {}
    if raw.qual is None and metrics["qual"] is not None:
        updates["qual"] = metrics["qual"]
    if raw.mean_mq is None and metrics["mean_mq"] is not None:
        updates["mean_mq"] = metrics["mean_mq"]
    if raw.mean_bq is None and metrics["mean_bq"] is not None:
        updates["mean_bq"] = metrics["mean_bq"]
    if raw.dp is None and metrics["dp"] is not None:
        updates["dp"] = metrics["dp"]
    if raw.ad_alt is None and metrics["ad_alt"] is not None:
        updates["ad_alt"] = metrics["ad_alt"]
    if raw.strand_fwd_alt is None and metrics["strand_fwd_alt"] is not None:
        updates["strand_fwd_alt"] = metrics["strand_fwd_alt"]
    if raw.strand_rev_alt is None and metrics["strand_rev_alt"] is not None:
        updates["strand_rev_alt"] = metrics["strand_rev_alt"]
    return raw.model_copy(update=updates) if updates else raw


def attach_vcf_quality_to_sample(
    sample: SampleAuditInput,
    vcf_path: Path,
    rules: RulesBundle | None = None,
) -> SampleAuditInput:
    """Enrich annotated sample variants with exact companion VCF read-level metrics.

    Matches strictly by (pos, ref, alt). Ambiguous pos-only complex haplotype records
    are never guessed; they emit VCF_COMPLEX_RECORD_UNMATCHED and stay None.
    """
    het_cfg = rules.thresholds.get("heteroresistance", {}) if rules is not None else {}
    minor_upper = float(het_cfg.get("major_min_vaf", 0.20))
    min_gt_ca = int(het_cfg.get("oxidative_damage_min_minor_gt_ca", 10))
    min_gt_ca_frac = float(het_cfg.get("oxidative_damage_min_gt_ca_fraction", 0.70))

    exact_idx, pos_idx, minor_snps, minor_gt_ca = _build_vcf_index(
        vcf_path, minor_upper_vaf=minor_upper
    )

    warnings = set(sample.sample_warnings)
    if minor_gt_ca >= min_gt_ca and minor_snps > 0 and (minor_gt_ca / minor_snps) >= min_gt_ca_frac:
        warnings.add("OXIDATIVE_DAMAGE_SAMPLE_CAUTION")

    enriched_variants: list[RawVariantInput] = []
    for var in sample.variants:
        if var.pos is not None and var.ref and var.alt:
            key = (var.pos, var.ref, var.alt)
            if key in exact_idx:
                enriched_variants.append(_enrich_variant(var, exact_idx[key]))
                continue
            if var.pos in pos_idx:
                warnings.add("VCF_COMPLEX_RECORD_UNMATCHED")
        enriched_variants.append(var)

    return sample.model_copy(
        update={
            "variants": enriched_variants,
            "sample_warnings": sorted(warnings),
        }
    )


def find_companion_vcf(sample_id: str, vcf_dir: Path) -> Path | None:
    """Locate a matching companion VCF(.gz) for sample_id inside vcf_dir."""
    for name in (f"{sample_id}.vcf", f"{sample_id}.vcf.gz"):
        cand = vcf_dir / name
        if cand.is_file():
            return cand
    return None
