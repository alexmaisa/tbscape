"""Companion VCF read-level quality parser and variant enrichment for TBScape."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from tbscape.coverage_auditor import DEFAULT_MTBC_CHROMS
from tbscape.models import RawVariantInput, SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.rules_loader import RulesBundle
from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    InputParseError,
    is_finite_float,
    iter_lines_bounded,
    safe_child_path,
    validate_sample_id,
)

_OXIDATIVE_SUBS = {("G", "T"), ("C", "A")}
_MISSING_TOKENS = {"", ".", "na", "n/a"}


def normalize_consequence(raw_type: str) -> str:
    """Map SnpEff/TB-Profiler consequence labels to canonical TBScape categories."""
    lowered = raw_type.lower()
    if "large_deletion" in lowered or "ablation" in lowered or "exon_loss" in lowered:
        return "large_deletion"
    if "frameshift" in lowered:
        return "frameshift"
    if "stop_gained" in lowered or "nonsense" in lowered:
        return "stop_gained"
    if "start_lost" in lowered or "initiator_codon" in lowered:
        return "start_lost"
    if "synonymous" in lowered:
        return "synonymous"
    if "upstream" in lowered or "promoter" in lowered:
        return "promoter"
    if "intergenic" in lowered or "downstream" in lowered:
        return "intergenic"
    if "non_coding" in lowered or "rrna" in lowered:
        return "non_coding"
    if "inframe" in lowered:
        return "inframe_indel"
    return "missense"


def _safe_float(raw: str | None) -> float | None:
    if raw is None or raw.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        val = float(raw)
    except ValueError:
        return None
    return val if is_finite_float(val) else None


def _safe_int(raw: str | None) -> int | None:
    if raw is None or raw.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        return int(raw)
    except ValueError:
        try:
            fval = float(raw)
            return int(round(fval)) if is_finite_float(fval) else None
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
        ao = _safe_int(_pick_alt_value(info.get("AD_ALT"), alt_idx))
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


def _allowed_mtbc_chroms(rules: RulesBundle | None) -> frozenset[str]:
    if rules is None:
        return DEFAULT_MTBC_CHROMS
    aliases = rules.nomenclature_aliases.get("chromosome_aliases") or []
    canonical = str(rules.nomenclature_aliases.get("canonical_chromosome", "NC_000962.3"))
    return frozenset({canonical, *(str(a) for a in aliases)})


def _build_vcf_index(
    vcf_path: Path,
    minor_upper_vaf: float,
    allowed_chroms: frozenset[str] = DEFAULT_MTBC_CHROMS,
) -> tuple[dict[tuple[int, str, str], dict[str, Any]], set[int], int, int]:
    """Index companion VCF records by (pos, ref, alt) and compute 8-oxoG SNP counts."""
    exact_index: dict[tuple[int, str, str], dict[str, Any]] = {}
    pos_index: set[int] = set()
    minor_snps = 0
    minor_gt_ca = 0

    for raw_line in iter_lines_bounded(vcf_path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
        if not raw_line or raw_line.startswith("#"):
            continue
        parts = raw_line.rstrip("\n").split("\t")
        if len(parts) < 8:
            continue
        if parts[0].strip() not in allowed_chroms:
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
    for field_name in (
        "qual", "mean_mq", "mean_bq", "dp", "ad_alt", "strand_fwd_alt", "strand_rev_alt"
    ):
        if getattr(raw, field_name) is None and metrics[field_name] is not None:
            updates[field_name] = metrics[field_name]
    if raw.vaf is None and metrics["vaf"] is not None:
        vaf_val = float(metrics["vaf"])
        if 0.0 <= vaf_val <= 1.0:
            updates["vaf"] = vaf_val
        elif 1.0 < vaf_val <= 1.05:
            updates["vaf"] = 1.0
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
        vcf_path,
        minor_upper_vaf=minor_upper,
        allowed_chroms=_allowed_mtbc_chroms(rules),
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


def _vcf_sample_stem(path: Path) -> str:
    name = path.name
    raw_stem = name[:-7] if name.lower().endswith(".vcf.gz") else path.stem
    try:
        return validate_sample_id(raw_stem)
    except ValueError as exc:
        raise InputParseError(f"Invalid VCF sample identifier in {path}: {exc}") from exc


def parse_vcf_file(path: Path) -> SampleAuditInput:
    """Parse a VCF or VCF.gz file, splitting multi-allelic ALTs and preserving None."""
    sample_id = _vcf_sample_stem(path)
    variants: list[RawVariantInput] = []
    saw_header = False
    try:
        for raw_line in iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#CHROM"):
                saw_header = True
                continue
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 8:
                raise InputParseError(f"Malformed VCF record in {path}: {line}")
            chrom, pos_s, _vid, ref, alt_raw, qual_raw, _flt, info_raw = parts[:8]
            info = parse_vcf_info(info_raw)
            fmt = parse_vcf_format(parts[8], parts[9]) if len(parts) >= 10 else {}
            gene = info.get("GENE") or info.get("gene") or ""
            if not gene:
                continue
            pos = _safe_int(pos_s)
            who_raw = info.get("WHO_GROUP")
            who_grp = _safe_int(who_raw)
            if (
                who_raw is not None
                and who_raw.strip().lower() not in _MISSING_TOKENS
                and (who_grp is None or not (1 <= who_grp <= 5))
            ):
                raise InputParseError(f"Invalid WHO_GROUP in {path}: {who_raw!r}")
            for alt_idx, single_alt in enumerate(alt_raw.split(",")):
                if single_alt == "." or not single_alt:
                    continue
                metrics = extract_vcf_record_metrics(qual_raw, info, fmt, alt_idx=alt_idx)
                vaf = metrics["vaf"]
                if vaf is not None:
                    vaf_f = float(vaf)
                    if vaf_f < 0.0 or vaf_f > 1.05:
                        raise InputParseError(f"Invalid VAF in {path}: {vaf!r}")
                    vaf = min(vaf_f, 1.0)
                variants.append(
                    RawVariantInput(
                        chrom=chrom, pos=pos, ref=ref, alt=single_alt, gene=gene,
                        locus_tag=info.get("LOCUS_TAG"),
                        input_notation=info.get("HGVS") or info.get("CHANGE"),
                        who_hgvs=info.get("WHO_HGVS"),
                        consequence=normalize_consequence(info.get("CONSEQUENCE", "missense")),
                        vaf=vaf, dp=metrics["dp"], ad_alt=metrics["ad_alt"],
                        qual=metrics["qual"], mean_bq=metrics["mean_bq"],
                        mean_mq=metrics["mean_mq"],
                        strand_fwd_alt=metrics["strand_fwd_alt"],
                        strand_rev_alt=metrics["strand_rev_alt"],
                        who_group=who_grp, source_tool="vcf",
                    )
                )
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        if isinstance(exc, InputParseError):
            raise
        raise InputParseError(f"Unreadable VCF file {path}: {exc}") from exc

    if not saw_header:
        raise InputParseError(f"Missing #CHROM header line in VCF: {path}")

    return SampleAuditInput(
        sample_id=sample_id,
        qc=SampleQCInput(),
        variants=variants,
        metadata=SampleMetadata(accession_id=sample_id),
    )


def find_companion_vcf(sample_id: str, vcf_dir: Path) -> Path | None:
    """Locate a matching companion VCF(.gz) for sample_id safely inside vcf_dir."""
    try:
        safe_id = validate_sample_id(sample_id)
    except ValueError:
        return None
    for name in (f"{safe_id}.vcf", f"{safe_id}.vcf.gz"):
        cand = safe_child_path(vcf_dir, name)
        if cand is not None and cand.is_file():
            return cand
    return None
