"""Companion VCF read-level quality parser and variant enrichment for TBScape."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from tbscape._hgvs_utils import verify_vcf_allele_matches_hgvs
from tbscape._vcf_metrics import (
    MAX_ALLELE_LEN,
    MAX_ALTS_PER_RECORD,
    canonical_trim_allele,
    extract_vcf_record_metrics,
    parse_vcf_format,
    parse_vcf_info,
    safe_nonneg_int,
    split_multiallelic_info_tag,
)
from tbscape.coverage_auditor import DEFAULT_MTBC_CHROMS
from tbscape.models import RawVariantInput, SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.rules_loader import RulesBundle
from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    InputParseError,
    iter_lines_bounded,
    safe_child_path,
    validate_sample_id,
)

__all__ = [
    "attach_vcf_quality_to_sample",
    "extract_vcf_record_metrics",
    "find_companion_vcf",
    "normalize_consequence",
    "parse_vcf_file",
    "parse_vcf_format",
    "parse_vcf_info",
]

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


def _allowed_mtbc_chroms(rules: RulesBundle | None) -> frozenset[str]:
    if rules is None:
        return DEFAULT_MTBC_CHROMS
    aliases = rules.nomenclature_aliases.get("chromosome_aliases") or []
    canonical = str(rules.nomenclature_aliases.get("canonical_chromosome", "NC_000962.3"))
    return frozenset({canonical, *(str(a) for a in aliases)})


def _validate_alts_and_len(ref: str, alts: list[str], vcf_path: Path) -> None:
    if len(alts) > MAX_ALTS_PER_RECORD:
        raise InputParseError(
            f"VCF record in {vcf_path} exceeds MAX_ALTS_PER_RECORD ({MAX_ALTS_PER_RECORD})."
        )
    if len(ref) > MAX_ALLELE_LEN or any(len(a) > MAX_ALLELE_LEN for a in alts):
        raise InputParseError(
            f"VCF allele in {vcf_path} exceeds MAX_ALLELE_LEN ({MAX_ALLELE_LEN})."
        )


def _is_filter_failed(flt_raw: str) -> bool:
    cleaned = flt_raw.strip()
    return cleaned not in ("", ".", "PASS")


def _build_vcf_index(
    vcf_path: Path,
    minor_upper_vaf: float,
    allowed_chroms: frozenset[str] = DEFAULT_MTBC_CHROMS,
) -> tuple[
    dict[tuple[int, str, str], dict[str, Any]],
    dict[int, list[tuple[int, str, str, dict[str, Any]]]],
    dict[str, int],
]:
    """Index companion VCF records using canonical trimmed alleles and 8-oxoG stats."""
    exact_index: dict[tuple[int, str, str], dict[str, Any]] = {}
    pos_records: dict[int, list[tuple[int, str, str, dict[str, Any]]]] = {}
    oxo = {
        "minor_snps": 0,
        "minor_gt_ca": 0,
        "orient_seen": 0,
        "orient_biased": 0,
    }

    for raw_line in iter_lines_bounded(vcf_path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
        if not raw_line or raw_line.startswith("#"):
            continue
        parts = raw_line.rstrip("\n").split("\t")
        if len(parts) < 8:
            continue
        if parts[0].strip() not in allowed_chroms:
            continue
        pos = safe_nonneg_int(parts[1])
        if pos is None or pos < 1:
            continue
        ref = parts[3]
        alts = parts[4].split(",")
        _validate_alts_and_len(ref, alts, vcf_path)
        qual_raw = parts[5]
        filter_failed = _is_filter_failed(parts[6])
        info = parse_vcf_info(parts[7])
        fmt = parse_vcf_format(parts[8], parts[9]) if len(parts) >= 10 else {}
        n_alts = len(alts)

        for alt_idx, alt in enumerate(alts):
            if alt == "." or not alt:
                continue
            metrics = extract_vcf_record_metrics(qual_raw, info, fmt, alt_idx, n_alts=n_alts)
            metrics["vcf_filter_failed"] = filter_failed
            t_pos, t_ref, t_alt = canonical_trim_allele(pos, ref, alt)
            exact_index[(t_pos, t_ref, t_alt)] = metrics
            pos_records.setdefault(pos, []).append((t_pos, t_ref, t_alt, metrics))
            if t_pos != pos:
                pos_records.setdefault(t_pos, []).append((t_pos, t_ref, t_alt, metrics))

            # Exclude failed-FILTER records from the 8-oxoG sample caution tally.
            if filter_failed:
                continue
            if len(t_ref) == 1 and len(t_alt) == 1:
                dp = metrics["dp"]
                ao = metrics["ad_alt"]
                if dp is not None and dp > 0 and ao is not None:
                    obs_vaf = ao / dp
                    if 0.0 < obs_vaf < minor_upper_vaf:
                        oxo["minor_snps"] += 1
                        if (t_ref, t_alt) in _OXIDATIVE_SUBS:
                            oxo["minor_gt_ca"] += 1
                            f1r2 = metrics.get("f1r2_alt")
                            f2r1 = metrics.get("f2r1_alt")
                            if f1r2 is not None and f2r1 is not None and (f1r2 + f2r1) > 0:
                                oxo["orient_seen"] += 1
                                # Classic 8-oxoG artifact bias: G>T in F2R1, C>A in F1R2.
                                major_cnt = f2r1 if t_ref == "G" else f1r2
                                if (major_cnt / (f1r2 + f2r1)) >= 0.70:
                                    oxo["orient_biased"] += 1

    return exact_index, pos_records, oxo


def _enrich_variant(
    raw: RawVariantInput,
    metrics: dict[str, Any],
    include_filtered_vcf: bool = False,
) -> RawVariantInput:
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
    if metrics.get("vcf_filter_failed") and not include_filtered_vcf:
        updates["vcf_filter_failed"] = True
    return raw.model_copy(update=updates) if updates else raw


def attach_vcf_quality_to_sample(
    sample: SampleAuditInput,
    vcf_path: Path,
    rules: RulesBundle | None = None,
    include_filtered_vcf: bool = False,
) -> SampleAuditInput:
    """Enrich sample variants with exact trimmed VCF metrics and orientation-aware 8-oxoG."""
    het_cfg = rules.thresholds.get("heteroresistance", {}) if rules is not None else {}
    minor_upper = float(het_cfg.get("major_min_vaf", 0.20))
    min_gt_ca = int(het_cfg.get("oxidative_damage_min_minor_gt_ca", 10))
    min_gt_ca_frac = float(het_cfg.get("oxidative_damage_min_gt_ca_fraction", 0.70))

    exact_idx, pos_records, oxo = _build_vcf_index(
        vcf_path,
        minor_upper_vaf=minor_upper,
        allowed_chroms=_allowed_mtbc_chroms(rules),
    )

    warnings = set(sample.sample_warnings)
    if (
        oxo["minor_gt_ca"] >= min_gt_ca
        and oxo["minor_snps"] > 0
        and (oxo["minor_gt_ca"] / oxo["minor_snps"]) >= min_gt_ca_frac
    ):
        if oxo["orient_seen"] > 0:
            if (oxo["orient_biased"] / oxo["orient_seen"]) >= 0.70:
                warnings.add("OXIDATIVE_DAMAGE_SAMPLE_CAUTION")
        else:
            warnings.add("OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION")

    enriched_variants: list[RawVariantInput] = []
    for var in sample.variants:
        if var.pos is not None and var.ref and var.alt:
            t_key = canonical_trim_allele(var.pos, var.ref, var.alt)
            if t_key in exact_idx:
                enriched_variants.append(
                    _enrich_variant(var, exact_idx[t_key], include_filtered_vcf)
                )
                continue
            if var.pos in pos_records or t_key[0] in pos_records:
                warnings.add("VCF_COMPLEX_RECORD_UNMATCHED")
            enriched_variants.append(var)
            continue

        if var.pos is not None and (not var.ref or not var.alt):
            cands = pos_records.get(var.pos, [])
            if cands and rules is not None:
                verified = [
                    rec
                    for rec in cands
                    if verify_vcf_allele_matches_hgvs(
                        var.gene, var.who_hgvs or var.input_notation, rec[0], rec[1], rec[2], rules
                    )
                ]
                if len(verified) == 1:
                    enriched_variants.append(
                        _enrich_variant(var, verified[0][3], include_filtered_vcf)
                    )
                    continue
            if cands:
                warnings.add("VCF_ENRICHMENT_SKIPPED_MISSING_REF_ALT")
        enriched_variants.append(var)

    exec_flags = dict(sample.execution_flags)
    if include_filtered_vcf:
        exec_flags["include_filtered_vcf"] = True
        warnings.add("VCF_FILTER_BYPASSED")

    return sample.model_copy(
        update={
            "variants": enriched_variants,
            "sample_warnings": sorted(warnings),
            "execution_flags": exec_flags,
        }
    )


def _vcf_sample_stem(path: Path) -> str:
    name = path.name
    raw_stem = name[:-7] if name.lower().endswith(".vcf.gz") else path.stem
    try:
        return validate_sample_id(raw_stem)
    except ValueError as exc:
        raise InputParseError(f"Invalid VCF sample identifier in {path}: {exc}") from exc


def parse_vcf_file(path: Path, include_filtered_vcf: bool = False) -> SampleAuditInput:
    """Parse a VCF(.gz) file with FILTER enforcement, allele bounds, and tag splitting."""
    sample_id = _vcf_sample_stem(path)
    variants: list[RawVariantInput] = []
    sample_warnings: set[str] = set()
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
            chrom, pos_s, _vid, ref, alt_raw, qual_raw, flt_raw, info_raw = parts[:8]
            alts = alt_raw.split(",")
            _validate_alts_and_len(ref, alts, path)
            filter_failed = _is_filter_failed(flt_raw)
            info = parse_vcf_info(info_raw)
            fmt = parse_vcf_format(parts[8], parts[9]) if len(parts) >= 10 else {}
            gene = info.get("GENE") or info.get("gene") or ""
            if not gene:
                continue
            pos = safe_nonneg_int(pos_s)
            n_alts = len(alts)
            for alt_idx, single_alt in enumerate(alts):
                if single_alt == "." or not single_alt:
                    continue
                who_raw, unsplit_wg = split_multiallelic_info_tag(
                    info, "WHO_GROUP", alt_idx, n_alts
                )
                hgvs_val, unsplit_hgvs = split_multiallelic_info_tag(info, "HGVS", alt_idx, n_alts)
                chg_val, unsplit_chg = split_multiallelic_info_tag(info, "CHANGE", alt_idx, n_alts)
                who_hgvs_val, unsplit_wh = split_multiallelic_info_tag(
                    info, "WHO_HGVS", alt_idx, n_alts
                )
                csq_val, unsplit_csq = split_multiallelic_info_tag(
                    info, "CONSEQUENCE", alt_idx, n_alts
                )
                if unsplit_wg or unsplit_hgvs or unsplit_chg or unsplit_wh or unsplit_csq:
                    sample_warnings.add("VCF_MULTIALLELIC_UNSPLIT_ANNOTATION")
                who_grp = safe_nonneg_int(who_raw)
                if (
                    who_raw is not None
                    and who_raw.strip().lower() not in _MISSING_TOKENS
                    and (who_grp is None or not (1 <= who_grp <= 5))
                ):
                    raise InputParseError(f"Invalid WHO_GROUP in {path}: {who_raw!r}")
                metrics = extract_vcf_record_metrics(
                    qual_raw, info, fmt, alt_idx=alt_idx, n_alts=n_alts
                )
                vaf = metrics["vaf"]
                if vaf is not None:
                    vaf_f = float(vaf)
                    if vaf_f < 0.0 or vaf_f > 1.05:
                        raise InputParseError(f"Invalid VAF in {path}: {vaf!r}")
                    vaf = min(vaf_f, 1.0)
                if filter_failed and include_filtered_vcf:
                    sample_warnings.add("VCF_FILTER_BYPASSED")
                variants.append(
                    RawVariantInput(
                        chrom=chrom, pos=pos, ref=ref, alt=single_alt, gene=gene,
                        locus_tag=info.get("LOCUS_TAG"),
                        input_notation=hgvs_val or chg_val,
                        who_hgvs=who_hgvs_val,
                        consequence=normalize_consequence(csq_val or "missense"),
                        vaf=vaf, dp=metrics["dp"], ad_alt=metrics["ad_alt"],
                        qual=metrics["qual"], mean_bq=metrics["mean_bq"],
                        mean_mq=metrics["mean_mq"],
                        strand_fwd_alt=metrics["strand_fwd_alt"],
                        strand_rev_alt=metrics["strand_rev_alt"],
                        who_group=who_grp,
                        vcf_filter_failed=(filter_failed and not include_filtered_vcf),
                        source_tool="vcf",
                    )
                )
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        if isinstance(exc, InputParseError):
            raise
        raise InputParseError(f"Unreadable VCF file {path}: {exc}") from exc

    if not saw_header:
        raise InputParseError(f"Missing #CHROM header line in VCF: {path}")

    exec_flags = {"include_filtered_vcf": True} if include_filtered_vcf else {}
    return SampleAuditInput(
        sample_id=sample_id,
        qc=SampleQCInput(),
        variants=variants,
        metadata=SampleMetadata(accession_id=sample_id),
        sample_warnings=sorted(sample_warnings),
        execution_flags=exec_flags,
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
