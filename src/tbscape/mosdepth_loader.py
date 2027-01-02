"""Load mosdepth region BED, per-base BED(.gz), and summary outputs into TBScape models."""

from __future__ import annotations

from pathlib import Path

from tbscape.coverage_auditor import (
    DEFAULT_MTBC_CHROMS,
    compute_masked_median_depth,
    subtract_masks,
    summarize_per_base_depths,
)
from tbscape.models import CoverageProfileInput, SampleAuditInput
from tbscape.rules_loader import RulesBundle
from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    MAX_TEXT_BYTES,
    InputParseError,
    is_finite_float,
    iter_lines_bounded,
    read_text_bounded,
    safe_child_path,
    validate_sample_id,
)

__all__ = [
    "attach_mosdepth_to_sample",
    "compute_masked_median_depth",
    "parse_mosdepth_per_base",
    "parse_mosdepth_regions",
    "parse_mosdepth_summary",
    "subtract_masks",
]


def _allowed_mtbc_chroms(rules: RulesBundle | None = None) -> frozenset[str]:
    if rules is None:
        return DEFAULT_MTBC_CHROMS
    aliases = rules.nomenclature_aliases.get("chromosome_aliases") or []
    canonical = str(rules.nomenclature_aliases.get("canonical_chromosome", "NC_000962.3"))
    return frozenset({canonical, *(str(a) for a in aliases)})


def _parse_nonneg_float(raw: str, path: Path, label: str) -> float:
    try:
        val = float(raw)
    except ValueError as exc:
        raise InputParseError(f"Invalid {label} in {path}: {raw!r}") from exc
    if not is_finite_float(val) or val < 0.0:
        raise InputParseError(f"Invalid {label} in {path}: {raw!r}")
    return val


def parse_mosdepth_summary(path: Path, rules: RulesBundle | None = None) -> float | None:
    """Return whole-chromosome mean depth from a mosdepth summary tabular file."""
    allowed = _allowed_mtbc_chroms(rules) | {"total"}
    try:
        lines = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES).splitlines()
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth summary {path}: {exc}") from exc

    if len(lines) < 2:
        raise InputParseError(f"Empty mosdepth summary file: {path}")

    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < 4:
            continue
        chrom = parts[0].strip()
        if chrom in allowed:
            return _parse_nonneg_float(parts[3].strip(), path, "mean depth")
    return None


def parse_mosdepth_per_base(
    path: Path,
    rules: RulesBundle,
    genome_median_depth: float | None,
) -> list[CoverageProfileInput]:
    """Parse mosdepth per-base BED(.gz) using 50-bp sliding windows over core CDS loci."""
    flank_bp = int(rules.thresholds["deletion_audit"]["flank_size_bp"])
    low_ratio = float(rules.thresholds["deletion_audit"]["low_depth_ratio"])
    allowed_chroms = _allowed_mtbc_chroms(rules)
    if genome_median_depth is None or genome_median_depth <= 0:
        return []

    locus_specs: list[tuple[str, int, int, int, int]] = []
    for gene in sorted(rules.loci):
        locus = rules.loci[gene]
        cds_s = int(locus["start"])
        cds_e = int(locus["end"])
        fl_up_s = max(1, cds_s - flank_bp)
        fl_dn_e = cds_e + flank_bp
        locus_specs.append((gene, cds_s, cds_e, fl_up_s, fl_dn_e))

    cds_depths: dict[str, list[float]] = {
        gene: [0.0] * (cds_e - cds_s + 1) for gene, cds_s, cds_e, _, _ in locus_specs
    }
    up_sums: dict[str, float] = {gene: 0.0 for gene, *_ in locus_specs}
    up_lens: dict[str, int] = {gene: 0 for gene, *_ in locus_specs}
    dn_sums: dict[str, float] = {gene: 0.0 for gene, *_ in locus_specs}
    dn_lens: dict[str, int] = {gene: 0 for gene, *_ in locus_specs}

    try:
        for raw_line in iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise InputParseError(f"Malformed per-base BED line in {path}: {line}")
            if parts[0].strip() not in allowed_chroms:
                continue
            s1 = int(parts[1]) + 1
            e1 = int(parts[2])
            depth = _parse_nonneg_float(parts[3], path, "per-base depth")
            for gene, cds_s, cds_e, fl_up_s, fl_dn_e in locus_specs:
                if e1 < fl_up_s or s1 > fl_dn_e:
                    continue
                ov_s = max(s1, cds_s)
                ov_e = min(e1, cds_e)
                if ov_s <= ov_e:
                    arr = cds_depths[gene]
                    for pos in range(ov_s, ov_e + 1):
                        arr[pos - cds_s] = depth
                if s1 < cds_s:
                    u_s = max(s1, fl_up_s)
                    u_e = min(e1, cds_s - 1)
                    if u_s <= u_e:
                        n = u_e - u_s + 1
                        up_sums[gene] += depth * n
                        up_lens[gene] += n
                if e1 > cds_e:
                    d_s = max(s1, cds_e + 1)
                    d_e = min(e1, fl_dn_e)
                    if d_s <= d_e:
                        n = d_e - d_s + 1
                        dn_sums[gene] += depth * n
                        dn_lens[gene] += n
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth per-base file {path}: {exc}") from exc

    probe_intervals: list[tuple[int, int]] = []
    for assay_cfg in rules.diagnostic_panels.get("assays", {}).values():
        for target in assay_cfg.get("targets", []):
            probe_intervals.append(
                (int(target["genomic_start_1based"]), int(target["genomic_end_1based"]))
            )

    low_cutoff = genome_median_depth * low_ratio
    profiles: list[CoverageProfileInput] = []
    for gene, cds_s, cds_e, _, _ in locus_specs:
        up_ratio = (
            (up_sums[gene] / up_lens[gene]) / genome_median_depth if up_lens[gene] > 0 else None
        )
        dn_ratio = (
            (dn_sums[gene] / dn_lens[gene]) / genome_median_depth if dn_lens[gene] > 0 else None
        )
        arr = cds_depths[gene]
        overlaps_probe = False
        for p_s, p_e in probe_intervals:
            ov_s = max(p_s, cds_s)
            ov_e = min(p_e, cds_e)
            if ov_s <= ov_e and any(arr[pos - cds_s] < low_cutoff for pos in range(ov_s, ov_e + 1)):
                overlaps_probe = True
                break
        prof = summarize_per_base_depths(
            gene=gene,
            depths=arr,
            genome_median_depth=genome_median_depth,
            rules=rules,
            flank_upstream_ratio=up_ratio,
            flank_downstream_ratio=dn_ratio,
        )
        profiles.append(
            prof.model_copy(
                update={
                    "cds_start_1based": cds_s,
                    "cds_end_1based": cds_e,
                    "overlaps_probe_window": overlaps_probe,
                }
            )
        )
    return profiles


def parse_mosdepth_regions(
    path: Path,
    genome_median_depth: float | None,
    low_depth_ratio: float = 0.15,
    complete_cds_fraction: float = 0.80,
    rules: RulesBundle | None = None,
) -> list[CoverageProfileInput]:
    """Parse a mosdepth regions BED(.gz) file into CoverageProfileInput records."""
    allowed_chroms = _allowed_mtbc_chroms(rules)
    profiles: list[CoverageProfileInput] = []
    try:
        for raw_line in iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                raise InputParseError(f"Malformed mosdepth regions BED line in {path}: {line}")
            if parts[0].strip() not in allowed_chroms:
                continue
            start_0 = int(parts[1])
            end_1 = int(parts[2])
            if end_1 < start_0:
                raise InputParseError(f"Invalid region interval in {path}: {line}")
            interval_len = end_1 - start_0
            gene = parts[3].split("|", 1)[0].strip()
            locus_mean = _parse_nonneg_float(parts[4], path, "region depth")

            ratio_below_pct: float | None = None
            if genome_median_depth is not None and genome_median_depth > 0:
                ratio = locus_mean / genome_median_depth
                ratio_below_pct = (
                    complete_cds_fraction * 100.0 if ratio < low_depth_ratio else 0.0
                )

            note = ""
            if rules is not None and gene in rules.loci:
                cds_len = int(rules.loci[gene]["length_bp"])
                if interval_len > cds_len + 500:
                    note = (
                        "FLANKED_REGION_BED: interval exceeds CDS length by >500 bp; "
                        "use mtb_loci_cds_h37rv.bed or per-base BED for short-gene sensitivity"
                    )

            profiles.append(
                CoverageProfileInput(
                    gene=gene,
                    cds_start_1based=start_0 + 1,
                    cds_end_1based=end_1,
                    locus_mean_depth=locus_mean,
                    cds_bases_below_0_15_ratio_pct=ratio_below_pct,
                    region_note=note,
                )
            )
    except (OSError, ValueError) as exc:
        if isinstance(exc, InputParseError):
            raise
        raise InputParseError(f"Unreadable mosdepth regions BED {path}: {exc}") from exc
    profiles.sort(key=lambda item: item.gene)
    return profiles


def attach_mosdepth_to_sample(
    sample: SampleAuditInput,
    mosdepth_dir: Path,
    low_depth_ratio: float = 0.15,
    complete_cds_fraction: float = 0.80,
    rules: RulesBundle | None = None,
) -> SampleAuditInput:
    """Attach matching mosdepth summary, per-base BED(.gz), or regions BED(.gz) safely."""
    try:
        safe_id = validate_sample_id(sample.sample_id)
    except ValueError as exc:
        raise InputParseError(f"Unsafe sample ID for mosdepth lookup: {exc}") from exc

    summary_rel_candidates = (
        ("summary", f"{safe_id}.tabular"),
        ("summary", f"{safe_id}.mosdepth.summary.txt"),
        (f"{safe_id}.mosdepth.summary.txt",),
    )
    mean_depth = sample.qc.mean_depth
    for parts in summary_rel_candidates:
        cand = safe_child_path(mosdepth_dir, *parts)
        if cand is not None and cand.is_file():
            mean_depth = parse_mosdepth_summary(cand, rules=rules)
            break

    median_depth = sample.qc.median_depth
    by_gene: dict[str, CoverageProfileInput] = {p.gene: p for p in sample.coverage_profiles}
    sample_warnings = set(sample.sample_warnings)

    per_base_rel_candidates = (
        (f"{safe_id}.per-base.bed.gz",),
        (f"{safe_id}.per-base.bed",),
        ("per_base", f"{safe_id}.per-base.bed.gz"),
        ("per_base", f"{safe_id}.per-base.bed"),
    )
    used_per_base = False
    if rules is not None:
        allowed_chroms = _allowed_mtbc_chroms(rules)
        for parts in per_base_rel_candidates:
            cand = safe_child_path(mosdepth_dir, *parts)
            if cand is not None and cand.is_file():
                masked_median = compute_masked_median_depth(
                    cand, rules.mask_intervals, allowed_chroms=allowed_chroms
                )
                if masked_median is not None:
                    median_depth = masked_median
                for prof in parse_mosdepth_per_base(
                    cand, rules=rules, genome_median_depth=median_depth
                ):
                    by_gene[prof.gene] = prof
                used_per_base = True
                break

    if not used_per_base:
        region_rel_candidates = (
            (f"{safe_id}.regions.bed.gz",),
            (f"{safe_id}.regions.bed",),
            (f"{safe_id}.bed",),
            ("regions", f"{safe_id}.regions.bed.gz"),
            ("regions", f"{safe_id}.regions.bed"),
            ("regions", f"{safe_id}.bed"),
        )
        for parts in region_rel_candidates:
            cand = safe_child_path(mosdepth_dir, *parts)
            if cand is not None and cand.is_file():
                for prof in parse_mosdepth_regions(
                    cand,
                    genome_median_depth=median_depth,
                    low_depth_ratio=low_depth_ratio,
                    complete_cds_fraction=complete_cds_fraction,
                    rules=rules,
                ):
                    by_gene[prof.gene] = prof
                sample_warnings.add("PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED")
                break

    updated_qc = sample.qc.model_copy(
        update={"mean_depth": mean_depth, "median_depth": median_depth}
    )
    deduped = [by_gene[gene] for gene in sorted(by_gene)]
    return sample.model_copy(
        update={
            "qc": updated_qc,
            "coverage_profiles": deduped,
            "sample_warnings": sorted(sample_warnings),
        }
    )
