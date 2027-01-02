"""Load mosdepth region BED, per-base BED(.gz), and summary outputs into TBScape models."""

from __future__ import annotations

from pathlib import Path

from tbscape.coverage_auditor import (
    DEFAULT_GENOME_LENGTH_BP,
    DEFAULT_MTBC_CHROMS,
    compute_masked_depth_stats,
    compute_masked_median_depth,
    record_non_overlapping_interval,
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
    "compute_masked_depth_stats",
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


def _genome_length(rules: RulesBundle | None = None) -> int:
    if rules is not None and "genome_length_bp" in rules.loci_doc:
        return int(rules.loci_doc["genome_length_bp"])
    return DEFAULT_GENOME_LENGTH_BP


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
    """Parse mosdepth per-base BED(.gz) with strict bounds/overlap checks (S-01)."""
    flank_bp = int(rules.thresholds["deletion_audit"]["flank_size_bp"])
    low_ratio = float(rules.thresholds["deletion_audit"]["low_depth_ratio"])
    allowed_chroms = _allowed_mtbc_chroms(rules)
    genome_len = _genome_length(rules)
    if genome_median_depth is None or genome_median_depth <= 0:
        return []

    locus_specs: list[tuple[str, int, int, int, int]] = []
    for gene in sorted(rules.loci):
        locus = rules.loci[gene]
        cds_s, cds_e = int(locus["start"]), int(locus["end"])
        fl_up_s = max(1, cds_s - flank_bp)
        fl_dn_e = min(genome_len, cds_e + flank_bp)
        locus_specs.append((gene, cds_s, cds_e, fl_up_s, fl_dn_e))

    probe_by_gene: dict[str, list[tuple[int, int]]] = {}
    for assay_cfg in rules.diagnostic_panels.get("assays", {}).values():
        for target in assay_cfg.get("targets", []):
            gene = str(target["gene"])
            probe_by_gene.setdefault(gene, []).append(
                (int(target["genomic_start_1based"]), int(target["genomic_end_1based"]))
            )

    cds_depths: dict[str, list[float]] = {
        gene: [0.0] * (cds_e - cds_s + 1) for gene, cds_s, cds_e, _, _ in locus_specs
    }
    probe_low_hit: dict[str, bool] = {gene: False for gene, *_ in locus_specs}
    up_sums: dict[str, float] = {gene: 0.0 for gene, *_ in locus_specs}
    up_lens: dict[str, int] = {gene: 0 for gene, *_ in locus_specs}
    dn_sums: dict[str, float] = {gene: 0.0 for gene, *_ in locus_specs}
    dn_lens: dict[str, int] = {gene: 0 for gene, *_ in locus_specs}
    low_cutoff = genome_median_depth * low_ratio
    seen_starts: dict[str, list[int]] = {}
    seen_ends: dict[str, list[int]] = {}

    try:
        for raw_line in iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise InputParseError(f"Malformed per-base BED line in {path}: {line}")
            chrom = parts[0].strip()
            if chrom not in allowed_chroms:
                continue
            s0, e1 = int(parts[1]), int(parts[2])
            record_non_overlapping_interval(
                seen_starts.setdefault(chrom, []),
                seen_ends.setdefault(chrom, []),
                s0,
                e1,
                path,
                genome_length_bp=genome_len,
            )
            depth = _parse_nonneg_float(parts[3], path, "per-base depth")
            s1 = s0 + 1
            for gene, cds_s, cds_e, fl_up_s, fl_dn_e in locus_specs:
                if e1 < fl_up_s or s1 > fl_dn_e:
                    continue
                ov_s, ov_e = max(s1, cds_s), min(e1, cds_e)
                if ov_s <= ov_e:
                    arr = cds_depths[gene]
                    for pos in range(ov_s, ov_e + 1):
                        arr[pos - cds_s] = depth
                if depth < low_cutoff:
                    for p_s, p_e in probe_by_gene.get(gene, ()):
                        if max(s1, p_s) <= min(e1, p_e):
                            probe_low_hit[gene] = True
                            break
                if s1 < cds_s:
                    u_s, u_e = max(s1, fl_up_s), min(e1, cds_s - 1)
                    if u_s <= u_e:
                        n = u_e - u_s + 1
                        up_sums[gene] += depth * n
                        up_lens[gene] += n
                if e1 > cds_e:
                    d_s, d_e = max(s1, cds_e + 1), min(e1, fl_dn_e)
                    if d_s <= d_e:
                        n = d_e - d_s + 1
                        dn_sums[gene] += depth * n
                        dn_lens[gene] += n
    except InputParseError:
        raise
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth per-base file {path}: {exc}") from exc

    profiles: list[CoverageProfileInput] = []
    for gene, cds_s, cds_e, _, _ in locus_specs:
        up_ratio = (
            (up_sums[gene] / up_lens[gene]) / genome_median_depth if up_lens[gene] > 0 else None
        )
        dn_ratio = (
            (dn_sums[gene] / dn_lens[gene]) / genome_median_depth if dn_lens[gene] > 0 else None
        )
        prof = summarize_per_base_depths(
            gene=gene,
            depths=cds_depths[gene],
            genome_median_depth=genome_median_depth,
            rules=rules,
            flank_upstream_ratio=up_ratio,
            flank_downstream_ratio=dn_ratio,
            cds_start_1based=cds_s,
            cds_end_1based=cds_e,
        )
        profiles.append(prof.model_copy(update={"overlaps_probe_window": probe_low_hit[gene]}))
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
    genome_len = _genome_length(rules)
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
            start_0, end_1 = int(parts[1]), int(parts[2])
            if start_0 < 0 or end_1 <= start_0 or end_1 > genome_len:
                raise InputParseError(
                    f"Region interval out of bounds [0, {genome_len}] in {path}: {line}"
                )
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
    except InputParseError:
        raise
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth regions BED {path}: {exc}") from exc
    profiles.sort(key=lambda item: item.gene)
    return profiles


def attach_mosdepth_to_sample(
    sample: SampleAuditInput,
    mosdepth_dir: Path,
    low_depth_ratio: float = 0.15,
    complete_cds_fraction: float = 0.80,
    rules: RulesBundle | None = None,
    allow_degraded_region_bed: bool = False,
) -> SampleAuditInput:
    """Attach mosdepth outputs safely; reject degraded regions.bed unless explicitly allowed."""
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
    breadth_10x = sample.qc.breadth_10x_pct
    by_gene: dict[str, CoverageProfileInput] = {p.gene: p for p in sample.coverage_profiles}
    sample_warnings = set(sample.sample_warnings)
    degraded_region_bed = sample.degraded_region_bed
    exec_flags = dict(sample.execution_flags)

    per_base_rel_candidates = (
        (f"{safe_id}.per-base.bed.gz",),
        (f"{safe_id}.per-base.bed",),
        ("per_base", f"{safe_id}.per-base.bed.gz"),
        ("per_base", f"{safe_id}.per-base.bed"),
    )
    used_per_base = False
    if rules is not None:
        allowed_chroms = _allowed_mtbc_chroms(rules)
        min_frac = float(rules.thresholds["deletion_audit"]["min_unmasked_bed_coverage_fraction"])
        genome_len = _genome_length(rules)
        for parts in per_base_rel_candidates:
            cand = safe_child_path(mosdepth_dir, *parts)
            if cand is not None and cand.is_file():
                masked_median, pb_breadth, is_incomplete = compute_masked_depth_stats(
                    cand,
                    rules.mask_intervals,
                    genome_length_bp=genome_len,
                    min_unmasked_fraction=min_frac,
                    allowed_chroms=allowed_chroms,
                )
                if masked_median is not None:
                    median_depth = masked_median
                if pb_breadth is not None and (breadth_10x is None or not is_incomplete):
                    breadth_10x = pb_breadth
                if is_incomplete:
                    sample_warnings.add("INCOMPLETE_PER_BASE_BED")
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
                if not allow_degraded_region_bed:
                    raise InputParseError(
                        f"Degraded regions BED ({cand.name}) found for {safe_id} without "
                        "per-base.bed.gz. Supply per-base.bed.gz or pass "
                        "--allow-degraded-region-bed explicitly."
                    )
                for prof in parse_mosdepth_regions(
                    cand,
                    genome_median_depth=median_depth,
                    low_depth_ratio=low_depth_ratio,
                    complete_cds_fraction=complete_cds_fraction,
                    rules=rules,
                ):
                    by_gene[prof.gene] = prof
                sample_warnings.add("PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED")
                degraded_region_bed = True
                exec_flags["allow_degraded_region_bed"] = True
                break

    updated_qc = sample.qc.model_copy(
        update={
            "mean_depth": mean_depth,
            "median_depth": median_depth,
            "breadth_10x_pct": breadth_10x,
        }
    )
    deduped = [by_gene[gene] for gene in sorted(by_gene)]
    return sample.model_copy(
        update={
            "qc": updated_qc,
            "coverage_profiles": deduped,
            "sample_warnings": sorted(sample_warnings),
            "degraded_region_bed": degraded_region_bed,
            "execution_flags": exec_flags,
        }
    )
