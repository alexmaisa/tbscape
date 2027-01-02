"""Load mosdepth region BED, per-base BED(.gz), and summary outputs into TBScape models."""

from __future__ import annotations

from collections import Counter
from pathlib import Path

from tbscape.coverage_auditor import summarize_per_base_depths
from tbscape.models import CoverageProfileInput, SampleAuditInput
from tbscape.parsers import InputParseError
from tbscape.rules_loader import RulesBundle
from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    MAX_TEXT_BYTES,
    is_finite_float,
    iter_lines_bounded,
    read_text_bounded,
    safe_child_path,
    validate_sample_id,
)

_MTBC_CHROMS = {"Chromosome", "NC_000962.3", "AL123456.3", "total"}


def _parse_finite_float(raw: str, path: Path, label: str) -> float:
    try:
        val = float(raw)
    except ValueError as exc:
        raise InputParseError(f"Invalid {label} in {path}: {raw!r}") from exc
    if not is_finite_float(val):
        raise InputParseError(f"Non-finite {label} in {path}: {raw!r}")
    return val


def parse_mosdepth_summary(path: Path) -> float | None:
    """Return whole-chromosome mean depth from a mosdepth summary tabular file."""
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
        if chrom in _MTBC_CHROMS:
            return _parse_finite_float(parts[3].strip(), path, "mean depth")
    return None


def _subtract_masks(
    start_1: int, end_1: int, masks: list[tuple[int, int]]
) -> list[tuple[int, int]]:
    """Subtract sorted 1-based inclusive mask intervals from [start_1, end_1]."""
    segments: list[tuple[int, int]] = []
    cur = start_1
    for m_start, m_end in masks:
        if m_end < cur:
            continue
        if m_start > end_1:
            break
        if m_start > cur:
            segments.append((cur, m_start - 1))
        cur = max(cur, m_end + 1)
        if cur > end_1:
            break
    if cur <= end_1:
        segments.append((cur, end_1))
    return segments


def compute_masked_median_depth(
    per_base_path: Path,
    mask_intervals: list[tuple[int, int, str]],
) -> float | None:
    """Compute exact weighted median depth across unmasked coordinates."""
    sorted_masks = sorted((s, e) for s, e, _ in mask_intervals)
    hist: Counter[int] = Counter()
    total_bases = 0
    try:
        for raw_line in iter_lines_bounded(per_base_path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise InputParseError(f"Malformed per-base BED line in {per_base_path}: {line}")
            s1 = int(parts[1]) + 1
            e1 = int(parts[2])
            depth = int(round(_parse_finite_float(parts[3], per_base_path, "per-base depth")))
            if e1 < s1:
                continue
            for seg_s, seg_e in _subtract_masks(s1, e1, sorted_masks):
                length = seg_e - seg_s + 1
                hist[depth] += length
                total_bases += length
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth per-base file {per_base_path}: {exc}") from exc

    if total_bases == 0:
        return None
    low_idx = (total_bases - 1) // 2
    high_idx = total_bases // 2
    cumulative = 0
    low_val: int | None = None
    high_val: int | None = None
    for depth in sorted(hist):
        cumulative += hist[depth]
        if low_val is None and cumulative > low_idx:
            low_val = depth
        if high_val is None and cumulative > high_idx:
            high_val = depth
            break
    if low_val is None or high_val is None:
        return None
    return (low_val + high_val) / 2.0


def parse_mosdepth_per_base(
    path: Path,
    rules: RulesBundle,
    genome_median_depth: float | None,
) -> list[CoverageProfileInput]:
    """Parse mosdepth per-base BED(.gz) using 50-bp sliding windows over core CDS loci."""
    flank_bp = int(rules.thresholds["deletion_audit"]["flank_size_bp"])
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
            if parts[0].strip() not in _MTBC_CHROMS:
                continue
            s1 = int(parts[1]) + 1
            e1 = int(parts[2])
            depth = _parse_finite_float(parts[3], path, "per-base depth")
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

    profiles: list[CoverageProfileInput] = []
    for gene, cds_s, cds_e, _, _ in locus_specs:
        up_ratio = (
            (up_sums[gene] / up_lens[gene]) / genome_median_depth if up_lens[gene] > 0 else None
        )
        dn_ratio = (
            (dn_sums[gene] / dn_lens[gene]) / genome_median_depth if dn_lens[gene] > 0 else None
        )
        overlaps_probe = any(p_s <= cds_e and p_e >= cds_s for p_s, p_e in probe_intervals)
        prof = summarize_per_base_depths(
            gene=gene,
            depths=cds_depths[gene],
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
    """Parse a mosdepth regions BED file into CoverageProfileInput records.

    Preserves missing median depth without coercing to zero. Region-level mean
    depth flags severe locus-wide drops conservatively; flanked intervals emit a
    warning noting reduced sensitivity for short-gene CDS deletions.
    """
    try:
        lines = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES).splitlines()
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth regions BED {path}: {exc}") from exc

    profiles: list[CoverageProfileInput] = []
    for raw_line in lines:
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 5:
            raise InputParseError(f"Malformed mosdepth regions BED line in {path}: {line}")
        start_0 = int(parts[1])
        end_1 = int(parts[2])
        interval_len = end_1 - start_0
        gene = parts[3].split("|", 1)[0].strip()
        locus_mean = _parse_finite_float(parts[4], path, "region depth")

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
                    "use mtb_loci_cds_h37rv.bed or per-base BED for short-gene deletion sensitivity"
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
    profiles.sort(key=lambda item: item.gene)
    return profiles


def attach_mosdepth_to_sample(
    sample: SampleAuditInput,
    mosdepth_dir: Path,
    low_depth_ratio: float = 0.15,
    complete_cds_fraction: float = 0.80,
    rules: RulesBundle | None = None,
) -> SampleAuditInput:
    """Attach matching mosdepth summary, per-base BED(.gz), or regions BED safely."""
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
            mean_depth = parse_mosdepth_summary(cand)
            break

    median_depth = sample.qc.median_depth
    profiles = list(sample.coverage_profiles)

    per_base_rel_candidates = (
        (f"{safe_id}.per-base.bed.gz",),
        (f"{safe_id}.per-base.bed",),
        ("per_base", f"{safe_id}.per-base.bed.gz"),
        ("per_base", f"{safe_id}.per-base.bed"),
    )
    used_per_base = False
    if rules is not None:
        for parts in per_base_rel_candidates:
            cand = safe_child_path(mosdepth_dir, *parts)
            if cand is not None and cand.is_file():
                masked_median = compute_masked_median_depth(cand, rules.mask_intervals)
                if masked_median is not None:
                    median_depth = masked_median
                profiles.extend(
                    parse_mosdepth_per_base(
                        cand,
                        rules=rules,
                        genome_median_depth=median_depth,
                    )
                )
                used_per_base = True
                break

    if not used_per_base:
        region_rel_candidates = (
            (f"{safe_id}.bed",),
            (f"{safe_id}.regions.bed",),
            ("regions", f"{safe_id}.bed"),
        )
        for parts in region_rel_candidates:
            cand = safe_child_path(mosdepth_dir, *parts)
            if cand is not None and cand.is_file():
                profiles.extend(
                    parse_mosdepth_regions(
                        cand,
                        genome_median_depth=median_depth,
                        low_depth_ratio=low_depth_ratio,
                        complete_cds_fraction=complete_cds_fraction,
                        rules=rules,
                    )
                )
                break

    updated_qc = sample.qc.model_copy(
        update={"mean_depth": mean_depth, "median_depth": median_depth}
    )
    return sample.model_copy(update={"qc": updated_qc, "coverage_profiles": profiles})
