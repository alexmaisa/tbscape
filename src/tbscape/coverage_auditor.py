"""Sample QC gating and targeted sliding-window large deletion auditing."""

from __future__ import annotations

import math
from collections import Counter
from pathlib import Path

from tbscape.models import (
    CoverageProfileInput,
    DeletionCall,
    DeletionConfidence,
    QCStatus,
    SampleQCInput,
)
from tbscape.rules_loader import RulesBundle
from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    InputParseError,
    is_finite_float,
    iter_lines_bounded,
)

DEFAULT_MTBC_CHROMS = frozenset(
    {"NC_000962.3", "AL123456.3", "Chromosome", "gi|448814763|ref|NC_000962.3|",
     "MT_H37RV_BSD_V1", "chr1"}
)


def subtract_masks(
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
    allowed_chroms: frozenset[str] | set[str] | None = None,
) -> float | None:
    """Compute exact weighted median depth across unmasked MTBC coordinates."""
    chroms = allowed_chroms if allowed_chroms is not None else DEFAULT_MTBC_CHROMS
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
            if parts[0].strip() not in chroms:
                continue
            s1 = int(parts[1]) + 1
            e1 = int(parts[2])
            raw_depth = float(parts[3])
            if not is_finite_float(raw_depth) or raw_depth < 0.0:
                raise InputParseError(
                    f"Invalid per-base depth in {per_base_path}: {parts[3]!r}"
                )
            depth = int(round(raw_depth))
            if e1 < s1:
                continue
            for seg_s, seg_e in subtract_masks(s1, e1, sorted_masks):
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


def evaluate_sample_qc(
    qc: SampleQCInput, rules: RulesBundle
) -> tuple[QCStatus, int, str]:
    """Evaluate sample-level QC status without coercing missing values to zero."""
    cfg = rules.thresholds["qc"]
    pass_depth = float(cfg["pass_median_depth"])
    caution_depth = float(cfg["caution_median_depth"])
    pass_breadth = float(cfg["pass_breadth_10x_pct"])
    caution_breadth = float(cfg["caution_breadth_10x_pct"])
    min_mtbc = float(cfg["min_kraken_mtbc_pct"])

    if qc.kraken2_mtbc_pct is None:
        kraken_status = "NOT_PROVIDED"
        kraken_ok = True
    elif qc.kraken2_mtbc_pct >= min_mtbc:
        kraken_status = "CLEAN_MTBC"
        kraken_ok = True
    else:
        kraken_status = "CONTAMINATED"
        kraken_ok = False

    if qc.median_depth is None or qc.breadth_10x_pct is None or not kraken_ok:
        return "FAIL_QC", 0, kraken_status

    if qc.median_depth >= pass_depth and qc.breadth_10x_pct >= pass_breadth:
        return "PASS", 1, kraken_status

    if qc.median_depth >= caution_depth and qc.breadth_10x_pct >= caution_breadth:
        return "LOW_DEPTH_CAUTION", 0, kraken_status

    return "FAIL_QC", 0, kraken_status


def summarize_per_base_depths(
    gene: str,
    depths: list[float],
    genome_median_depth: float,
    rules: RulesBundle,
    flank_upstream_ratio: float | None = None,
    flank_downstream_ratio: float | None = None,
    sv_corroborated: bool = False,
) -> CoverageProfileInput:
    """Compute sliding-window coverage summary from per-base depths for a CDS."""
    cfg = rules.thresholds["deletion_audit"]
    win_size = int(cfg["window_size_bp"])
    step = int(cfg["window_step_bp"])
    low_ratio = float(cfg["low_depth_ratio"])
    sub_upper = float(cfg["subclonal_upper_ratio"])

    if not depths or genome_median_depth <= 0:
        return CoverageProfileInput(
            gene=gene,
            locus_mean_depth=None,
            cds_bases_below_0_15_ratio_pct=None,
            longest_low_depth_block_bp=None,
            longest_subclonal_block_bp=None,
            flank_upstream_ratio=flank_upstream_ratio,
            flank_downstream_ratio=flank_downstream_ratio,
            sv_corroborated=sv_corroborated,
        )

    ratios = [d / genome_median_depth for d in depths]
    low_count = sum(1 for r in ratios if r < low_ratio)
    sub_count = sum(1 for r in ratios if low_ratio <= r < sub_upper)
    n_bases = len(depths)

    def _longest_block(predicate_values: list[bool]) -> int:
        best = 0
        run_start: int | None = None
        last_start = max(0, n_bases - win_size)
        starts = list(range(0, last_start + 1, step))
        if not starts or starts[-1] != last_start:
            starts.append(last_start)
        for idx in starts:
            end = min(n_bases, idx + win_size)
            window = predicate_values[idx:end]
            all_hit = bool(window) and (sum(window) / len(window)) >= 0.8
            if all_hit:
                if run_start is None:
                    run_start = idx
                best = max(best, end - run_start)
            else:
                run_start = None
        return best

    low_flags = [r < low_ratio for r in ratios]
    sub_flags = [low_ratio <= r < sub_upper for r in ratios]

    return CoverageProfileInput(
        gene=gene,
        locus_mean_depth=sum(depths) / n_bases,
        cds_bases_below_0_15_ratio_pct=100.0 * low_count / n_bases,
        cds_bases_subclonal_ratio_pct=100.0 * sub_count / n_bases,
        longest_low_depth_block_bp=_longest_block(low_flags),
        longest_subclonal_block_bp=_longest_block(sub_flags),
        flank_upstream_ratio=flank_upstream_ratio,
        flank_downstream_ratio=flank_downstream_ratio,
        sv_corroborated=sv_corroborated,
    )


def audit_deletion_profile(
    profile: CoverageProfileInput,
    qc_status: QCStatus,
    genome_median_depth: float | None,
    rules: RulesBundle,
) -> DeletionCall:
    """Classify targeted large deletion strictly gated on sample QC status."""
    overlaps_probe = (
        profile.overlaps_probe_window
        if profile.overlaps_probe_window is not None
        else profile.overlaps_codons_311_319
    )

    # Non-Negotiable Invariant 4: never call deletions on FAIL_QC / < 15.0x samples.
    if qc_status == "FAIL_QC":
        return DeletionCall(
            gene=profile.gene,
            classification="NONE",
            confidence="NOT_APPLICABLE",
            overlaps_probe_window=overlaps_probe,
            note="Deletion calling disabled because sample failed QC gate",
        )

    cfg = rules.thresholds["deletion_audit"]
    pass_depth = float(rules.thresholds["qc"]["pass_median_depth"])
    complete_pct = float(cfg["complete_deletion_cds_fraction"]) * 100.0
    raw_cutoff = float(cfg["complete_deletion_raw_depth_cutoff"])
    flank_min = float(cfg["flank_intact_min_ratio"])
    partial_min_bp = int(cfg["partial_deletion_min_bp"])
    partial_min_frac = float(cfg["partial_deletion_min_cds_fraction"])
    subclonal_min_bp = int(cfg["subclonal_deletion_min_bp"])

    locus = rules.loci.get(profile.gene)
    cds_len = int(locus["length_bp"]) if locus else (
        (profile.cds_end_1based - profile.cds_start_1based + 1)
        if profile.cds_start_1based is not None and profile.cds_end_1based is not None
        else 0
    )

    low_ratio = float(cfg["low_depth_ratio"])
    raw_fallback_ok = (
        genome_median_depth is not None
        and genome_median_depth >= pass_depth
        and profile.locus_mean_depth is not None
        and profile.locus_mean_depth < raw_cutoff
        and (
            profile.cds_bases_below_0_15_ratio_pct is None
            or (profile.locus_mean_depth / genome_median_depth) < low_ratio
        )
    )
    is_complete = (
        profile.cds_bases_below_0_15_ratio_pct is not None
        and profile.cds_bases_below_0_15_ratio_pct >= complete_pct
    ) or raw_fallback_ok
    if is_complete:
        flank_up = profile.flank_upstream_ratio
        flank_dn = profile.flank_downstream_ratio
        low_ratio = float(cfg["low_depth_ratio"])
        locus_start = int(locus["start"]) if locus else profile.cds_start_1based
        locus_end = int(locus["end"]) if locus else profile.cds_end_1based
        overlaps_mask = bool(
            locus_start is not None
            and locus_end is not None
            and any(
                m_start <= locus_end and m_end >= locus_start
                for m_start, m_end, _ in rules.mask_intervals
            )
        )
        flanks_intact = (
            flank_up is not None
            and flank_dn is not None
            and flank_up >= flank_min
            and flank_dn >= flank_min
        )
        notes: list[str] = []
        if qc_status == "LOW_DEPTH_CAUTION":
            notes.append("LOW_DEPTH_CAUTION")
        if flanks_intact or profile.sv_corroborated:
            conf: DeletionConfidence = "HIGH_CONFIDENCE"
        elif flank_up is None or flank_dn is None:
            conf = "MODERATE_CONFIDENCE"
            notes.append("REGION_MEAN_NO_FLANK_DATA")
        elif not overlaps_mask and flank_up < low_ratio and flank_dn < low_ratio:
            conf = "MODERATE_CONFIDENCE"
            notes.append("MULTI_KB_DELETION_SPANNING_FLANKS")
        else:
            conf = "CHECK_LOW_MAPPABILITY"
        return DeletionCall(
            gene=profile.gene,
            classification="COMPLETE_GENE_DELETION",
            confidence=conf,
            overlaps_probe_window=overlaps_probe,
            note=";".join(notes),
        )

    partial_threshold = max(partial_min_bp, math.ceil(cds_len * partial_min_frac))
    if (
        profile.longest_low_depth_block_bp is not None
        and profile.longest_low_depth_block_bp >= partial_threshold
    ):
        conf = "HIGH_CONFIDENCE" if profile.sv_corroborated else "MODERATE_CONFIDENCE"
        note = "LOW_DEPTH_CAUTION" if qc_status == "LOW_DEPTH_CAUTION" else ""
        return DeletionCall(
            gene=profile.gene,
            classification="PARTIAL_LARGE_DELETION",
            confidence=conf,
            overlaps_probe_window=overlaps_probe,
            note=note,
        )

    if (
        profile.longest_subclonal_block_bp is not None
        and profile.longest_subclonal_block_bp >= subclonal_min_bp
    ):
        return DeletionCall(
            gene=profile.gene,
            classification="SUBCLONAL_DELETION_CANDIDATE",
            confidence="MANUAL_IGV_REVIEW_REQUIRED",
            overlaps_probe_window=overlaps_probe,
            note="Flag only; do not auto-upgrade to resistant without breakpoint support",
        )

    return DeletionCall(
        gene=profile.gene,
        classification="NONE",
        confidence="NOT_APPLICABLE",
        overlaps_probe_window=overlaps_probe,
        note=profile.region_note,
    )
