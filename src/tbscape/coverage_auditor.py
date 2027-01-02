"""Sample QC gating and targeted sliding-window large deletion auditing."""

from __future__ import annotations

import math

from tbscape._depth_stats import (
    DEFAULT_GENOME_LENGTH_BP,
    DEFAULT_MTBC_CHROMS,
    compute_masked_depth_stats,
    compute_masked_median_depth,
    mask_overlap_fraction,
    record_non_overlapping_interval,
    subtract_masks,
)
from tbscape.models import (
    CoverageProfileInput,
    DeletionCall,
    DeletionConfidence,
    QCStatus,
    SampleQCInput,
)
from tbscape.rules_loader import RulesBundle

__all__ = [
    "DEFAULT_GENOME_LENGTH_BP",
    "DEFAULT_MTBC_CHROMS",
    "audit_deletion_profile",
    "compute_masked_depth_stats",
    "compute_masked_median_depth",
    "evaluate_sample_qc",
    "mask_overlap_fraction",
    "record_non_overlapping_interval",
    "subtract_masks",
    "summarize_per_base_depths",
]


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


def _longest_trimmed_block(
    predicate_values: list[bool], win_size: int, step: int
) -> tuple[int, int | None, int | None]:
    """Return (length, start_idx, end_idx_inclusive) trimmed to actual hit bases (B-03)."""
    n_bases = len(predicate_values)
    best_len = 0
    best_s: int | None = None
    best_e: int | None = None
    run_start: int | None = None
    run_end = 0
    last_start = max(0, n_bases - win_size)
    starts = list(range(0, last_start + 1, step))
    if not starts or starts[-1] != last_start:
        starts.append(last_start)

    def _flush(rs: int, re: int) -> None:
        nonlocal best_len, best_s, best_e
        hits = [i for i in range(rs, re) if predicate_values[i]]
        if not hits:
            return
        act_s, act_e = hits[0], hits[-1]
        act_len = act_e - act_s + 1
        if act_len > best_len:
            best_len, best_s, best_e = act_len, act_s, act_e

    for idx in starts:
        end = min(n_bases, idx + win_size)
        window = predicate_values[idx:end]
        if window and (sum(window) / len(window)) >= 0.8:
            if run_start is None:
                run_start = idx
            run_end = end
        elif run_start is not None:
            _flush(run_start, run_end)
            run_start = None
    if run_start is not None:
        _flush(run_start, run_end)
    return best_len, best_s, best_e


def summarize_per_base_depths(
    gene: str,
    depths: list[float],
    genome_median_depth: float,
    rules: RulesBundle,
    flank_upstream_ratio: float | None = None,
    flank_downstream_ratio: float | None = None,
    sv_corroborated: bool = False,
    cds_start_1based: int | None = None,
    cds_end_1based: int | None = None,
) -> CoverageProfileInput:
    """Compute trimmed sliding-window coverage summary from per-base depths for a CDS."""
    cfg = rules.thresholds["deletion_audit"]
    win_size = int(cfg["window_size_bp"])
    step = int(cfg["window_step_bp"])
    low_ratio = float(cfg["low_depth_ratio"])
    sub_upper = float(cfg["subclonal_upper_ratio"])

    if not depths or genome_median_depth <= 0:
        return CoverageProfileInput(
            gene=gene,
            cds_start_1based=cds_start_1based,
            cds_end_1based=cds_end_1based,
            locus_mean_depth=None,
            cds_bases_below_0_15_ratio_pct=None,
            longest_low_depth_block_bp=None,
            longest_subclonal_block_bp=None,
            flank_upstream_ratio=flank_upstream_ratio,
            flank_downstream_ratio=flank_downstream_ratio,
            sv_corroborated=sv_corroborated,
        )

    ratios = [d / genome_median_depth for d in depths]
    low_flags = [r < low_ratio for r in ratios]
    sub_flags = [low_ratio <= r < sub_upper for r in ratios]
    n_bases = len(depths)
    low_len, low_s_off, low_e_off = _longest_trimmed_block(low_flags, win_size, step)
    sub_len, _sub_s, _sub_e = _longest_trimmed_block(sub_flags, win_size, step)
    low_start_1 = (
        cds_start_1based + low_s_off
        if cds_start_1based is not None and low_s_off is not None
        else None
    )
    low_end_1 = (
        cds_start_1based + low_e_off
        if cds_start_1based is not None and low_e_off is not None
        else None
    )
    return CoverageProfileInput(
        gene=gene,
        cds_start_1based=cds_start_1based,
        cds_end_1based=cds_end_1based,
        locus_mean_depth=sum(depths) / n_bases,
        cds_bases_below_0_15_ratio_pct=100.0 * sum(low_flags) / n_bases,
        cds_bases_subclonal_ratio_pct=100.0 * sum(sub_flags) / n_bases,
        longest_low_depth_block_bp=low_len,
        longest_low_depth_start_1based=low_start_1,
        longest_low_depth_end_1based=low_end_1,
        longest_subclonal_block_bp=sub_len,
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
    """Classify targeted large deletion with fraction-based mask checks."""
    overlaps_probe = (
        profile.overlaps_probe_window
        if profile.overlaps_probe_window is not None
        else profile.overlaps_codons_311_319
    )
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
    mask_max_frac = float(cfg["mask_overlap_max_fraction"])
    low_ratio = float(cfg["low_depth_ratio"])

    locus = rules.loci.get(profile.gene)
    cds_len = (
        int(locus["length_bp"])
        if locus
        else (
            (profile.cds_end_1based - profile.cds_start_1based + 1)
            if profile.cds_start_1based is not None and profile.cds_end_1based is not None
            else 0
        )
    )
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
        flank_up, flank_dn = profile.flank_upstream_ratio, profile.flank_downstream_ratio
        locus_s = int(locus["start"]) if locus else profile.cds_start_1based
        locus_e = int(locus["end"]) if locus else profile.cds_end_1based
        overlaps_mask = (
            locus_s is not None
            and locus_e is not None
            and mask_overlap_fraction(locus_s, locus_e, rules.mask_intervals) >= mask_max_frac
        )
        flanks_intact = (
            flank_up is not None and flank_dn is not None
            and flank_up >= flank_min and flank_dn >= flank_min
        )
        notes = ["LOW_DEPTH_CAUTION"] if qc_status == "LOW_DEPTH_CAUTION" else []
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
        blk_s = profile.longest_low_depth_start_1based
        blk_e = profile.longest_low_depth_end_1based
        p_masked = (
            blk_s is not None
            and blk_e is not None
            and mask_overlap_fraction(blk_s, blk_e, rules.mask_intervals) >= mask_max_frac
        )
        notes = ["LOW_DEPTH_CAUTION"] if qc_status == "LOW_DEPTH_CAUTION" else []
        if p_masked:
            conf = "CHECK_LOW_MAPPABILITY"
            notes.append("PARTIAL_DELETION_OVERLAPS_MASKED_REGION")
        else:
            conf = "HIGH_CONFIDENCE" if profile.sv_corroborated else "MODERATE_CONFIDENCE"
        return DeletionCall(
            gene=profile.gene,
            classification="PARTIAL_LARGE_DELETION",
            confidence=conf,
            overlaps_probe_window=overlaps_probe,
            note=";".join(notes),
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
