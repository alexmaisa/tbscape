"""Pure-stdlib interval masking, BED bounds validation, and depth statistics."""

from __future__ import annotations

import bisect
from collections import Counter
from pathlib import Path

from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    InputParseError,
    is_finite_float,
    iter_lines_bounded,
)

DEFAULT_GENOME_LENGTH_BP = 4_411_532
DEFAULT_MTBC_CHROMS = frozenset(
    {
        "NC_000962.3",
        "AL123456.3",
        "Chromosome",
        "gi|448814763|ref|NC_000962.3|",
        "MT_H37RV_BSD_V1",
        "chr1",
    }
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


def mask_overlap_fraction(
    start_1: int, end_1: int, mask_intervals: list[tuple[int, int, str]]
) -> float:
    """Return fraction of 1-based inclusive [start_1, end_1] covered by mask_intervals."""
    total = end_1 - start_1 + 1
    if total <= 0:
        return 0.0
    covered = 0
    cur = start_1
    for m_start, m_end in sorted((s, e) for s, e, _ in mask_intervals):
        if m_end < cur:
            continue
        if m_start > end_1:
            break
        ov_s = max(cur, m_start)
        ov_e = min(end_1, m_end)
        if ov_s <= ov_e:
            covered += ov_e - ov_s + 1
            cur = ov_e + 1
        if cur > end_1:
            break
    return covered / total


def record_non_overlapping_interval(
    starts: list[int],
    ends: list[int],
    s0: int,
    e1: int,
    path: Path,
    genome_length_bp: int = DEFAULT_GENOME_LENGTH_BP,
) -> None:
    """Validate BED interval bounds and reject duplicates/overlaps (S-01, CWE-400/20)."""
    if s0 < 0 or e1 <= s0 or e1 > genome_length_bp:
        raise InputParseError(
            f"BED interval out of H37Rv bounds [0, {genome_length_bp}] in {path}: {s0}-{e1}"
        )
    if not starts or s0 >= ends[-1]:
        starts.append(s0)
        ends.append(e1)
        return
    idx = bisect.bisect_right(starts, s0)
    if (idx > 0 and s0 < ends[idx - 1]) or (idx < len(starts) and e1 > starts[idx]):
        raise InputParseError(
            f"Overlapping or duplicate BED interval in {path}: {s0}-{e1}"
        )
    starts.insert(idx, s0)
    ends.insert(idx, e1)


def compute_masked_depth_stats(
    per_base_path: Path,
    mask_intervals: list[tuple[int, int, str]],
    genome_length_bp: int = DEFAULT_GENOME_LENGTH_BP,
    min_unmasked_fraction: float = 0.95,
    allowed_chroms: frozenset[str] | set[str] | None = None,
) -> tuple[float | None, float | None, bool]:
    """Compute (masked_median_depth, breadth_10x_pct, is_incomplete_bed) in one pass."""
    chroms = allowed_chroms if allowed_chroms is not None else DEFAULT_MTBC_CHROMS
    sorted_masks = sorted((s, e) for s, e, _ in mask_intervals)
    expected_unmasked = sum(
        seg_e - seg_s + 1 for seg_s, seg_e in subtract_masks(1, genome_length_bp, sorted_masks)
    )
    hist: Counter[int] = Counter()
    total_bases = 0
    bases_ge_10x = 0
    seen_starts: dict[str, list[int]] = {}
    seen_ends: dict[str, list[int]] = {}
    try:
        for raw_line in iter_lines_bounded(per_base_path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES):
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise InputParseError(f"Malformed per-base BED line in {per_base_path}: {line}")
            chrom = parts[0].strip()
            if chrom not in chroms:
                continue
            s0 = int(parts[1])
            e1 = int(parts[2])
            record_non_overlapping_interval(
                seen_starts.setdefault(chrom, []),
                seen_ends.setdefault(chrom, []),
                s0,
                e1,
                per_base_path,
                genome_length_bp=genome_length_bp,
            )
            raw_depth = float(parts[3])
            if not is_finite_float(raw_depth) or raw_depth < 0.0:
                raise InputParseError(
                    f"Invalid per-base depth in {per_base_path}: {parts[3]!r}"
                )
            depth = int(round(raw_depth))
            s1 = s0 + 1
            for seg_s, seg_e in subtract_masks(s1, e1, sorted_masks):
                length = seg_e - seg_s + 1
                hist[depth] += length
                total_bases += length
                if depth >= 10:
                    bases_ge_10x += length
    except InputParseError:
        raise
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable mosdepth per-base file {per_base_path}: {exc}") from exc

    if total_bases == 0:
        return None, None, True
    is_incomplete = expected_unmasked > 0 and total_bases < (
        min_unmasked_fraction * expected_unmasked
    )
    denom = expected_unmasked if expected_unmasked > 0 else total_bases
    breadth_10x_pct = round(100.0 * min(bases_ge_10x, denom) / denom, 2)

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
        return None, breadth_10x_pct, is_incomplete
    return (low_val + high_val) / 2.0, breadth_10x_pct, is_incomplete


def compute_masked_median_depth(
    per_base_path: Path,
    mask_intervals: list[tuple[int, int, str]],
    allowed_chroms: frozenset[str] | set[str] | None = None,
) -> float | None:
    """Compute exact weighted median depth across unmasked MTBC coordinates."""
    median, _breadth, _incomplete = compute_masked_depth_stats(
        per_base_path, mask_intervals, allowed_chroms=allowed_chroms
    )
    return median
