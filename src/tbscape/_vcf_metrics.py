"""Multi-caller VCF read-level metric extraction and allele trimming guards."""

from __future__ import annotations

from typing import Any

from tbscape.security import is_finite_float

MAX_ALTS_PER_RECORD = 64
MAX_ALLELE_LEN = 50_000
_MISSING_TOKENS = {"", ".", "na", "n/a"}


def safe_nonneg_float(raw: str | None) -> float | None:
    """Parse a finite non-negative float; missing/negative/non-finite tokens return None."""
    if raw is None or raw.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        val = float(raw)
    except ValueError:
        return None
    if not is_finite_float(val) or val < 0.0:
        return None
    return val


def safe_nonneg_int(raw: str | None) -> int | None:
    """Parse a non-negative integer; missing/negative/non-finite tokens return None."""
    if raw is None or raw.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        val = int(raw)
        return val if val >= 0 else None
    except ValueError:
        try:
            fval = float(raw)
            if not is_finite_float(fval) or fval < 0.0:
                return None
            return int(round(fval))
        except ValueError:
            return None


def canonical_trim_allele(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Perform O(n) index-based VCF allele parsimony trimming (suffix then prefix)."""
    r_up = ref.upper()
    a_up = alt.upper()
    r_start = 0
    a_start = 0
    r_end = len(r_up)
    a_end = len(a_up)

    while (r_end - r_start) > 1 and (a_end - a_start) > 1:
        if r_up[r_end - 1] != a_up[a_end - 1]:
            break
        r_end -= 1
        a_end -= 1

    shift = 0
    while (r_end - r_start) > 1 and (a_end - a_start) > 1:
        if r_up[r_start] != a_up[a_start]:
            break
        r_start += 1
        a_start += 1
        shift += 1

    return pos + shift, r_up[r_start:r_end], a_up[a_start:a_end]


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


def pick_alt_value(raw: str | None, alt_idx: int, offset: int = 0) -> str | None:
    """Select an allele-specific value from a comma-separated VCF tag."""
    if raw is None or raw == "" or raw == ".":
        return None
    parts = raw.split(",")
    target = alt_idx + offset
    if 0 <= target < len(parts):
        return parts[target]
    return None


def _pick_number_a_or_r(raw: str | None, alt_idx: int, n_alts: int) -> str | None:
    if raw is None or raw == "" or raw == ".":
        return None
    parts = raw.split(",")
    if len(parts) == n_alts:
        return parts[alt_idx] if 0 <= alt_idx < len(parts) else None
    if len(parts) == n_alts + 1:
        target = alt_idx + 1
        return parts[target] if 0 <= target < len(parts) else None
    if n_alts == 1 and len(parts) == 1:
        return parts[0]
    return None


def _parse_int_quad(raw: str | None) -> tuple[int, int, int, int] | None:
    if raw is None or raw == "" or raw == ".":
        return None
    parts = raw.split(",")
    if len(parts) != 4:
        return None
    vals = [safe_nonneg_int(p) for p in parts]
    if any(v is None for v in vals):
        return None
    return (vals[0] or 0, vals[1] or 0, vals[2] or 0, vals[3] or 0)


def extract_vcf_record_metrics(
    qual_raw: str,
    info: dict[str, str],
    fmt: dict[str, str],
    alt_idx: int,
    n_alts: int = 1,
) -> dict[str, Any]:
    """Extract allele-specific read metrics across freeBayes, bcftools, GATK, and LoFreq.

    Missing values always remain None. Aggregate tags (DP4, SB) are gated strictly
    to bi-allelic records (n_alts == 1) to prevent multi-allelic cross-contamination.
    """
    qual = safe_nonneg_float(qual_raw)
    dp = safe_nonneg_int(fmt.get("DP")) if "DP" in fmt else safe_nonneg_int(info.get("DP"))
    if dp is None:
        dp = safe_nonneg_int(info.get("DP"))

    dp4 = _parse_int_quad(fmt.get("DP4") or info.get("DP4")) if n_alts == 1 else None
    if dp is None and dp4 is not None:
        dp = sum(dp4)

    # Alternate read depth: AO (freeBayes), AD_ALT, AD (GATK/bcftools Number=R), or DP4.
    ao = safe_nonneg_int(pick_alt_value(fmt.get("AO"), alt_idx))
    if ao is None:
        ao = safe_nonneg_int(pick_alt_value(info.get("AO"), alt_idx))
    if ao is None:
        ao = safe_nonneg_int(pick_alt_value(info.get("AD_ALT"), alt_idx))
    if ao is None:
        ao = safe_nonneg_int(pick_alt_value(fmt.get("AD"), alt_idx, offset=1))
    if ao is None:
        ao = safe_nonneg_int(pick_alt_value(info.get("AD"), alt_idx, offset=1))
    if ao is None and dp4 is not None:
        ao = dp4[2] + dp4[3]

    # Mean base quality: freeBayes QA/AO, GATK MBQ, or generic BQ.
    qa = safe_nonneg_float(pick_alt_value(fmt.get("QA"), alt_idx))
    if qa is None:
        qa = safe_nonneg_float(pick_alt_value(info.get("QA"), alt_idx))
    mean_bq = round(qa / ao, 4) if (qa is not None and ao is not None and ao > 0) else None
    if mean_bq is None:
        mean_bq = safe_nonneg_float(
            _pick_number_a_or_r(fmt.get("MBQ") or info.get("MBQ"), alt_idx, n_alts)
        )
    if mean_bq is None:
        mean_bq = safe_nonneg_float(info.get("BQ"))

    # Strand alt counts: freeBayes SAF/SAR, bcftools ADF/ADR (Number=R), DP4, or Mutect2 SB.
    strand_fwd_alt = safe_nonneg_int(
        pick_alt_value(info.get("SAF") or fmt.get("SAF"), alt_idx)
    )
    strand_rev_alt = safe_nonneg_int(
        pick_alt_value(info.get("SAR") or fmt.get("SAR"), alt_idx)
    )
    if strand_fwd_alt is None:
        strand_fwd_alt = safe_nonneg_int(
            pick_alt_value(fmt.get("ADF") or info.get("ADF"), alt_idx, offset=1)
        )
    if strand_rev_alt is None:
        strand_rev_alt = safe_nonneg_int(
            pick_alt_value(fmt.get("ADR") or info.get("ADR"), alt_idx, offset=1)
        )
    if (strand_fwd_alt is None or strand_rev_alt is None) and dp4 is not None:
        strand_fwd_alt = dp4[2] if strand_fwd_alt is None else strand_fwd_alt
        strand_rev_alt = dp4[3] if strand_rev_alt is None else strand_rev_alt
    if (strand_fwd_alt is None or strand_rev_alt is None) and n_alts == 1:
        sb = _parse_int_quad(fmt.get("SB"))
        if sb is not None:
            strand_fwd_alt = sb[2] if strand_fwd_alt is None else strand_fwd_alt
            strand_rev_alt = sb[3] if strand_rev_alt is None else strand_rev_alt

    # Mean mapping quality: freeBayes MQM, Mutect2 MMQ, or bcftools INFO/MQ.
    mean_mq = safe_nonneg_float(pick_alt_value(info.get("MQM") or fmt.get("MQM"), alt_idx))
    if mean_mq is None:
        mean_mq = safe_nonneg_float(
            _pick_number_a_or_r(fmt.get("MMQ") or info.get("MMQ"), alt_idx, n_alts)
        )
    if mean_mq is None:
        mean_mq = safe_nonneg_float(info.get("MQ"))

    # Orientation tags for 8-oxoG check (Mutect2 F1R2 / F2R1, Number=R).
    f1r2_alt = safe_nonneg_int(
        pick_alt_value(fmt.get("F1R2") or info.get("F1R2"), alt_idx, offset=1)
    )
    f2r1_alt = safe_nonneg_int(
        pick_alt_value(fmt.get("F2R1") or info.get("F2R1"), alt_idx, offset=1)
    )

    af = safe_nonneg_float(
        pick_alt_value(fmt.get("AF") or info.get("AF") or info.get("VAF"), alt_idx)
    )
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
        "f1r2_alt": f1r2_alt,
        "f2r1_alt": f2r1_alt,
    }


def split_multiallelic_info_tag(
    info: dict[str, str],
    key: str,
    alt_idx: int,
    n_alts: int,
) -> tuple[str | None, bool]:
    """Return allele-specific INFO annotation; flag unsplit tags on multi-allelic sites."""
    raw = info.get(key)
    if raw is None or raw == "" or raw == ".":
        return None, False
    if n_alts == 1:
        return raw, False
    parts = raw.split(",")
    if len(parts) == n_alts:
        val = parts[alt_idx].strip()
        return (val if val and val != "." else None), False
    return None, True
