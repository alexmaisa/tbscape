"""Internal binomial clonality helper rules for Rv0678-mmpL5/mmpS5 epistasis."""

from __future__ import annotations

from tbscape._stats import wilson_lower_bound
from tbscape.models import NormalizedVariant

_SHORT_READ_CAVEAT = (
    "Short-read unphased binomial clonality criterion "
    "(VAF>=0.90, Wilson 95% lower>=0.85); cannot mathematically exclude "
    "1-10% intact-pump subclones without long-read phasing or pDST."
)


def counts_consistent(var: NormalizedVariant, max_drift: float) -> bool:
    """Return True when AD/DP are present, in-domain (0<=ad<=dp), and consistent with VAF."""
    if var.ad_alt is None or var.dp is None or var.dp <= 0:
        return False
    if var.ad_alt < 0 or var.ad_alt > var.dp:
        return False
    return var.vaf is None or abs(var.vaf - (var.ad_alt / var.dp)) <= max_drift


def evaluate_suppressor_override(
    rv0678_r: list[NormalizedVariant],
    suppressor_lofs: list[NormalizedVariant],
    has_complete_del: bool,
    has_partial_del: bool,
    rv_has_deletion: bool,
    suppressor_genes_hit: set[str],
    epi_thresh: dict[str, float],
) -> tuple[str, str, list[str]]:
    """Evaluate Rv0678 suppression using binomial clonality and mmpS5 isolation."""
    if not suppressor_lofs and not has_complete_del and not has_partial_del:
        return "NO_SUPPRESSOR", "Rv0678 resistance variant or deletion without mmpL5/mmpS5 LoF", []
    mmps5_only = suppressor_genes_hit == {"mmpS5"}
    if has_complete_del:
        if mmps5_only:
            return (
                "PUTATIVE_MMPS5",
                "Complete mmpS5-only deletion paired with Rv0678 resistance; sparser clinical "
                "pDST evidence than mmpL5 prevents automatic override (confirm with pDST)",
                [],
            )
        return "OVERRIDE", "Rv0678 resistance negated by complete mmpL5 deletion", []
    if not suppressor_lofs and has_partial_del:
        return (
            "AMBIGUOUS",
            "Partial large deletion of mmpL5/mmpS5 paired with Rv0678 resistance; "
            "require breakpoint/pDST confirmation",
            [],
        )

    fixed_min_vaf = float(epi_thresh["rv0678_mmpl5_fixed_lof_min_vaf"])
    min_wilson_low = float(epi_thresh["rv0678_mmpl5_min_wilson_lower_95"])
    vaf_tol = float(epi_thresh["rv0678_mmpl5_vaf_tolerance"])
    max_drift = float(epi_thresh["rv0678_mmpl5_max_vaf_ad_dp_drift"])

    if any(v.vaf is None for v in rv0678_r) or any(v.vaf is None for v in suppressor_lofs):
        return (
            "AMBIGUOUS",
            "Missing VAF metadata prevents safe epistasis override; manual review",
            [],
        )
    # Prioritize mmpL5 over mmpS5 when choosing the best suppressor LoF record.
    mmpl5_lofs = [v for v in suppressor_lofs if v.gene == "mmpL5"]
    pool = mmpl5_lofs if mmpl5_lofs else suppressor_lofs
    best_sup = max(pool, key=lambda v: v.vaf if v.vaf is not None else -1.0)
    effective_mmps5_only = not mmpl5_lofs and mmps5_only

    if not counts_consistent(best_sup, max_drift) or any(
        not counts_consistent(v, max_drift) for v in rv0678_r
    ):
        has_bad_counts = any(
            v.ad_alt is not None and v.dp is not None
            for v in [best_sup, *rv0678_r]
        )
        warn = ["VAF_AD_DP_INCONSISTENT"] if has_bad_counts else []
        msg = (
            "Inconsistent VAF vs AD/DP counts prevent safe epistasis override; manual review"
            if has_bad_counts
            else "Missing AD/DP counts prevent binomial clonality verification; manual review"
        )
        return "AMBIGUOUS", msg, warn

    if best_sup.ad_alt is None or best_sup.dp is None or best_sup.vaf is None:
        return (
            "AMBIGUOUS",
            "Missing AD/DP/VAF metadata prevents binomial clonality verification; manual review",
            [],
        )
    lof_vaf = best_sup.vaf
    lof_low = wilson_lower_bound(best_sup.ad_alt, best_sup.dp)

    if rv_has_deletion and not rv0678_r:
        if lof_vaf >= fixed_min_vaf and lof_low >= min_wilson_low:
            if effective_mmps5_only:
                return (
                    "PUTATIVE_MMPS5",
                    f"Rv0678 deletion paired with clonal mmpS5-only LoF; confirm with pDST. "
                    f"{_SHORT_READ_CAVEAT}",
                    [],
                )
            return (
                "OVERRIDE",
                f"Rv0678 deletion negated by clonally fixed mmpL5 LoF. {_SHORT_READ_CAVEAT}",
                [],
            )
        return (
            "AMBIGUOUS",
            "Unphased mmpL5/mmpS5 LoF paired with Rv0678 deletion cannot exclude "
            "intact-pump subclone; require pDST/manual review",
            [],
        )

    known_rv_vafs = [v.vaf for v in rv0678_r if v.vaf is not None]
    rv_lows = [
        wilson_lower_bound(v.ad_alt, v.dp)
        for v in rv0678_r
        if v.ad_alt is not None and v.dp is not None
    ]
    max_rv_vaf = max(known_rv_vafs)
    if (
        lof_vaf >= fixed_min_vaf
        and lof_low >= min_wilson_low
        and lof_vaf >= (max_rv_vaf - vaf_tol)
        and all((rv_low + lof_low) > 1.0 for rv_low in rv_lows)
    ):
        if effective_mmps5_only:
            return (
                "PUTATIVE_MMPS5",
                f"Rv0678 resistance paired with clonal mmpS5-only LoF; sparser clinical pDST "
                f"evidence prevents automatic override (confirm with pDST). {_SHORT_READ_CAVEAT}",
                [],
            )
        return (
            "OVERRIDE",
            f"Rv0678 resistance negated by clonally fixed mmpL5 LoF. {_SHORT_READ_CAVEAT}",
            [],
        )
    return (
        "AMBIGUOUS",
        "Unphased co-occurrence, subclonal mmpL5/mmpS5 LoF, or insufficient binomial depth "
        "cannot exclude an intact-pump resistant subclone; require pDST/manual review",
        [],
    )
