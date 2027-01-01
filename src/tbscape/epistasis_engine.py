"""WHO v2 grading, Tier 1 LoF rule, heteroresistance, and Rv0678 epistasis engine."""

from __future__ import annotations

from tbscape.models import (
    EpistasisOutcome,
    HeteroresistanceTier,
    NormalizedVariant,
    QCStatus,
)
from tbscape.rules_loader import RulesBundle

RESISTANCE_CALLS = {"RESISTANT", "RESISTANT_INTERIM"}


def assign_heteroresistance_tier(
    variant: NormalizedVariant,
    rules: RulesBundle,
    qc_status: QCStatus = "PASS",
) -> tuple[HeteroresistanceTier | None, list[str]]:
    """Assign a heteroresistance tier without coercing missing numeric fields to zero."""
    cfg = rules.thresholds["heteroresistance"]
    warnings: list[str] = []

    if variant.vaf is None:
        warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
        return None, warnings

    vaf = variant.vaf
    ad = variant.ad_alt
    dp = variant.dp
    bq = variant.mean_bq
    missing_depth = ad is None or dp is None

    if vaf >= float(cfg["fixed_min_vaf"]):
        if missing_depth:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "FIXED_VARIANT", warnings
        assert ad is not None and dp is not None
        if ad >= int(cfg["fixed_min_ad_alt"]) and dp >= int(cfg["fixed_min_dp"]):
            return "FIXED_VARIANT", warnings
        return "FILTERED_NOISE", warnings

    if vaf >= float(cfg["major_min_vaf"]):
        if missing_depth:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "MAJOR_HETERORESISTANCE", warnings
        assert ad is not None and dp is not None
        if ad >= int(cfg["major_min_ad_alt"]) and dp >= int(cfg["major_min_dp"]):
            warnings.append("HETERORESISTANT_MAJOR")
            return "MAJOR_HETERORESISTANCE", warnings
        return "FILTERED_NOISE", warnings

    if vaf >= float(cfg["minor_min_vaf"]):
        if qc_status in ("LOW_DEPTH_CAUTION", "FAIL_QC"):
            warnings.append("MINOR_HETERORESISTANCE_SUPPRESSED_LOW_DEPTH")
            return "FILTERED_NOISE", warnings
        if ad is not None and ad < int(cfg["minor_min_ad_alt"]):
            return "FILTERED_NOISE", warnings
        if dp is not None and dp < int(cfg["minor_min_dp"]):
            return "FILTERED_NOISE", warnings
        if bq is not None and bq < float(cfg["minor_min_mean_bq"]):
            return "FILTERED_NOISE", warnings
        mq = variant.mean_mq
        if mq is not None and mq < float(cfg.get("minor_min_mean_mq", 20.0)):
            return "FILTERED_NOISE", warnings
        require_bi = bool(cfg.get("require_bidirectional_strand_when_present", True))
        fwd = variant.strand_fwd_alt
        rev = variant.strand_rev_alt
        if require_bi and fwd is not None and rev is not None and (fwd < 1 or rev < 1):
            return "FILTERED_NOISE", warnings
        if missing_depth or bq is None:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
        warnings.append("MINOR_HETERORESISTANCE_WARNING")
        return "MINOR_HETERORESISTANCE_WARNING", warnings

    return "FILTERED_NOISE", warnings


def grade_variant(
    variant: NormalizedVariant,
    rules: RulesBundle,
    qc_status: QCStatus = "PASS",
) -> NormalizedVariant:
    """Apply WHO Group 1-5 grading, optional local WHO catalog lookup, and Tier 1 LoF."""
    expert = rules.who_expert_rules
    who_groups: dict[int, dict[str, str]] = expert["who_groups"]
    lof_consequences = set(expert["lof_consequences"])
    tier1_lof_genes: dict[str, list[str]] = expert["tier1_lof_genes"]
    essential_genes = set(expert["essential_or_non_lof_genes"])

    who_group = variant.who_group
    drugs = list(variant.drugs)
    if who_group is None and variant.who_hgvs and rules.who_catalogue:
        match = rules.who_catalogue.get((variant.gene, variant.who_hgvs))
        if match is not None:
            who_group = match[0]
            if not drugs and match[1]:
                drugs = list(match[1])

    base_call: str | None = None
    if who_group is not None and who_group in who_groups:
        base_call = str(who_groups[who_group]["default_call"])

    # Rule 1: Tier 1 LoF applies strictly to validated non-essential activators/repressors.
    if (
        variant.consequence in lof_consequences
        and variant.gene in tier1_lof_genes
        and variant.gene not in essential_genes
        and base_call not in RESISTANCE_CALLS
    ):
        base_call = "RESISTANT_INTERIM"

    tier, tier_warnings = assign_heteroresistance_tier(variant, rules, qc_status=qc_status)
    merged_warnings = sorted(set(variant.warnings) | set(tier_warnings))
    return variant.model_copy(
        update={
            "who_group": who_group,
            "drugs": drugs,
            "base_call": base_call,
            "heteroresistance_tier": tier,
            "warnings": merged_warnings,
        }
    )


def _evaluate_suppressor_override(
    rv0678_r: list[NormalizedVariant],
    suppressor_lofs: list[NormalizedVariant],
    has_complete_del: bool,
    epi_thresh: dict[str, float],
) -> tuple[str, str]:
    """Return (override_decision, rationale) for Rv0678 paired with mmpL5/mmpS5 LoF."""
    if not suppressor_lofs and not has_complete_del:
        return "NO_SUPPRESSOR", "Rv0678 resistance variant present without mmpL5/mmpS5 LoF"
    if has_complete_del:
        return "OVERRIDE", "Rv0678 resistance negated by complete mmpL5/mmpS5 deletion"
    fixed_min_vaf = float(epi_thresh["rv0678_mmpl5_fixed_lof_min_vaf"])
    vaf_tol = float(epi_thresh["rv0678_mmpl5_vaf_tolerance"])
    rv_vafs = [v.vaf for v in rv0678_r]
    lof_vafs = [v.vaf for v in suppressor_lofs]
    if any(v is None for v in rv_vafs) or any(v is None for v in lof_vafs):
        return (
            "AMBIGUOUS",
            "Missing VAF metadata prevents safe epistasis override; manual review",
        )
    max_rv_vaf = max(v for v in rv_vafs if v is not None)
    max_lof_vaf = max(v for v in lof_vafs if v is not None)
    if max_lof_vaf >= fixed_min_vaf and max_lof_vaf >= (max_rv_vaf - vaf_tol):
        return "OVERRIDE", "Rv0678 resistance negated by clonally fixed mmpL5/mmpS5 LoF"
    return (
        "AMBIGUOUS",
        "VAF mismatch or subclonal mmpL5/mmpS5 LoF; require pDST/manual review",
    )


def resolve_bdq_cfz_epistasis(
    graded_variants: list[NormalizedVariant],
    rules: RulesBundle,
    complete_deleted_genes: set[str] | None = None,
) -> EpistasisOutcome:
    """Resolve allele-frequency-aware Rv0678-mmpL5/mmpS5 epistasis (WHO Rule 2)."""
    rule_cfg = rules.who_expert_rules["epistasis_rules"][0]
    epi_thresh = rules.thresholds["epistasis"]
    primary_gene = str(rule_cfg["primary_gene"])
    suppressor_genes = set(rule_cfg["suppressor_genes"])
    suppressor_consequences = set(rule_cfg["suppressor_consequences"])
    non_overridden_genes = set(rule_cfg["non_overridden_genes"])
    affected_drugs = [str(d) for d in rule_cfg["drugs"]]
    deleted_set = complete_deleted_genes or set()

    direct_target_r = [
        v
        for v in graded_variants
        if v.gene in non_overridden_genes
        and v.base_call in RESISTANCE_CALLS
        and v.heteroresistance_tier != "FILTERED_NOISE"
    ]
    rv0678_r = [
        v
        for v in graded_variants
        if v.gene == primary_gene
        and v.base_call in RESISTANCE_CALLS
        and v.heteroresistance_tier != "FILTERED_NOISE"
    ]
    suppressor_lofs = [
        v
        for v in graded_variants
        if v.gene in suppressor_genes
        and v.consequence in suppressor_consequences
        and v.heteroresistance_tier != "FILTERED_NOISE"
    ]
    has_complete_del = bool(deleted_set & suppressor_genes) or any(
        v.is_complete_deletion for v in suppressor_lofs
    )

    if direct_target_r:
        status = (
            "RESISTANT"
            if any(v.base_call == "RESISTANT" for v in direct_target_r)
            else "RESISTANT_INTERIM"
        )
        direct_drugs = {d for v in direct_target_r for d in v.drugs}
        overridden: list[str] = []
        note = "Direct target mutation is not subject to mmpL5/mmpS5 epistasis override"
        if rv0678_r:
            decision, _ = _evaluate_suppressor_override(
                rv0678_r, suppressor_lofs, has_complete_del, epi_thresh
            )
            if decision == "OVERRIDE":
                overridden = [d for d in affected_drugs if d not in direct_drugs]
                if overridden:
                    note = (
                        "Direct target mutation retains bedaquiline resistance; "
                        f"mmpL5/mmpS5 LoF overrides {', '.join(overridden)}"
                    )
        return EpistasisOutcome(
            status=status,
            audit_note=note,
            raw_rv0678_preserved=True,
            overridden_drugs=overridden,
        )

    if not rv0678_r:
        return EpistasisOutcome(
            status="NO_RV0678_RESISTANCE",
            audit_note="No Rv0678 resistance-associated variant detected",
            raw_rv0678_preserved=True,
            overridden_drugs=[],
        )

    decision, note = _evaluate_suppressor_override(
        rv0678_r, suppressor_lofs, has_complete_del, epi_thresh
    )
    if decision == "NO_SUPPRESSOR":
        best = (
            "RESISTANT"
            if any(v.base_call == "RESISTANT" for v in rv0678_r)
            else "RESISTANT_INTERIM"
        )
        return EpistasisOutcome(
            status=best,
            audit_note=note,
            raw_rv0678_preserved=True,
            overridden_drugs=[],
        )
    if decision == "OVERRIDE":
        return EpistasisOutcome(
            status="EPISTATICALLY_SUSCEPTIBLE",
            audit_note=note,
            raw_rv0678_preserved=True,
            overridden_drugs=affected_drugs,
        )
    return EpistasisOutcome(
        status="EPISTASIS_AMBIGUOUS_HETEROGENEOUS",
        audit_note=note,
        raw_rv0678_preserved=True,
        overridden_drugs=[],
    )
