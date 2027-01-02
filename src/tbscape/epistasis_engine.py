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
_DRUG_ALIASES: dict[str, str] = {
    "levofloxacin": "fluoroquinolones",
    "moxifloxacin": "fluoroquinolones",
    "ofloxacin": "fluoroquinolones",
    "ciprofloxacin": "fluoroquinolones",
}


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
        if ad is None or dp is None:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "FIXED_VARIANT", warnings
        if ad >= int(cfg["fixed_min_ad_alt"]) and dp >= int(cfg["fixed_min_dp"]):
            return "FIXED_VARIANT", warnings
        return "FILTERED_NOISE", warnings

    if vaf >= float(cfg["major_min_vaf"]):
        if ad is None or dp is None:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "MAJOR_HETERORESISTANCE", warnings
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
    drug_who_groups: dict[str, int] | None = (
        {
            _DRUG_ALIASES.get(k.strip().lower(), k.strip().lower()): int(v)
            for k, v in variant.drug_who_groups.items()
        }
        if variant.drug_who_groups
        else None
    )
    if who_group is None and variant.who_hgvs and rules.who_catalogue:
        match = rules.who_catalogue.get((variant.gene, variant.who_hgvs))
        if match is not None:
            who_group = match[0]
            if not drugs and match[1]:
                drugs = list(match[1])
        per_drug_match = rules.who_catalogue_per_drug.get((variant.gene, variant.who_hgvs))
        if per_drug_match:
            drug_who_groups = dict(per_drug_match)
            if not drugs:
                drugs = sorted(per_drug_match)

    base_call: str | None = None
    if who_group is not None and who_group in who_groups:
        base_call = str(who_groups[who_group]["default_call"])

    drug_base_calls: dict[str, str] = {}
    if drug_who_groups:
        for drug_key, grp in sorted(drug_who_groups.items()):
            if grp in who_groups:
                drug_base_calls[drug_key] = str(who_groups[grp]["default_call"])

    # Rule 1 (WHO Expert Rule 1): Tier 1 LoF upgrades only ungraded or Group 3 variants
    # in validated non-essential activators/repressors; never overwrite Group 4/5 benign calls.
    is_tier1_lof = (
        variant.consequence in lof_consequences
        and variant.gene in tier1_lof_genes
        and variant.gene not in essential_genes
    )
    if is_tier1_lof:
        if who_group in (None, 3) and base_call not in RESISTANCE_CALLS:
            base_call = "RESISTANT_INTERIM"
        for lof_drug in tier1_lof_genes[variant.gene]:
            d_grp = drug_who_groups.get(lof_drug, who_group) if drug_who_groups else who_group
            d_call = drug_base_calls.get(lof_drug, base_call)
            if d_grp in (None, 3) and d_call not in RESISTANCE_CALLS:
                drug_base_calls[lof_drug] = "RESISTANT_INTERIM"

    tier, tier_warnings = assign_heteroresistance_tier(variant, rules, qc_status=qc_status)
    merged_warnings = set(variant.warnings) | set(tier_warnings)
    has_r_call = base_call in RESISTANCE_CALLS or any(
        call in RESISTANCE_CALLS for call in drug_base_calls.values()
    )
    if tier == "FILTERED_NOISE" and has_r_call:
        merged_warnings.add("RESISTANCE_VARIANT_FILTERED_AS_NOISE")

    return variant.model_copy(
        update={
            "who_group": who_group,
            "drug_who_groups": drug_who_groups,
            "drugs": drugs,
            "base_call": base_call,
            "drug_base_calls": drug_base_calls,
            "heteroresistance_tier": tier,
            "warnings": sorted(merged_warnings),
        }
    )


def _suppressor_override_note(base_note: str, suppressor_genes_hit: set[str]) -> str:
    if suppressor_genes_hit == {"mmpS5"}:
        return (
            f"{base_note} (mmpS5-only LoF: mechanistic MmpS5-MmpL5 assembly dependence, "
            "sparser clinical pDST evidence than mmpL5; confirm with pDST)"
        )
    return base_note


def _evaluate_suppressor_override(
    rv0678_r: list[NormalizedVariant],
    suppressor_lofs: list[NormalizedVariant],
    has_complete_del: bool,
    has_partial_del: bool,
    rv_has_deletion: bool,
    suppressor_genes_hit: set[str],
    epi_thresh: dict[str, float],
) -> tuple[str, str]:
    """Return (override_decision, rationale) for Rv0678 paired with mmpL5/mmpS5 LoF."""
    if not suppressor_lofs and not has_complete_del and not has_partial_del:
        return "NO_SUPPRESSOR", "Rv0678 resistance variant or deletion without mmpL5/mmpS5 LoF"
    if has_complete_del:
        note = _suppressor_override_note(
            "Rv0678 resistance negated by complete mmpL5/mmpS5 deletion",
            suppressor_genes_hit,
        )
        return "OVERRIDE", note
    if not suppressor_lofs and has_partial_del:
        return (
            "AMBIGUOUS",
            "Partial large deletion of mmpL5/mmpS5 paired with Rv0678 resistance; "
            "require breakpoint/pDST confirmation",
        )
    fixed_min_vaf = float(epi_thresh["rv0678_mmpl5_fixed_lof_min_vaf"])
    vaf_tol = float(epi_thresh["rv0678_mmpl5_vaf_tolerance"])
    rv_vafs = [v.vaf for v in rv0678_r]
    lof_vafs = [v.vaf for v in suppressor_lofs]
    if any(v is None for v in rv_vafs) or any(v is None for v in lof_vafs):
        return (
            "AMBIGUOUS",
            "Missing VAF metadata prevents safe epistasis override; manual review",
        )
    max_lof_vaf = max(v for v in lof_vafs if v is not None)
    if rv_has_deletion and max_lof_vaf < max(fixed_min_vaf, 1.0 - vaf_tol):
        return (
            "AMBIGUOUS",
            "Unphased mmpL5/mmpS5 LoF paired with Rv0678 deletion cannot exclude "
            "intact-pump subclone; require pDST/manual review",
        )
    if rv_vafs:
        known_rv_vafs = [v for v in rv_vafs if v is not None]
        max_rv_vaf = max(known_rv_vafs)
        min_rv_vaf = min(known_rv_vafs)
        # Pigeonhole non-disjointness plus clonal-specificity refinement (P0.8).
        pigeonhole_ok = all((rv_vaf + max_lof_vaf) > 1.0 for rv_vaf in known_rv_vafs)
        background_ok = min_rv_vaf >= fixed_min_vaf or (1.0 - max_lof_vaf) <= vaf_tol
        if (
            max_lof_vaf >= fixed_min_vaf
            and max_lof_vaf >= (max_rv_vaf - vaf_tol)
            and pigeonhole_ok
            and background_ok
        ):
            note = _suppressor_override_note(
                "Rv0678 resistance negated by clonally fixed mmpL5/mmpS5 LoF",
                suppressor_genes_hit,
            )
            return "OVERRIDE", note
        return (
            "AMBIGUOUS",
            "Unphased co-occurrence or subclonal mmpL5/mmpS5 LoF cannot exclude "
            "an intact-mmpL5 resistant subclone; require pDST/manual review",
        )
    note = _suppressor_override_note(
        "Rv0678 deletion negated by clonally fixed mmpL5/mmpS5 LoF",
        suppressor_genes_hit,
    )
    return "OVERRIDE", note


def resolve_bdq_cfz_epistasis(
    graded_variants: list[NormalizedVariant],
    rules: RulesBundle,
    complete_deleted_genes: set[str] | None = None,
    partial_deleted_genes: set[str] | None = None,
) -> EpistasisOutcome:
    """Resolve allele-frequency-aware Rv0678-mmpL5/mmpS5 epistasis (WHO Rule 2)."""
    rule_cfg = rules.who_expert_rules["epistasis_rules"][0]
    epi_thresh = rules.thresholds["epistasis"]
    primary_gene = str(rule_cfg["primary_gene"])
    suppressor_genes = set(rule_cfg["suppressor_genes"])
    suppressor_consequences = set(rule_cfg["suppressor_consequences"])
    non_overridden_genes = set(rule_cfg["non_overridden_genes"])
    affected_drugs = [str(d) for d in rule_cfg["drugs"]]
    complete_set = complete_deleted_genes or set()
    partial_set = partial_deleted_genes or set()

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
        and v.heteroresistance_tier != "FILTERED_NOISE"
        and any(v.call_for_drug(d) in RESISTANCE_CALLS for d in (v.drugs or affected_drugs))
    ]
    rv_has_deletion = primary_gene in (complete_set | partial_set)
    suppressor_lofs = [
        v
        for v in graded_variants
        if v.gene in suppressor_genes
        and v.consequence in suppressor_consequences
        and v.heteroresistance_tier != "FILTERED_NOISE"
    ]
    suppressor_complete_genes = (complete_set & suppressor_genes) | {
        v.gene for v in suppressor_lofs if v.is_complete_deletion
    }
    suppressor_partial_genes = partial_set & suppressor_genes
    has_complete_del = bool(suppressor_complete_genes)
    has_partial_del = bool(suppressor_partial_genes)
    suppressor_genes_hit = (
        suppressor_complete_genes
        if has_complete_del
        else (suppressor_partial_genes | {v.gene for v in suppressor_lofs})
    )

    if direct_target_r:
        status = (
            "RESISTANT"
            if any(v.base_call == "RESISTANT" for v in direct_target_r)
            else "RESISTANT_INTERIM"
        )
        direct_drugs = {d for v in direct_target_r for d in v.drugs}
        overridden: list[str] = []
        ambiguous: list[str] = []
        note = "Direct target mutation is not subject to mmpL5/mmpS5 epistasis override"
        if rv0678_r or rv_has_deletion:
            decision, _ = _evaluate_suppressor_override(
                rv0678_r, suppressor_lofs, has_complete_del, has_partial_del,
                rv_has_deletion, suppressor_genes_hit, epi_thresh,
            )
            if decision == "OVERRIDE":
                overridden = [d for d in affected_drugs if d not in direct_drugs]
                if overridden:
                    note = _suppressor_override_note(
                        "Direct target mutation retains bedaquiline resistance; "
                        f"mmpL5/mmpS5 LoF overrides {', '.join(overridden)}",
                        suppressor_genes_hit,
                    )
            elif decision == "AMBIGUOUS":
                ambiguous = [d for d in affected_drugs if d not in direct_drugs]
                if ambiguous:
                    note = (
                        "Direct target mutation retains bedaquiline resistance; "
                        f"unphased/partial mmpL5/mmpS5 LoF leaves {', '.join(ambiguous)} ambiguous"
                    )
        return EpistasisOutcome(
            status=status, audit_note=note, raw_rv0678_preserved=True,
            overridden_drugs=overridden, ambiguous_drugs=ambiguous,
        )

    if not rv0678_r and not rv_has_deletion:
        return EpistasisOutcome(
            status="NO_RV0678_RESISTANCE",
            audit_note="No Rv0678 resistance-associated variant detected",
            raw_rv0678_preserved=True,
        )

    decision, note = _evaluate_suppressor_override(
        rv0678_r, suppressor_lofs, has_complete_del, has_partial_del,
        rv_has_deletion, suppressor_genes_hit, epi_thresh,
    )
    if decision == "NO_SUPPRESSOR":
        best = (
            "RESISTANT"
            if any(
                v.call_for_drug(d) == "RESISTANT"
                for v in rv0678_r
                for d in (v.drugs or affected_drugs)
            )
            else "RESISTANT_INTERIM"
        )
        return EpistasisOutcome(status=best, audit_note=note, raw_rv0678_preserved=True)
    if decision == "OVERRIDE":
        return EpistasisOutcome(
            status="EPISTATICALLY_SUSCEPTIBLE", audit_note=note,
            raw_rv0678_preserved=True, overridden_drugs=affected_drugs,
        )
    return EpistasisOutcome(
        status="EPISTASIS_AMBIGUOUS_HETEROGENEOUS", audit_note=note,
        raw_rv0678_preserved=True, ambiguous_drugs=affected_drugs,
    )
