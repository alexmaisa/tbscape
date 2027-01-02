"""WHO grading, Tier 1 LoF, borderline rpoB, heteroresistance, and Rv0678 epistasis."""

from __future__ import annotations

from tbscape._epistasis_rules import evaluate_suppressor_override
from tbscape.models import (
    EpistasisOutcome,
    HeteroresistanceTier,
    NormalizedVariant,
    QCStatus,
)
from tbscape.rules_loader import RulesBundle

MINOR_RESISTANCE_CALLS = {"RESISTANT_MINOR_HETERO", "RESISTANT_INTERIM_MINOR_HETERO"}
RESISTANCE_CALLS = {"RESISTANT", "RESISTANT_INTERIM"} | MINOR_RESISTANCE_CALLS
NON_CALLABLE_TIERS = {"FILTERED_NOISE", "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED"}
EPISTASIS_AMBIGUOUS_STATUSES = {
    "EPISTASIS_AMBIGUOUS_HETEROGENEOUS",
    "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST",
}
_DRUG_ALIASES: dict[str, str] = {
    "lfx": "levofloxacin",
    "mfx": "moxifloxacin",
    "ofx": "ofloxacin",
    "cip": "ciprofloxacin",
    "fq": "fluoroquinolones",
    "fluoroquinolone": "fluoroquinolones",
}


def assign_heteroresistance_tier(
    variant: NormalizedVariant,
    rules: RulesBundle,
    qc_status: QCStatus = "PASS",
) -> tuple[HeteroresistanceTier | None, list[str]]:
    """Assign heteroresistance tier with symmetric MAJOR/FIXED gates and fail-closed MINOR."""
    cfg = rules.thresholds["heteroresistance"]
    warnings: list[str] = []

    if variant.vcf_filter_failed:
        return "FILTERED_NOISE", ["VCF_FILTER_FAILED"]

    if variant.vaf is None:
        warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
        return None, warnings

    vaf = variant.vaf
    ad = variant.ad_alt
    dp = variant.dp
    bq = variant.mean_bq
    mq = variant.mean_mq
    fwd = variant.strand_fwd_alt
    rev = variant.strand_rev_alt
    fm_min_bq = float(cfg["fixed_major_min_mean_bq"])
    fm_min_mq = float(cfg["fixed_major_min_mean_mq"])
    require_bi = bool(cfg.get("require_bidirectional_strand_when_present", True))

    if vaf >= float(cfg["fixed_min_vaf"]):
        if ad is None or dp is None:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "FIXED_VARIANT", warnings
        if ad < int(cfg["fixed_min_ad_alt"]) or dp < int(cfg["fixed_min_dp"]):
            return "FILTERED_NOISE", warnings
        if (bq is not None and bq < fm_min_bq) or (mq is not None and mq < fm_min_mq):
            return "FILTERED_NOISE", ["LOW_QUALITY_METRICS_MAJOR_OR_FIXED_FILTERED"]
        if (
            fwd is not None
            and rev is not None
            and ad >= int(cfg["fixed_extreme_strand_bias_min_ad"])
            and (fwd < 1 or rev < 1)
        ):
            warnings.append("EXTREME_STRAND_BIAS_FIXED_CAUTION")
        return "FIXED_VARIANT", warnings

    if vaf >= float(cfg["major_min_vaf"]):
        if ad is None or dp is None:
            warnings.append("QUALITY_UNVERIFIED_EXTERNAL_CALL")
            return "MAJOR_HETERORESISTANCE", warnings
        if ad < int(cfg["major_min_ad_alt"]) or dp < int(cfg["major_min_dp"]):
            return "FILTERED_NOISE", warnings
        if (bq is not None and bq < fm_min_bq) or (mq is not None and mq < fm_min_mq):
            return "FILTERED_NOISE", ["LOW_QUALITY_METRICS_MAJOR_OR_FIXED_FILTERED"]
        if (
            require_bi
            and fwd is not None
            and rev is not None
            and ad >= int(cfg["major_require_bidirectional_min_ad"])
            and (fwd < 1 or rev < 1)
        ):
            return "FILTERED_NOISE", ["UNIDIRECTIONAL_STRAND_MAJOR_FILTERED"]
        warnings.append("HETERORESISTANT_MAJOR")
        return "MAJOR_HETERORESISTANCE", warnings

    if vaf >= float(cfg["minor_min_vaf"]):
        if qc_status in ("LOW_DEPTH_CAUTION", "FAIL_QC"):
            return "FILTERED_NOISE", ["MINOR_HETERORESISTANCE_SUPPRESSED_LOW_DEPTH"]
        if bool(cfg.get("minor_require_complete_read_metrics", True)) and (
            ad is None or dp is None or bq is None or mq is None or fwd is None or rev is None
        ):
            return (
                "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED",
                ["MINOR_HETERORESISTANCE_NOT_CALLED_MISSING_VCF_METRICS"],
            )
        if ad is not None and ad < int(cfg["minor_min_ad_alt"]):
            return "FILTERED_NOISE", warnings
        if dp is not None and dp < int(cfg["minor_min_dp"]):
            return "FILTERED_NOISE", warnings
        if bq is not None and bq < float(cfg["minor_min_mean_bq"]):
            return "FILTERED_NOISE", warnings
        if mq is not None and mq < float(cfg["minor_min_mean_mq"]):
            return "FILTERED_NOISE", warnings
        if require_bi and fwd is not None and rev is not None and (fwd < 1 or rev < 1):
            return "FILTERED_NOISE", warnings
        warnings.append("MINOR_HETERORESISTANCE_WARNING")
        return "MINOR_HETERORESISTANCE_WARNING", warnings

    return "FILTERED_NOISE", warnings


def grade_variant(
    variant: NormalizedVariant,
    rules: RulesBundle,
    qc_status: QCStatus = "PASS",
) -> NormalizedVariant:
    """Apply WHO grading, local catalog lookup, native borderline rpoB, and Tier 1 LoF."""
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
    extra_warnings: set[str] = set()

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

    # Native borderline rpoB grading for standalone VCFs lacking INFO/WHO_GROUP (B-01).
    if (
        variant.borderline_rif_mutation
        and who_group is None
        and (not drug_who_groups or "rifampicin" not in drug_who_groups)
    ):
        who_group = 1
        if "rifampicin" not in drugs:
            drugs.append("rifampicin")
            drugs.sort()
        drug_who_groups = {**(drug_who_groups or {}), "rifampicin": 1}
        extra_warnings.add("BORDERLINE_RIF_NATIVE_GRADED")

    base_call: str | None = (
        str(who_groups[who_group]["default_call"])
        if who_group is not None and who_group in who_groups
        else None
    )
    drug_base_calls: dict[str, str] = {
        drug_key: str(who_groups[grp]["default_call"])
        for drug_key, grp in sorted((drug_who_groups or {}).items())
        if grp in who_groups
    }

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
    merged_warnings = set(variant.warnings) | extra_warnings | set(tier_warnings)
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


_R_CALL_RANK = {
    "RESISTANT": 4,
    "RESISTANT_INTERIM": 3,
    "RESISTANT_MINOR_HETERO": 2,
    "RESISTANT_INTERIM_MINOR_HETERO": 1,
}


def _resolve_epistasis_r_status(
    variants: list[NormalizedVariant],
    drugs: list[str],
    has_deletion: bool = False,
) -> str:
    """Resolve highest resistance call while preserving minor-heteroresistance suffixes."""
    calls: list[str] = []
    for var in variants:
        target_drugs = var.drugs or drugs
        raw_calls = (
            [var.call_for_drug(d) for d in target_drugs]
            if target_drugs
            else [var.base_call]
        )
        for call in raw_calls:
            if call not in RESISTANCE_CALLS:
                continue
            if var.heteroresistance_tier == "MINOR_HETERORESISTANCE_WARNING":
                if call == "RESISTANT":
                    calls.append("RESISTANT_MINOR_HETERO")
                elif call == "RESISTANT_INTERIM":
                    calls.append("RESISTANT_INTERIM_MINOR_HETERO")
                else:
                    calls.append(call)
            else:
                calls.append(call)
    if has_deletion:
        calls.append("RESISTANT_INTERIM")
    if not calls:
        return "RESISTANT_INTERIM"
    return max(calls, key=lambda label: _R_CALL_RANK.get(label, 0))


def resolve_bdq_cfz_epistasis(
    graded_variants: list[NormalizedVariant],
    rules: RulesBundle,
    complete_deleted_genes: set[str] | None = None,
    partial_deleted_genes: set[str] | None = None,
) -> EpistasisOutcome:
    """Resolve binomial allele-frequency-aware Rv0678-mmpL5/mmpS5 epistasis."""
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
        v for v in graded_variants
        if v.gene in non_overridden_genes
        and v.base_call in RESISTANCE_CALLS
        and v.heteroresistance_tier not in NON_CALLABLE_TIERS
    ]
    rv0678_r = [
        v for v in graded_variants
        if v.gene == primary_gene
        and v.heteroresistance_tier not in NON_CALLABLE_TIERS
        and any(v.call_for_drug(d) in RESISTANCE_CALLS for d in (v.drugs or affected_drugs))
    ]
    rv_has_deletion = primary_gene in (complete_set | partial_set)
    suppressor_lofs = [
        v for v in graded_variants
        if v.gene in suppressor_genes
        and v.consequence in suppressor_consequences
        and v.heteroresistance_tier not in NON_CALLABLE_TIERS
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
        status = _resolve_epistasis_r_status(direct_target_r, ["bedaquiline"])
        direct_drugs = {d for v in direct_target_r for d in v.drugs}
        overridden: list[str] = []
        ambiguous: list[str] = []
        epi_warns: list[str] = []
        note = "Direct target mutation is not subject to mmpL5/mmpS5 epistasis override"
        if rv0678_r or rv_has_deletion:
            decision, _dec_note, epi_warns = evaluate_suppressor_override(
                rv0678_r, suppressor_lofs, has_complete_del, has_partial_del,
                rv_has_deletion, suppressor_genes_hit, epi_thresh,
            )
            if decision == "OVERRIDE":
                overridden = [d for d in affected_drugs if d not in direct_drugs]
                if overridden:
                    note = (
                        "Direct target mutation retains bedaquiline resistance; "
                        f"mmpL5 LoF overrides {', '.join(overridden)}"
                    )
            elif decision in ("AMBIGUOUS", "PUTATIVE_MMPS5"):
                ambiguous = [d for d in affected_drugs if d not in direct_drugs]
                if ambiguous:
                    note = (
                        "Direct target mutation retains bedaquiline resistance; "
                        f"unphased/partial/mmpS5-only LoF leaves {', '.join(ambiguous)} ambiguous"
                    )
        return EpistasisOutcome(
            status=status, audit_note=note, raw_rv0678_preserved=True,
            overridden_drugs=overridden, ambiguous_drugs=ambiguous, warnings=epi_warns,
        )

    if not rv0678_r and not rv_has_deletion:
        return EpistasisOutcome(
            status="NO_RV0678_RESISTANCE",
            audit_note="No Rv0678 resistance-associated variant detected",
            raw_rv0678_preserved=True,
        )

    decision, note, epi_warns = evaluate_suppressor_override(
        rv0678_r, suppressor_lofs, has_complete_del, has_partial_del,
        rv_has_deletion, suppressor_genes_hit, epi_thresh,
    )
    if decision == "NO_SUPPRESSOR":
        best = _resolve_epistasis_r_status(
            rv0678_r, affected_drugs, has_deletion=rv_has_deletion
        )
        return EpistasisOutcome(
            status=best, audit_note=note, raw_rv0678_preserved=True, warnings=epi_warns
        )
    if decision == "OVERRIDE":
        return EpistasisOutcome(
            status="EPISTATICALLY_SUSCEPTIBLE", audit_note=note,
            raw_rv0678_preserved=True, overridden_drugs=affected_drugs, warnings=epi_warns,
        )
    if decision == "PUTATIVE_MMPS5":
        return EpistasisOutcome(
            status="EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST", audit_note=note,
            raw_rv0678_preserved=True, ambiguous_drugs=affected_drugs, warnings=epi_warns,
        )
    return EpistasisOutcome(
        status="EPISTASIS_AMBIGUOUS_HETEROGENEOUS", audit_note=note,
        raw_rv0678_preserved=True, ambiguous_drugs=affected_drugs, warnings=epi_warns,
    )
