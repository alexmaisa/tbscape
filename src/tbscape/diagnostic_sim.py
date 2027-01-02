"""In silico rapid molecular diagnostic probe-escape and blind-spot simulator."""

from __future__ import annotations

from typing import Any

from tbscape._diag_helpers import (
    ESCAPE_CATEGORIES,
    cumulative_hit,
    detectable_surrogate_vars,
    effective_drugs,
    is_active_deletion_call,
    is_in_marker_set,
    is_inside_target,
    is_tm_excluded_silent,
    marker_set,
    matches_target_for_drug,
    resolve_deletion_category,
    targets_for_drug,
    variant_is_neutral_for_drug,
    variant_is_resistant,
)
from tbscape.epistasis_engine import NON_CALLABLE_TIERS, RESISTANCE_CALLS
from tbscape.models import (
    DeletionCall,
    DiscordanceCategory,
    EpistasisOutcome,
    NormalizedVariant,
)
from tbscape.rules_loader import RulesBundle

_NON_PROBE_COMPENSATORY = {"rpoA", "rpoC"}
_SV_DELETION_CONSEQUENCES = {"large_deletion", "feature_ablation"}


def _evaluate_drug_on_assay(
    assay_id: str,
    assay_cfg: dict[str, Any],
    drug: str,
    variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    epistasis: EpistasisOutcome,
    rules: RulesBundle,
    lineage_markers: dict[str, set[str]],
    excluded_markers: dict[str, set[str]],
    lod_overrides: dict[str, float] | None = None,
) -> tuple[DiscordanceCategory, list[str]]:
    blind_spots = rules.diagnostic_panels["structural_blind_spots"]
    bpalm_drugs = set(blind_spots["bpalm_drugs"])
    tier1_lof: dict[str, list[str]] = rules.who_expert_rules["tier1_lof_genes"]
    lod = (
        lod_overrides[assay_id]
        if lod_overrides and assay_id in lod_overrides
        else float(assay_cfg["practical_vaf_lod"])
    )
    eff_drugs = effective_drugs(assay_id, drug)
    overridden = drug in epistasis.overridden_drugs
    local_warnings: list[str] = []

    matching_dels = [
        del_call
        for gene, del_call in sorted(deletions.items())
        if gene in tier1_lof
        and bool(set(tier1_lof[gene]) & eff_drugs)
        and not (overridden and gene == "Rv0678")
        and is_active_deletion_call(del_call)
    ]
    matching_sv_vars = [
        var
        for var in variants
        if var.gene in tier1_lof
        and bool(set(tier1_lof[var.gene]) & eff_drugs)
        and not (overridden and var.gene == "Rv0678")
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and var.consequence in _SV_DELETION_CONSEQUENCES
    ]
    has_active_tier1_deletion = bool(matching_dels or matching_sv_vars)

    if drug in bpalm_drugs:
        has_non_rv_r = (
            any(d_call.gene != "Rv0678" for d_call in matching_dels)
            or any(v.gene != "Rv0678" for v in matching_sv_vars)
            or any(
                var.gene not in _NON_PROBE_COMPENSATORY
                and var.gene != "Rv0678"
                and var.heteroresistance_tier not in NON_CALLABLE_TIERS
                and variant_is_resistant(var, eff_drugs)
                for var in variants
            )
        )
        if has_active_tier1_deletion or any(
            var.gene not in _NON_PROBE_COMPENSATORY
            and var.heteroresistance_tier not in NON_CALLABLE_TIERS
            and variant_is_resistant(var, eff_drugs)
            and not (overridden and var.gene == "Rv0678")
            for var in variants
        ):
            if drug in epistasis.ambiguous_drugs and not has_non_rv_r:
                local_warnings.append("BPALM_BLIND_SPOT_EPISTASIS_AMBIGUOUS")
            return "ASSAY_BLIND_SPOT_BPALM", local_warnings

    all_targets = targets_for_drug(assay_cfg, drug)
    direct_targets = [t for t in all_targets if not t.get("surrogate_compensatory", False)]
    surrogate_targets = [t for t in all_targets if t.get("surrogate_compensatory", False)]

    drug_vars = [
        var
        for var in variants
        if bool(set(var.drugs) & eff_drugs)
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and var.gene not in _NON_PROBE_COMPENSATORY
    ]
    r_vars = [
        var
        for var in drug_vars
        if variant_is_resistant(var, eff_drugs)
        and not (overridden and var.gene == "Rv0678")
    ]
    neutral_vars = [
        var
        for var in drug_vars
        if variant_is_neutral_for_drug(
            var, drug, eff_drugs, allow_rrs_per_drug=(assay_id == "xpert_mtb_xdr")
        )
    ]

    in_target = [
        var for var in r_vars if any(matches_target_for_drug(var, t, drug) for t in direct_targets)
    ]
    off_target = [
        var
        for var in r_vars
        if not any(matches_target_for_drug(var, t, drug) for t in direct_targets)
    ]
    known_single_detectable = [var for var in in_target if var.vaf is not None and var.vaf >= lod]
    missing_vaf_in_target = [var for var in in_target if var.vaf is None]
    single_detectable = known_single_detectable + missing_vaf_in_target
    cumulative_detectable = cumulative_hit(in_target, direct_targets, drug, lod)
    surrogate_hits = detectable_surrogate_vars(
        variants, surrogate_targets, excluded_markers, lineage_markers, lod
    )

    if has_active_tier1_deletion:
        if single_detectable or cumulative_detectable:
            if not known_single_detectable and cumulative_detectable:
                local_warnings.append("CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION")
            elif not known_single_detectable and missing_vaf_in_target:
                local_warnings.append("ASSAY_LOD_UNVERIFIED_MISSING_VAF")
            local_warnings.append("CO_OCCURRING_SECONDARY_ESCAPE_VARIANT")
            return "CONCORDANT_DETECTED", local_warnings
        if surrogate_hits:
            local_warnings.append("DETECTED_VIA_AHPC_SURROGATE")
            return "CONCORDANT_DETECTED", local_warnings
        del_cat, del_warnings = resolve_deletion_category(
            matching_dels, matching_sv_vars, direct_targets
        )
        local_warnings.extend(del_warnings)
        return del_cat, local_warnings

    if r_vars:
        if single_detectable or cumulative_detectable:
            if not known_single_detectable and cumulative_detectable:
                local_warnings.append("CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION")
            elif not known_single_detectable and missing_vaf_in_target:
                local_warnings.append("ASSAY_LOD_UNVERIFIED_MISSING_VAF")
            if off_target or any(var.vaf is not None and var.vaf < lod for var in in_target):
                local_warnings.append("CO_OCCURRING_SECONDARY_ESCAPE_VARIANT")
            return "CONCORDANT_DETECTED", local_warnings
        if surrogate_hits:
            local_warnings.append("DETECTED_VIA_AHPC_SURROGATE")
            return "CONCORDANT_DETECTED", local_warnings
        if off_target:
            return "ESCAPE_OFF_TARGET_VARIANT", local_warnings
        return "ESCAPE_LOW_VAF_HETERORESISTANCE", local_warnings

    in_target_neutral: list[NormalizedVariant] = []
    for var in neutral_vars:
        if is_in_marker_set(var, lineage_markers):
            continue
        if not any(matches_target_for_drug(var, t, drug) for t in direct_targets):
            continue
        if is_tm_excluded_silent(var, assay_cfg):
            local_warnings.append("ULTRA_TM_SILENT_VARIANT_EXCLUDED")
            continue
        in_target_neutral.append(var)

    if any(var.vaf is None or var.vaf >= lod for var in in_target_neutral) or cumulative_hit(
        in_target_neutral, direct_targets, drug, lod
    ):
        return "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT", local_warnings

    if surrogate_hits:
        local_warnings.append("UNPAIRED_AHPC_SURROGATE_PROBE_SHIFT")
        return "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT", local_warnings

    return "CONCORDANT_SUSCEPTIBLE", local_warnings


def simulate_diagnostics(
    variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    epistasis: EpistasisOutcome,
    rules: RulesBundle,
    lod_overrides: dict[str, float] | None = None,
) -> tuple[dict[str, dict[str, DiscordanceCategory]], int, int, int, int, list[str]]:
    """Evaluate configured rapid assays and compute escape, dropout, and blind-spot flags."""
    assays: dict[str, dict[str, Any]] = rules.diagnostic_panels["assays"]
    blind_spots = rules.diagnostic_panels["structural_blind_spots"]
    bpalm_drugs = set(blind_spots["bpalm_drugs"])
    bpalm_genes = set(blind_spots["bpalm_genes_absent_from_xpert_xdr"])
    lineage_markers = marker_set(rules, "probe_neutral_lineage_markers")
    excluded_markers = marker_set(rules, "excluded_neutral_markers")

    results: dict[str, dict[str, DiscordanceCategory]] = {}
    extra_warnings: set[str] = set()
    for assay_id in sorted(assays):
        assay_cfg = assays[assay_id]
        drugs_to_eval = sorted(set(assay_cfg["drugs_covered"]) | bpalm_drugs)
        assay_results: dict[str, DiscordanceCategory] = {}
        for drug in drugs_to_eval:
            category, local_warnings = _evaluate_drug_on_assay(
                assay_id=assay_id,
                assay_cfg=assay_cfg,
                drug=drug,
                variants=variants,
                deletions=deletions,
                epistasis=epistasis,
                rules=rules,
                lineage_markers=lineage_markers,
                excluded_markers=excluded_markers,
                lod_overrides=lod_overrides,
            )
            extra_warnings.update(local_warnings)
            if drug in assay_cfg["drugs_covered"] or category == "ASSAY_BLIND_SPOT_BPALM":
                assay_results[drug] = category
            for var in variants:
                if (
                    var.heteroresistance_tier not in NON_CALLABLE_TIERS
                    and is_in_marker_set(var, lineage_markers)
                    and any(is_inside_target(var, t) for t in targets_for_drug(assay_cfg, drug))
                ):
                    extra_warnings.add("NEUTRAL_LINEAGE_POLYMORPHISM_IN_PROBE")
        results[assay_id] = assay_results

    xpert_escape = int(
        any(
            cat in ESCAPE_CATEGORIES
            for assay_id in ("xpert_mtb_rif_ultra", "xpert_mtb_xdr")
            for cat in results.get(assay_id, {}).values()
        )
    )
    xpert_probe_dropout = int(
        any(
            cat == "PROBE_DROPOUT_INDETERMINATE_DELETION"
            for assay_id in ("xpert_mtb_rif_ultra", "xpert_mtb_xdr")
            for cat in results.get(assay_id, {}).values()
        )
    )
    bpalm_blind_spot = int(
        any(
            cat == "ASSAY_BLIND_SPOT_BPALM"
            for assay_map in results.values()
            for cat in assay_map.values()
        )
    )
    bpalm_group3_monitored = int(
        any(
            var.heteroresistance_tier not in NON_CALLABLE_TIERS
            and var.gene in bpalm_genes
            and var.base_call not in RESISTANCE_CALLS
            and var.who_group == 3
            for var in variants
        )
    )
    return (
        results,
        xpert_escape,
        xpert_probe_dropout,
        bpalm_blind_spot,
        bpalm_group3_monitored,
        sorted(extra_warnings),
    )
