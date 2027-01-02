"""In silico rapid molecular diagnostic probe-escape and blind-spot simulator."""

from __future__ import annotations

from typing import Any

from tbscape.epistasis_engine import RESISTANCE_CALLS
from tbscape.models import (
    DeletionCall,
    DiscordanceCategory,
    EpistasisOutcome,
    NormalizedVariant,
)
from tbscape.rules_loader import RulesBundle

NEUTRAL_CALLS = {"SUSCEPTIBLE_INTERIM", "SUSCEPTIBLE_BENIGN"}
_NON_PROBE_COMPENSATORY = {"rpoA", "rpoC"}
_SV_DELETION_CONSEQUENCES = {"large_deletion", "feature_ablation"}


def _targets_for_drug(assay_cfg: dict[str, Any], drug: str) -> list[dict[str, Any]]:
    targets: list[dict[str, Any]] = assay_cfg["targets"]
    return [target for target in targets if drug in target.get("drugs", [])]


def _is_inside_target(variant: NormalizedVariant, target: dict[str, Any]) -> bool:
    if variant.pos is None:
        return False
    g_start = int(target["genomic_start_1based"])
    g_end = int(target["genomic_end_1based"])
    var_start = variant.pos
    var_end = variant.pos + max(0, len(variant.ref) - 1) if variant.ref else variant.pos
    return var_start <= g_end and var_end >= g_start


def _is_globally_neutral(variant: NormalizedVariant) -> bool:
    """Return True only when the variant confers no resistance call on any drug."""
    if variant.base_call in RESISTANCE_CALLS:
        return False
    return all(call not in RESISTANCE_CALLS for call in variant.drug_base_calls.values())


def _probe_neutral_lineage_set(rules: RulesBundle) -> dict[str, set[str]]:
    raw: dict[str, list[dict[str, str]]] = rules.neutral_exclusions.get(
        "probe_neutral_lineage_markers", {}
    )
    return {gene: {str(item["variant"]) for item in items} for gene, items in raw.items()}


def _is_probe_neutral_lineage(
    variant: NormalizedVariant, lineage_markers: dict[str, set[str]]
) -> bool:
    return bool(
        variant.who_hgvs and variant.who_hgvs in lineage_markers.get(variant.gene, set())
    )


def _evaluate_drug_on_assay(
    assay_id: str,
    assay_cfg: dict[str, Any],
    drug: str,
    variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    epistasis: EpistasisOutcome,
    rules: RulesBundle,
    lineage_markers: dict[str, set[str]],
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
    overridden = drug in epistasis.overridden_drugs
    local_warnings: list[str] = []

    has_active_tier1_deletion = any(
        gene in tier1_lof
        and drug in tier1_lof[gene]
        and not (overridden and gene == "Rv0678")
        and del_call.classification in ("COMPLETE_GENE_DELETION", "PARTIAL_LARGE_DELETION")
        for gene, del_call in sorted(deletions.items())
    ) or any(
        var.gene in tier1_lof
        and drug in tier1_lof[var.gene]
        and not (overridden and var.gene == "Rv0678")
        and var.heteroresistance_tier != "FILTERED_NOISE"
        and var.consequence in _SV_DELETION_CONSEQUENCES
        for var in variants
    )

    # Priority 1: ASSAY_BLIND_SPOT_BPALM (Group 1/2, Tier 1 LoF variant, or active deletion)
    if drug in bpalm_drugs:
        if has_active_tier1_deletion:
            return "ASSAY_BLIND_SPOT_BPALM", local_warnings
        for var in variants:
            if (
                var.gene not in _NON_PROBE_COMPENSATORY
                and var.heteroresistance_tier != "FILTERED_NOISE"
                and drug in var.drugs
                and var.call_for_drug(drug) in RESISTANCE_CALLS
                and not (overridden and var.gene == "Rv0678")
            ):
                return "ASSAY_BLIND_SPOT_BPALM", local_warnings

    drug_vars = [
        var
        for var in variants
        if drug in var.drugs
        and var.heteroresistance_tier != "FILTERED_NOISE"
        and var.gene not in _NON_PROBE_COMPENSATORY
    ]
    targets = _targets_for_drug(assay_cfg, drug)

    r_vars = [
        var
        for var in drug_vars
        if var.call_for_drug(drug) in RESISTANCE_CALLS
        and not (overridden and var.gene == "Rv0678")
    ]
    neutral_vars = [
        var
        for var in drug_vars
        if _is_globally_neutral(var)
        and (
            (var.drug_who_groups.get(drug, var.who_group) if var.drug_who_groups else var.who_group)
            in (4, 5)
            or var.call_for_drug(drug) in NEUTRAL_CALLS
        )
    ]

    in_target = [
        var for var in r_vars if any(_is_inside_target(var, t) for t in targets)
    ]
    off_target = [
        var for var in r_vars if not any(_is_inside_target(var, t) for t in targets)
    ]
    known_single_detectable = [
        var for var in in_target if var.vaf is not None and var.vaf >= lod
    ]
    missing_vaf_in_target = [var for var in in_target if var.vaf is None]
    single_detectable = known_single_detectable + missing_vaf_in_target
    cumulative_detectable = False
    for target in targets:
        known_vafs = [
            var.vaf
            for var in in_target
            if _is_inside_target(var, target) and var.vaf is not None
        ]
        if len(known_vafs) > 1 and min(1.0, sum(known_vafs)) >= lod:
            cumulative_detectable = True
            break

    # Priority 2: ESCAPE_LARGE_DELETION unless a co-occurring on-target signal is detectable.
    if has_active_tier1_deletion:
        if single_detectable or cumulative_detectable:
            if not known_single_detectable and cumulative_detectable:
                local_warnings.append("CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION")
            elif not known_single_detectable and missing_vaf_in_target:
                local_warnings.append("ASSAY_LOD_UNVERIFIED_MISSING_VAF")
            local_warnings.append("CO_OCCURRING_SECONDARY_ESCAPE_VARIANT")
            return "CONCORDANT_DETECTED", local_warnings
        return "ESCAPE_LARGE_DELETION", local_warnings

    if r_vars:
        if single_detectable or cumulative_detectable:
            if not known_single_detectable and cumulative_detectable:
                local_warnings.append("CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION")
            elif not known_single_detectable and missing_vaf_in_target:
                local_warnings.append("ASSAY_LOD_UNVERIFIED_MISSING_VAF")
            if off_target or any(var.vaf is not None and var.vaf < lod for var in in_target):
                local_warnings.append("CO_OCCURRING_SECONDARY_ESCAPE_VARIANT")
            return "CONCORDANT_DETECTED", local_warnings

        # Priority 3: ESCAPE_OFF_TARGET_VARIANT (no detectable on-target signal exists)
        if off_target:
            return "ESCAPE_OFF_TARGET_VARIANT", local_warnings

        # Priority 4: ESCAPE_LOW_VAF_HETERORESISTANCE
        return "ESCAPE_LOW_VAF_HETERORESISTANCE", local_warnings

    # Priority 5: FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT
    # Exclude cataloged universal natural lineage polymorphisms and sub-LoD neutral alleles.
    in_target_neutral = [
        var
        for var in neutral_vars
        if not _is_probe_neutral_lineage(var, lineage_markers)
        and any(_is_inside_target(var, t) for t in targets)
    ]
    neutral_single_ok = any(var.vaf is None or var.vaf >= lod for var in in_target_neutral)
    neutral_cum_ok = any(
        len(vafs) > 1 and min(1.0, sum(vafs)) >= lod
        for target in targets
        for vafs in [
            [
                var.vaf
                for var in in_target_neutral
                if _is_inside_target(var, target) and var.vaf is not None
            ]
        ]
    )
    if neutral_single_ok or neutral_cum_ok:
        return "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT", local_warnings

    # Priority 6: CONCORDANT_SUSCEPTIBLE (no resistance variant or probe-shifting neutral)
    return "CONCORDANT_SUSCEPTIBLE", local_warnings


def simulate_diagnostics(
    variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    epistasis: EpistasisOutcome,
    rules: RulesBundle,
    lod_overrides: dict[str, float] | None = None,
) -> tuple[dict[str, dict[str, DiscordanceCategory]], int, int, int, list[str]]:
    """Evaluate all configured rapid assays and compute separate blind-spot/lineage flags."""
    assays: dict[str, dict[str, Any]] = rules.diagnostic_panels["assays"]
    blind_spots = rules.diagnostic_panels["structural_blind_spots"]
    bpalm_drugs = set(blind_spots["bpalm_drugs"])
    bpalm_genes = set(blind_spots["bpalm_genes_absent_from_xpert_xdr"])
    lineage_markers = _probe_neutral_lineage_set(rules)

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
                lod_overrides=lod_overrides,
            )
            extra_warnings.update(local_warnings)
            if drug in assay_cfg["drugs_covered"] or category == "ASSAY_BLIND_SPOT_BPALM":
                assay_results[drug] = category
            for var in variants:
                if (
                    var.heteroresistance_tier != "FILTERED_NOISE"
                    and _is_probe_neutral_lineage(var, lineage_markers)
                    and any(_is_inside_target(var, t) for t in _targets_for_drug(assay_cfg, drug))
                ):
                    extra_warnings.add("NEUTRAL_LINEAGE_POLYMORPHISM_IN_PROBE")
        results[assay_id] = assay_results

    escape_categories = {
        "ESCAPE_OFF_TARGET_VARIANT",
        "ESCAPE_LARGE_DELETION",
        "ESCAPE_LOW_VAF_HETERORESISTANCE",
    }
    xpert_escape = 0
    for assay_id in ("xpert_mtb_rif_ultra", "xpert_mtb_xdr"):
        if any(cat in escape_categories for cat in results.get(assay_id, {}).values()):
            xpert_escape = 1
            break

    bpalm_blind_spot = int(
        any(
            cat == "ASSAY_BLIND_SPOT_BPALM"
            for assay_map in results.values()
            for cat in assay_map.values()
        )
    )
    bpalm_group3_monitored = int(
        any(
            var.heteroresistance_tier != "FILTERED_NOISE"
            and var.gene in bpalm_genes
            and var.base_call not in RESISTANCE_CALLS
            and var.who_group == 3
            for var in variants
        )
    )

    return (
        results,
        xpert_escape,
        bpalm_blind_spot,
        bpalm_group3_monitored,
        sorted(extra_warnings),
    )
