"""Helper predicates and target matching utilities for diagnostic_sim."""

from __future__ import annotations

from typing import Any

from tbscape.epistasis_engine import NON_CALLABLE_TIERS, RESISTANCE_CALLS
from tbscape.models import DeletionCall, DiscordanceCategory, NormalizedVariant
from tbscape.rules_loader import RulesBundle

NEUTRAL_CALLS = {"SUSCEPTIBLE_INTERIM", "SUSCEPTIBLE_BENIGN"}
XDR_FQ_DRUGS = {"fluoroquinolones", "levofloxacin", "moxifloxacin"}
ESCAPE_CATEGORIES = {
    "ESCAPE_OFF_TARGET_VARIANT",
    "ESCAPE_LARGE_DELETION",
    "ESCAPE_LOW_VAF_HETERORESISTANCE",
    "ESCAPE_LARGE_DELETION_WILDTYPE_FN",
    "LARGE_DELETION_PROBE_OVERLAP_UNKNOWN",
}


def targets_for_drug(assay_cfg: dict[str, Any], drug: str) -> list[dict[str, Any]]:
    """Return all configured assay target windows covering the requested drug."""
    targets: list[dict[str, Any]] = assay_cfg["targets"]
    return [target for target in targets if drug in target.get("drugs", [])]


def effective_drugs(assay_id: str, drug: str) -> set[str]:
    """Expand Xpert MTB/XDR fluoroquinolones to LFX/MFX without collapsing OFX/CIP."""
    if assay_id == "xpert_mtb_xdr" and drug == "fluoroquinolones":
        return set(XDR_FQ_DRUGS)
    return {drug}


def is_active_deletion_call(del_call: DeletionCall) -> bool:
    """Return True for active deletions excluding low-mappability partial calls."""
    if del_call.classification == "COMPLETE_GENE_DELETION":
        return True
    return (
        del_call.classification == "PARTIAL_LARGE_DELETION"
        and del_call.confidence != "CHECK_LOW_MAPPABILITY"
    )


def is_inside_target(variant: NormalizedVariant, target: dict[str, Any]) -> bool:
    """Check 1-based inclusive overlap between variant span and probe target window."""
    if variant.pos is None:
        return False
    g_start = int(target["genomic_start_1based"])
    g_end = int(target["genomic_end_1based"])
    var_start = variant.pos
    var_end = variant.pos + max(0, len(variant.ref) - 1) if variant.ref else variant.pos
    return var_start <= g_end and var_end >= g_start


def matches_target_for_drug(
    variant: NormalizedVariant,
    target: dict[str, Any],
    drug: str,
) -> bool:
    """Check genomic overlap and optional allele-specific probe restriction for a drug."""
    if not is_inside_target(variant, target):
        return False
    allele_specific: dict[str, list[str]] = target.get("allele_specific_drugs", {})
    if drug in allele_specific:
        return bool(variant.who_hgvs and variant.who_hgvs in set(allele_specific[drug]))
    return True


def variant_is_resistant(variant: NormalizedVariant, eff_drugs: set[str]) -> bool:
    """Return True if the variant confers resistance to any drug in eff_drugs."""
    return any(
        variant.call_for_drug(d) in RESISTANCE_CALLS
        for d in variant.drugs
        if d in eff_drugs
    )


def variant_is_neutral_for_drug(
    variant: NormalizedVariant,
    drug: str,
    eff_drugs: set[str],
    allow_rrs_per_drug: bool,
) -> bool:
    """Evaluate neutrality, allowing per-drug rrs probe-shift checks on Xpert XDR."""
    if allow_rrs_per_drug and variant.gene == "rrs":
        grp = (
            variant.drug_who_groups.get(drug, variant.who_group)
            if variant.drug_who_groups
            else variant.who_group
        )
        d_call = variant.call_for_drug(drug)
        return d_call not in RESISTANCE_CALLS and (grp in (4, 5) or d_call in NEUTRAL_CALLS)
    if variant.base_call in RESISTANCE_CALLS:
        return False
    if any(call in RESISTANCE_CALLS for call in variant.drug_base_calls.values()):
        return False
    for d in sorted(eff_drugs):
        if d not in variant.drugs:
            continue
        grp = (
            variant.drug_who_groups.get(d, variant.who_group)
            if variant.drug_who_groups
            else variant.who_group
        )
        if grp in (4, 5) or variant.call_for_drug(d) in NEUTRAL_CALLS:
            return True
    return False


def marker_set(rules: RulesBundle, section: str) -> dict[str, set[str]]:
    """Load a gene -> variant set mapping from rules.neutral_exclusions."""
    raw: dict[str, list[dict[str, str]]] = rules.neutral_exclusions.get(section, {})
    return {gene: {str(item["variant"]) for item in items} for gene, items in raw.items()}


def is_in_marker_set(variant: NormalizedVariant, markers: dict[str, set[str]]) -> bool:
    """Return True when variant.who_hgvs is listed under its gene in markers."""
    return bool(variant.who_hgvs and variant.who_hgvs in markers.get(variant.gene, set()))


def is_tm_excluded_silent(variant: NormalizedVariant, assay_cfg: dict[str, Any]) -> bool:
    """Return True for silent variants masked by Xpert MTB/RIF Ultra sloppy-molecular-beacon Tm."""
    tm_map: dict[str, list[str]] = assay_cfg.get("tm_excluded_silent_variants", {})
    return bool(variant.who_hgvs and variant.who_hgvs in set(tm_map.get(variant.gene, ())))


def cumulative_hit(
    candidates: list[NormalizedVariant],
    targets: list[dict[str, Any]],
    drug: str,
    lod: float,
) -> bool:
    """Return True if unphased known-VAF variants within a target window sum to >= LoD."""
    for target in targets:
        known_vafs = [
            var.vaf
            for var in candidates
            if matches_target_for_drug(var, target, drug) and var.vaf is not None
        ]
        if len(known_vafs) > 1 and min(1.0, sum(known_vafs)) >= lod:
            return True
    return False


def resolve_deletion_category(
    matching_dels: list[DeletionCall],
    matching_sv_vars: list[NormalizedVariant],
    direct_targets: list[dict[str, Any]],
) -> tuple[DiscordanceCategory, list[str]]:
    """Distinguish probe-sparing FN escape, probe-spanning dropout, and unknown overlap."""
    overlaps: list[bool | None] = [d.overlaps_probe_window for d in matching_dels]
    for sv in matching_sv_vars:
        if sv.pos is None:
            overlaps.append(None)
        else:
            overlaps.append(any(is_inside_target(sv, t) for t in direct_targets))
    if any(ov is False for ov in overlaps):
        return "ESCAPE_LARGE_DELETION_WILDTYPE_FN", []
    if any(ov is None for ov in overlaps):
        return (
            "LARGE_DELETION_PROBE_OVERLAP_UNKNOWN",
            ["DELETION_PROBE_OVERLAP_UNKNOWN_REGION_BED"],
        )
    return "PROBE_DROPOUT_INDETERMINATE_DELETION", ["XPERT_PROBE_DROPOUT_INDETERMINATE"]


def detectable_surrogate_vars(
    variants: list[NormalizedVariant],
    surrogate_targets: list[dict[str, Any]],
    excluded_markers: dict[str, set[str]],
    lineage_markers: dict[str, set[str]],
    lod: float,
) -> list[NormalizedVariant]:
    """Find non-excluded, detectable variants inside surrogate compensatory windows."""
    hits: list[NormalizedVariant] = []
    for var in variants:
        if var.heteroresistance_tier in NON_CALLABLE_TIERS:
            continue
        if is_in_marker_set(var, excluded_markers) or is_in_marker_set(var, lineage_markers):
            continue
        if var.vaf is not None and var.vaf < lod:
            continue
        if any(
            var.gene == str(t.get("gene", "")) and is_inside_target(var, t)
            for t in surrogate_targets
        ):
            hits.append(var)
    return hits
