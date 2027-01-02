"""Fitness-compensatory mutation stratification and transmission clustering."""

from __future__ import annotations

from tbscape._clinical import is_active_deletion
from tbscape.epistasis_engine import NON_CALLABLE_TIERS, RESISTANCE_CALLS
from tbscape.models import (
    CompensatoryCall,
    DeletionCall,
    NormalizedVariant,
    TransmissionTier,
)
from tbscape.rules_loader import RulesBundle


def score_compensatory_variants(
    graded_variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    rules: RulesBundle,
) -> tuple[dict[str, list[CompensatoryCall]], str]:
    """Stratify rpoA/rpoC/ahpC variants strictly separate from direct resistance calls."""
    comp_cfg = rules.compensatory_loci
    paired_reqs: dict[str, str] = comp_cfg["paired_primary_requirements"]
    tier1_map: dict[str, list[str]] = comp_cfg["tier1_confirmed_mutations"]
    tier2_genes = set(comp_cfg["tier2_putative_genes"])
    neutral_map: dict[str, list[dict[str, str]]] = rules.neutral_exclusions[
        "excluded_neutral_markers"
    ]

    primary_r_genes = {
        var.gene
        for var in graded_variants
        if var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and (
            var.base_call in RESISTANCE_CALLS
            or any(var.call_for_drug(d) in RESISTANCE_CALLS for d in var.drugs)
        )
    }
    for gene, del_call in deletions.items():
        if is_active_deletion(del_call):
            primary_r_genes.add(gene)

    grouped: dict[str, list[CompensatoryCall]] = {}
    export_tokens: list[str] = []

    for var in graded_variants:
        if var.gene not in paired_reqs:
            continue
        if var.heteroresistance_tier in NON_CALLABLE_TIERS:
            continue

        hgvs = var.who_hgvs or "unknown"
        paired_gene = paired_reqs[var.gene]
        excluded_set = {str(item["variant"]) for item in neutral_map.get(var.gene, [])}
        tier1_set = set(tier1_map.get(var.gene, []))

        if hgvs in excluded_set:
            call = CompensatoryCall(
                gene=var.gene,
                who_hgvs=hgvs,
                paired_primary_gene=paired_gene,
                tier="EXCLUDED_NEUTRAL_LINEAGE_MARKER",
                note="Excluded vertically inherited neutral marker (Comas et al., 2012)",
            )
        elif paired_gene not in primary_r_genes:
            call = CompensatoryCall(
                gene=var.gene,
                who_hgvs=hgvs,
                paired_primary_gene=paired_gene,
                tier="UNPAIRED_NON_RESISTANT_CONTEXT",
                note=f"No primary {paired_gene} resistance detected",
            )
        elif hgvs in tier1_set:
            call = CompensatoryCall(
                gene=var.gene,
                who_hgvs=hgvs,
                paired_primary_gene=paired_gene,
                tier="TIER_1_CONFIRMED_COMPENSATORY",
                note="Confirmed homoplastic compensatory mutation",
            )
            export_tokens.append(f"{var.gene}:{hgvs}[TIER_1]")
        elif var.gene in tier2_genes and var.consequence not in (
            "synonymous",
            "intergenic",
            "promoter",
            "non_coding",
        ):
            call = CompensatoryCall(
                gene=var.gene,
                who_hgvs=hgvs,
                paired_primary_gene=paired_gene,
                tier="TIER_2_PUTATIVE_COMPENSATORY",
                note=(
                    "TIER_2_CHECK_HOMOPLASY: single-isolate WGS cannot confirm phylogenetic "
                    "homoplasy or exclude lineage-specific neutral non-synonymous variants"
                ),
            )
            export_tokens.append(f"{var.gene}:{hgvs}[TIER_2]")
        else:
            call = CompensatoryCall(
                gene=var.gene,
                who_hgvs=hgvs,
                paired_primary_gene=paired_gene,
                tier="EXCLUDED_NEUTRAL_LINEAGE_MARKER",
                note="Synonymous or uncharacterized non-compensatory variant",
            )

        grouped.setdefault(var.gene, []).append(call)

    summary = ";".join(sorted(export_tokens)) if export_tokens else "none"
    return grouped, summary


def classify_transmission_cluster(
    min_snp_distance: int | None, rules: RulesBundle
) -> TransmissionTier:
    """Classify isolate transmission clustering using Walker et al. (2013) SNP thresholds."""
    if min_snp_distance is None:
        return "NOT_PROVIDED"
    cfg = rules.thresholds["transmission_clustering"]
    if min_snp_distance <= int(cfg["direct_recent_max_snps"]):
        return "DIRECT_RECENT_CLUSTER"
    if min_snp_distance <= int(cfg["plausible_cluster_max_snps"]):
        return "PLAUSIBLE_TRANSMISSION_CLUSTER"
    return "UNCLUSTERED"


def has_eis_promoter_lof_epistasis_candidate(
    graded_variants: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    rules: RulesBundle,
) -> bool:
    """Detect co-occurring eis promoter resistance and eis CDS LoF without overriding R."""
    lof_consequences = set(rules.who_expert_rules["lof_consequences"])
    has_promoter_r = any(
        var.gene == "eis"
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and var.consequence == "promoter"
        and any(var.call_for_drug(d) in RESISTANCE_CALLS for d in var.drugs)
        for var in graded_variants
    )
    if not has_promoter_r:
        return False
    has_cds_lof = any(
        var.gene == "eis"
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and var.consequence in lof_consequences
        for var in graded_variants
    )
    eis_del = deletions.get("eis")
    has_complete_del = eis_del is not None and eis_del.classification == "COMPLETE_GENE_DELETION"
    return has_cds_lof or has_complete_del
