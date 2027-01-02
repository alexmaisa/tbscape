"""Single-sample deterministic audit orchestrator for TBScape."""

from __future__ import annotations

import json
from typing import Any

from tbscape import OUTPUT_SCHEMA_VERSION, __version__
from tbscape._clinical import (
    build_clinical_stratification,
    build_drug_npv_caveats,
    derive_dr_profile,
    derive_dr_profile_ambiguity_flags,
    has_asymmetric_nitroimidazole_lof,
    is_active_deletion,
)
from tbscape.compensatory_scorer import (
    has_eis_promoter_lof_epistasis_candidate,
    score_compensatory_variants,
)
from tbscape.coverage_auditor import audit_deletion_profile, evaluate_sample_qc
from tbscape.diagnostic_sim import simulate_diagnostics
from tbscape.epistasis_engine import (
    EPISTASIS_AMBIGUOUS_STATUSES,
    MINOR_RESISTANCE_CALLS,
    NON_CALLABLE_TIERS,
    RESISTANCE_CALLS,
    grade_variant,
    resolve_bdq_cfz_epistasis,
)
from tbscape.models import (
    DeletionAuditStatus,
    DeletionCall,
    EpistasisOutcome,
    NormalizedVariant,
    SampleAuditInput,
    TransmissionTier,
)
from tbscape.normalizer import normalize_variants
from tbscape.rules_loader import RulesBundle, load_rules_bundle

_CALL_SEVERITY = {
    "RESISTANT": 7,
    "RESISTANT_INTERIM": 6,
    "RESISTANT_MINOR_HETERO": 5,
    "RESISTANT_INTERIM_MINOR_HETERO": 4,
    "UNCERTAIN_MONITORED": 3,
    "SUSCEPTIBLE_INTERIM": 2,
    "SUSCEPTIBLE_BENIGN": 1,
}
_NON_PROBE_COMPENSATORY = {"rpoA", "rpoC"}


def _is_rv0678_fully_overridden(epistasis: EpistasisOutcome) -> bool:
    return epistasis.status == "EPISTATICALLY_SUSCEPTIBLE" and (
        "bedaquiline" in epistasis.overridden_drugs and "clofazimine" in epistasis.overridden_drugs
    )


def _effective_drug_call(var: NormalizedVariant, drug: str | None) -> str | None:
    d_call = var.call_for_drug(drug) if drug is not None else var.base_call
    if var.heteroresistance_tier == "MINOR_HETERORESISTANCE_WARNING":
        if d_call == "RESISTANT":
            return "RESISTANT_MINOR_HETERO"
        if d_call == "RESISTANT_INTERIM":
            return "RESISTANT_INTERIM_MINOR_HETERO"
    return d_call


def _pick_primary_call(
    graded: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    epistasis: EpistasisOutcome,
    rules: RulesBundle,
) -> str:
    rv_overridden = _is_rv0678_fully_overridden(epistasis)
    rv_ambiguous = epistasis.status in EPISTASIS_AMBIGUOUS_STATUSES
    candidates: list[str] = []
    for var in graded:
        if var.gene in _NON_PROBE_COMPENSATORY or var.heteroresistance_tier in NON_CALLABLE_TIERS:
            continue
        if rv_overridden and var.gene == "Rv0678":
            continue
        if var.drugs:
            for drug in var.drugs:
                if var.gene == "Rv0678" and (
                    drug in epistasis.overridden_drugs
                    or (rv_ambiguous and drug in epistasis.ambiguous_drugs)
                ):
                    continue
                d_call = _effective_drug_call(var, drug)
                if d_call is not None:
                    candidates.append(d_call)
        elif var.base_call is not None and not (rv_ambiguous and var.gene == "Rv0678"):
            eff_base = _effective_drug_call(var, None)
            if eff_base is not None:
                candidates.append(eff_base)

    tier1_lof = rules.who_expert_rules["tier1_lof_genes"]
    for gene, del_call in deletions.items():
        if rv_overridden and gene == "Rv0678":
            continue
        if rv_ambiguous and gene == "Rv0678":
            continue
        if gene in tier1_lof and is_active_deletion(del_call):
            candidates.append("RESISTANT_INTERIM")

    if not candidates:
        if rv_overridden:
            return "EPISTATICALLY_SUSCEPTIBLE"
        if rv_ambiguous:
            return epistasis.status
        return "SUSCEPTIBLE"
    return max(candidates, key=lambda label: _CALL_SEVERITY.get(label, 0))


def _deletion_audit_status(
    qc_status: str,
    profiles_present: bool,
    degraded_region_bed: bool,
) -> DeletionAuditStatus:
    if qc_status == "FAIL_QC":
        return "DISABLED_FAIL_QC"
    if not profiles_present:
        return "NOT_EVALUATED_MISSING_COVERAGE_INPUT"
    if degraded_region_bed:
        return "DEGRADED_REGION_BED_PARTIAL_NOT_EVALUATED"
    return "FULL_PER_BASE"


def audit_sample_model(
    sample: SampleAuditInput,
    rules: RulesBundle | None = None,
    lod_overrides: dict[str, float] | None = None,
    transmission_cluster_tier: TransmissionTier = "NOT_PROVIDED",
) -> dict[str, Any]:
    """Run the full deterministic single-sample TBScape audit pipeline."""
    bundle = rules or load_rules_bundle()
    qc_status, qc_pass_flag, kraken_status = evaluate_sample_qc(sample.qc, bundle)
    deletion_calling_disabled = qc_status == "FAIL_QC"

    # Preserve raw upstream variant payloads exactly (including None/null fields).
    raw_variants = [raw.model_dump() for raw in sample.variants]

    normalized = normalize_variants(sample.variants, bundle)
    graded = [grade_variant(var, bundle, qc_status=qc_status) for var in normalized]

    profiles = list(sample.coverage_profiles)
    if sample.coverage_profile is not None:
        profiles.append(sample.coverage_profile)
    deletion_audit_status = _deletion_audit_status(
        qc_status=qc_status,
        profiles_present=bool(profiles),
        degraded_region_bed=sample.degraded_region_bed,
    )
    deletions: dict[str, DeletionCall] = {}
    for profile in sorted(profiles, key=lambda p: p.gene):
        deletions[profile.gene] = audit_deletion_profile(
            profile=profile,
            qc_status=qc_status,
            genome_median_depth=sample.qc.median_depth,
            rules=bundle,
        )

    complete_deleted = {
        gene
        for gene, del_call in deletions.items()
        if del_call.classification == "COMPLETE_GENE_DELETION"
    }
    partial_deleted = {
        gene
        for gene, del_call in deletions.items()
        if del_call.classification == "PARTIAL_LARGE_DELETION"
        and del_call.confidence != "CHECK_LOW_MAPPABILITY"
    }
    epistasis = resolve_bdq_cfz_epistasis(
        graded,
        bundle,
        complete_deleted_genes=complete_deleted,
        partial_deleted_genes=partial_deleted,
    )
    (
        diagnostics,
        xpert_escape_flag,
        xpert_probe_dropout_flag,
        bpalm_blind_spot_flag,
        bpalm_group3_monitored_flag,
        diag_warnings,
    ) = simulate_diagnostics(
        variants=graded,
        deletions=deletions,
        epistasis=epistasis,
        rules=bundle,
        lod_overrides=lod_overrides,
    )
    compensatory, comp_summary = score_compensatory_variants(graded, deletions, bundle)

    comp_genes = set(bundle.compensatory_loci["paired_primary_requirements"])
    tier1_lof = bundle.who_expert_rules["tier1_lof_genes"]
    drug_calls: dict[str, Any] = {}
    independent_bdq_cfz_r: set[str] = set()
    rif_variants: list[str] = []

    for var in graded:
        if var.gene in comp_genes or var.heteroresistance_tier in NON_CALLABLE_TIERS:
            continue
        if (
            var.gene == "rpoB"
            and var.call_for_drug("rifampicin") in RESISTANCE_CALLS
            and var.who_hgvs
        ):
            rif_variants.append(var.who_hgvs)
        for drug in var.drugs:
            d_call = _effective_drug_call(var, drug)
            if d_call is None:
                continue
            if var.gene != "Rv0678" and d_call in RESISTANCE_CALLS and drug in (
                "bedaquiline",
                "clofazimine",
            ):
                independent_bdq_cfz_r.add(drug)
            existing = drug_calls.get(drug)
            if existing is None or _CALL_SEVERITY.get(d_call, 0) > _CALL_SEVERITY.get(
                existing, 0
            ):
                drug_calls[drug] = d_call

    for gene, del_call in deletions.items():
        if gene in tier1_lof and is_active_deletion(del_call):
            for drug in tier1_lof[gene]:
                if gene != "Rv0678" and drug in ("bedaquiline", "clofazimine"):
                    independent_bdq_cfz_r.add(drug)
                existing = drug_calls.get(drug)
                if existing is None or _CALL_SEVERITY["RESISTANT_INTERIM"] > _CALL_SEVERITY.get(
                    existing, 0
                ):
                    drug_calls[drug] = "RESISTANT_INTERIM"

    if epistasis.status in (
        {"EPISTATICALLY_SUSCEPTIBLE"} | RESISTANCE_CALLS | EPISTASIS_AMBIGUOUS_STATUSES
    ):
        for drug in ("bedaquiline", "clofazimine"):
            if drug in epistasis.overridden_drugs and drug not in independent_bdq_cfz_r:
                drug_calls[drug] = "EPISTATICALLY_SUSCEPTIBLE"
            elif (
                drug in epistasis.ambiguous_drugs
                and drug not in independent_bdq_cfz_r
                and drug_calls.get(drug) in RESISTANCE_CALLS
            ):
                drug_calls[drug] = (
                    epistasis.status
                    if epistasis.status in EPISTASIS_AMBIGUOUS_STATUSES
                    else "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
                )
            elif (  # noqa: SIM114
                drug == "bedaquiline"
                and drug not in independent_bdq_cfz_r
                and epistasis.status in RESISTANCE_CALLS
                and drug_calls.get(drug) not in RESISTANCE_CALLS
            ):
                drug_calls[drug] = epistasis.status

    drug_calls["rifampicin_variants"] = sorted(set(rif_variants))
    dr_profile = derive_dr_profile(drug_calls)
    dr_profile_ambiguity_flags = derive_dr_profile_ambiguity_flags(
        dr_profile=dr_profile,
        drug_calls=drug_calls,
        epistasis=epistasis,
        independent_bdq_cfz_r=independent_bdq_cfz_r,
    )

    rv_overridden = _is_rv0678_fully_overridden(epistasis)
    var_warnings: set[str] = set()
    for var in graded:
        for w in var.warnings:
            if w == "BORDERLINE_RIF_MUTATION" and var.heteroresistance_tier in NON_CALLABLE_TIERS:
                continue
            var_warnings.add(w)
    if has_eis_promoter_lof_epistasis_candidate(graded, deletions, bundle):
        var_warnings.add("EIS_PROMOTER_LOF_EPISTASIS_CANDIDATE")
    if has_asymmetric_nitroimidazole_lof(graded, deletions, bundle):
        var_warnings.add("FBID_DLM_CROSS_RESISTANCE_UNCERTAIN")
    if any(
        isinstance(val, str) and val in MINOR_RESISTANCE_CALLS
        for key, val in drug_calls.items()
        if key != "rifampicin_variants"
    ):
        var_warnings.add("DRUG_CALL_BASED_ON_MINOR_HETERORESISTANCE_ONLY")

    warnings = sorted(
        var_warnings | set(epistasis.warnings) | set(diag_warnings) | set(sample.sample_warnings)
    )
    r_tiers = [
        var.heteroresistance_tier
        for var in graded
        if var.gene not in _NON_PROBE_COMPENSATORY
        and not (rv_overridden and var.gene == "Rv0678")
        and var.heteroresistance_tier is not None
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and (
            var.base_call in RESISTANCE_CALLS
            or any(var.call_for_drug(d) in RESISTANCE_CALLS for d in var.drugs)
        )
    ]
    unique_r_tiers = set(r_tiers)
    primary_tier = (
        r_tiers[0] if len(unique_r_tiers) == 1 else ("MIXED" if len(unique_r_tiers) > 1 else None)
    )
    borderline_rif = any(
        var.borderline_rif_mutation and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        for var in graded
    )
    primary_call = _pick_primary_call(graded, deletions, epistasis, bundle)

    return {
        "bdq_epistasis_note": epistasis.audit_note,
        "bdq_epistasis_status": epistasis.status,
        "borderline_rif_mutation": borderline_rif,
        "bpalm_group3_monitored_flag": bpalm_group3_monitored_flag,
        "bpalm_xdr_blind_spot_flag": bpalm_blind_spot_flag,
        "clinical_stratification": build_clinical_stratification(
            graded=graded,
            deletions=deletions,
            borderline_rif=borderline_rif,
            rules=bundle,
        ),
        "comp_mut_rpoA_rpoC_ahpC": comp_summary,
        "compensatory": {
            gene: [c.model_dump() for c in calls] for gene, calls in sorted(compensatory.items())
        },
        "deletion_audit_status": deletion_audit_status,
        "deletion_calling_disabled": deletion_calling_disabled,
        "deletions": {gene: call.model_dump() for gene, call in sorted(deletions.items())},
        "diagnostics": diagnostics,
        "dr_profile": dr_profile,
        "dr_profile_ambiguity_flags": dr_profile_ambiguity_flags,
        "drug_calls": dict(sorted(drug_calls.items())),
        "drug_npv_caveats": build_drug_npv_caveats(drug_calls, bundle),
        "execution_flags": dict(sorted(sample.execution_flags.items())),
        "heteroresistance_tier": primary_tier,
        "kraken2_status": kraken_status,
        "metadata": sample.metadata.model_dump(),
        "output_schema_version": OUTPUT_SCHEMA_VERSION,
        "primary_call": primary_call,
        "qc": sample.qc.model_dump(),
        "qc_pass_flag": qc_pass_flag,
        "qc_status": qc_status,
        "raw_variants": raw_variants,
        "rules_bundle_sha256": bundle.short_sha256,
        "rules_bundle_version": bundle.bundle_version,
        "sample_id": sample.sample_id,
        "tbscape_version": __version__,
        "transmission_cluster_tier": transmission_cluster_tier,
        "variants": [var.model_dump() for var in graded],
        "warnings": warnings,
        "xpert_escape_flag": xpert_escape_flag,
        "xpert_probe_dropout_flag": xpert_probe_dropout_flag,
    }


def audit_sample_dict(
    payload: dict[str, Any],
    rules: RulesBundle | None = None,
    lod_overrides: dict[str, float] | None = None,
    transmission_cluster_tier: TransmissionTier = "NOT_PROVIDED",
) -> dict[str, Any]:
    """Validate a raw dictionary payload and run the single-sample TBScape audit."""
    sample = SampleAuditInput.model_validate(payload)
    return audit_sample_model(
        sample=sample,
        rules=rules,
        lod_overrides=lod_overrides,
        transmission_cluster_tier=transmission_cluster_tier,
    )


def dumps_deterministic(data: dict[str, Any]) -> str:
    """Serialize audit output deterministically with strict RFC-8259 JSON."""
    return json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
