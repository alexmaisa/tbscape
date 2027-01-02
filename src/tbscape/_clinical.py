"""Clinical DR-profile, stratification, and NPV caveat helpers for TBScape."""

from __future__ import annotations

from typing import Any

from tbscape.epistasis_engine import (
    EPISTASIS_AMBIGUOUS_STATUSES,
    MINOR_RESISTANCE_CALLS,
    NON_CALLABLE_TIERS,
    RESISTANCE_CALLS,
)
from tbscape.models import DeletionCall, EpistasisOutcome, NormalizedVariant
from tbscape.rules_loader import RulesBundle

_DRUG_ORDER = (
    "rifampicin",
    "isoniazid",
    "ethambutol",
    "pyrazinamide",
    "ethionamide",
    "streptomycin",
    "fluoroquinolones",
    "levofloxacin",
    "moxifloxacin",
    "ofloxacin",
    "ciprofloxacin",
    "amikacin",
    "kanamycin",
    "capreomycin",
    "bedaquiline",
    "clofazimine",
    "linezolid",
    "delamanid",
    "pretomanid",
    "cycloserine",
    "para-aminosalicylic_acid",
)
_FQ_WHO_DRUGS = {"fluoroquinolones", "levofloxacin", "moxifloxacin"}
_FQ_ALL_DRUGS = _FQ_WHO_DRUGS | {"ofloxacin", "ciprofloxacin"}


def is_active_deletion(del_call: DeletionCall) -> bool:
    """Return True for high/moderate-confidence deletions excluding low-mappability partial."""
    if del_call.classification == "COMPLETE_GENE_DELETION":
        return True
    return (
        del_call.classification == "PARTIAL_LARGE_DELETION"
        and del_call.confidence != "CHECK_LOW_MAPPABILITY"
    )


def derive_dr_profile(drug_calls: dict[str, Any]) -> str:
    """Derive WHO 2021-2025 clinical drug-resistance profile."""
    resistant_drugs = {drug for drug in _DRUG_ORDER if drug_calls.get(drug) in RESISTANCE_CALLS}
    if not resistant_drugs:
        return "Sensitive"
    has_rif = "rifampicin" in resistant_drugs
    has_inh = "isoniazid" in resistant_drugs
    has_fq = bool(resistant_drugs & _FQ_WHO_DRUGS)
    has_group_a = bool(resistant_drugs & {"bedaquiline", "linezolid"})
    if has_rif and has_fq and has_group_a:
        return "XDR"
    if has_rif and has_fq:
        return "Pre-XDR"
    if has_rif and has_inh:
        return "MDR"
    if has_rif:
        return "RR-TB"
    if has_inh:
        return "Hr-TB"
    # Collapse FQ drug aliases into one class when distinguishing Mono-R vs Poly-R.
    collapsed_classes = {"fq_class" if d in _FQ_ALL_DRUGS else d for d in resistant_drugs}
    if len(collapsed_classes) == 1:
        return "Mono-R"
    return "Poly-R"


def derive_dr_profile_ambiguity_flags(
    dr_profile: str,
    drug_calls: dict[str, Any],
    epistasis: EpistasisOutcome,
    independent_bdq_cfz_r: set[str],
) -> list[str]:
    """Emit additive ambiguity flags explaining clinically fragile DR profiles."""
    flags: list[str] = []
    if (
        epistasis.status in EPISTASIS_AMBIGUOUS_STATUSES
        and "bedaquiline" not in independent_bdq_cfz_r
    ):
        flags.append("BDQ_EPISTASIS_AMBIGUOUS")
    if dr_profile == "Hr-TB" and any(drug_calls.get(d) in RESISTANCE_CALLS for d in _FQ_WHO_DRUGS):
        flags.append("HR_TB_FQ_RESISTANT")
    if any(
        isinstance(val, str) and val in MINOR_RESISTANCE_CALLS
        for key, val in drug_calls.items()
        if key != "rifampicin_variants"
    ):
        flags.append("MINOR_HETERORESISTANCE_DRIVEN")
    return sorted(flags)


def build_clinical_stratification(
    graded: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    borderline_rif: bool,
    rules: RulesBundle,
) -> dict[str, Any]:
    """Build additive INH/MFX resistance-level stratification and borderline RIF caveat."""
    expert = rules.who_expert_rules
    inh_high_genes = set(expert.get("inh_high_level_genes", ()))
    inh_low_genes = set(expert.get("inh_low_level_genes", ()))
    mfx_cfg = expert.get("moxifloxacin_mic_stratification", {})
    mfx_high: dict[str, list[str]] = mfx_cfg.get("high_level_mfx_mutations", {})
    mfx_low: dict[str, list[str]] = mfx_cfg.get("low_level_mfx_mutations", {})

    has_inh_high = any(
        gene in inh_high_genes and is_active_deletion(del_call)
        for gene, del_call in deletions.items()
    )
    has_inh_low = False
    has_mfx_high = False
    has_mfx_low = False

    for var in graded:
        if var.heteroresistance_tier in NON_CALLABLE_TIERS:
            continue
        if var.call_for_drug("isoniazid") in RESISTANCE_CALLS:
            if var.gene in inh_high_genes:
                has_inh_high = True
            elif var.gene in inh_low_genes:
                has_inh_low = True
        if var.who_hgvs:
            if var.who_hgvs in set(mfx_high.get(var.gene, ())) and any(
                var.call_for_drug(d) in RESISTANCE_CALLS for d in _FQ_WHO_DRUGS
            ):
                has_mfx_high = True
            if var.who_hgvs in set(mfx_low.get(var.gene, ())) and any(
                var.call_for_drug(d) in RESISTANCE_CALLS for d in _FQ_WHO_DRUGS
            ):
                has_mfx_low = True

    if has_inh_high and has_inh_low:
        inh_level: str | None = "BOTH_HIGH_AND_LOW"
    elif has_inh_high:
        inh_level = "HIGH_LEVEL_KATG"
    elif has_inh_low:
        inh_level = "LOW_LEVEL_INHA_FABG1"
    else:
        inh_level = None

    if has_mfx_high:
        mfx_level: str | None = "HIGH_LEVEL_MFX"
    elif has_mfx_low:
        mfx_level = "LOW_LEVEL_MFX_CONSIDER_HIGH_DOSE"
    else:
        mfx_level = None

    return {
        "borderline_rif_pdst_caveat": borderline_rif,
        "inh_resistance_level": inh_level,
        "mfx_resistance_level": mfx_level,
    }


def build_drug_npv_caveats(drug_calls: dict[str, Any], rules: RulesBundle) -> dict[str, str]:
    """Attach NPV caveats for low-genotypic-sensitivity drugs without a resistance call."""
    npv_map: dict[str, str] = rules.who_expert_rules.get("low_genotypic_sensitivity_drugs", {})
    return {
        drug: str(code)
        for drug, code in sorted(npv_map.items())
        if drug_calls.get(drug) not in RESISTANCE_CALLS
    }


def has_asymmetric_nitroimidazole_lof(
    graded: list[NormalizedVariant],
    deletions: dict[str, DeletionCall],
    rules: RulesBundle,
) -> bool:
    """Detect active LoF/deletion in nitroimidazole genes with asymmetric DLM/PTM risk."""
    genes = set(rules.who_expert_rules.get("nitroimidazole_asymmetric_caveat_genes", ()))
    if not genes:
        return False
    if any(g in genes and is_active_deletion(d) for g, d in deletions.items()):
        return True
    return any(
        var.gene in genes
        and var.heteroresistance_tier not in NON_CALLABLE_TIERS
        and any(var.call_for_drug(d) in RESISTANCE_CALLS for d in ("delamanid", "pretomanid"))
        for var in graded
    )
