"""Golden biological edge-case contract tests for the TBScape engine."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from tbscape import engine

FIXTURES_DIR = Path(__file__).resolve().parents[1] / "fixtures"


def _load_case(case_id: str) -> dict[str, Any]:
    for filename in (
        "golden_cases_diagnostics.json",
        "golden_cases_epistasis_lof.json",
        "golden_cases_qc_compensatory.json",
    ):
        cases = json.loads((FIXTURES_DIR / filename).read_text(encoding="utf-8"))
        for case in cases:
            if case["case_id"] == case_id:
                return dict(case)
    raise KeyError(f"Unknown golden case: {case_id}")


def _audit_case(case: dict[str, Any]) -> dict[str, Any]:
    return engine.audit_sample_dict(case["input"])


def test_gc01_rpob_s450l_concordant_classic_and_ultra() -> None:
    case = _load_case("GC01")
    result = _audit_case(case)
    assert result["primary_call"] == "RESISTANT"
    assert result["heteroresistance_tier"] == "FIXED_VARIANT"
    assert result["xpert_escape_flag"] == 0
    for ev in case["expected"]["diagnostic_evaluations"]:
        assert result["diagnostics"][ev["assay"]][ev["drug"]] == ev["category"]


def test_gc02_rpob_legacy_s531l_normalizes_with_warning() -> None:
    case = _load_case("GC02")
    result = _audit_case(case)
    variant = result["variants"][0]
    assert variant["pos"] == 761155
    assert variant["who_hgvs"] == "p.Ser450Leu"
    assert variant["legacy_alias"] == "S531L"
    assert "INPUT_LEGACY_ECOLI_NUMBERING" in result["warnings"]


def test_gc03_rpob_i491f_off_target_escape_and_borderline() -> None:
    case = _load_case("GC03")
    result = _audit_case(case)
    assert result["borderline_rif_mutation"] is True
    assert result["xpert_escape_flag"] == 1
    assert result["diagnostics"]["xpert_mtb_rif_classic"]["rifampicin"] == (
        "ESCAPE_OFF_TARGET_VARIANT"
    )
    assert result["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == (
        "ESCAPE_OFF_TARGET_VARIANT"
    )


def test_gc04_rpob_v170f_off_target_escape() -> None:
    case = _load_case("GC04")
    result = _audit_case(case)
    assert result["xpert_escape_flag"] == 1
    assert result["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == (
        "ESCAPE_OFF_TARGET_VARIANT"
    )


def test_gc05_rpob_f433f_group5_neutral_probe_shift() -> None:
    case = _load_case("GC05")
    result = _audit_case(case)
    assert result["primary_call"] == "SUSCEPTIBLE_BENIGN"
    assert result["diagnostics"]["xpert_mtb_rif_classic"]["rifampicin"] == (
        "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT"
    )
    assert result["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_SUSCEPTIBLE"
    assert "ULTRA_TM_SILENT_VARIANT_EXCLUDED" in result["warnings"]
    assert result["xpert_escape_flag"] == 0


def test_gc06_rpob_s450l_minor_heteroresistance_lod() -> None:
    case = _load_case("GC06")
    result = _audit_case(case)
    assert result["heteroresistance_tier"] == "MINOR_HETERORESISTANCE_WARNING"
    assert "MINOR_HETERORESISTANCE_WARNING" in result["warnings"]
    assert result["diagnostics"]["xpert_mtb_rif_classic"]["rifampicin"] == (
        "ESCAPE_LOW_VAF_HETERORESISTANCE"
    )
    assert result["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == (
        "ESCAPE_LOW_VAF_HETERORESISTANCE"
    )
    # Sensitivity override: Ultra LoD 0.10 detects VAF 0.12
    override = engine.audit_sample_dict(
        case["input"], lod_overrides={"xpert_mtb_rif_ultra": 0.10}
    )
    assert override["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_DETECTED"


def test_gc07_fabg1_inha_distinct_canonical_mutations() -> None:
    case = _load_case("GC07")
    result = _audit_case(case)
    normalized = {v["pos"]: v for v in result["variants"]}
    assert set(normalized) == {1_673_425, 1_674_048}
    assert normalized[1_673_425]["gene"] == "inhA"
    assert normalized[1_673_425]["who_hgvs"] == "c.-777C>T"
    assert normalized[1_673_425]["xpert_xdr_target"] == "inhA_promoter"
    assert normalized[1_674_048]["gene"] == "inhA"
    assert normalized[1_674_048]["who_hgvs"] == "c.-154G>A"
    assert normalized[1_674_048]["xpert_xdr_target"] == "fabG1_cds"


def test_gc08_gyrb_legacy_and_camus_resolve_identically() -> None:
    case = _load_case("GC08")
    result = _audit_case(case)
    positions = {v["pos"] for v in result["variants"]}
    assert positions == {6734}
    assert all(v["who_hgvs"] == "p.Asn499Asp" for v in result["variants"])
    assert result["diagnostics"]["xpert_mtb_xdr"]["fluoroquinolones"] == "CONCORDANT_DETECTED"


def test_gc09_katg_complete_deletion_triggers_lof_and_escape() -> None:
    case = _load_case("GC09")
    result = _audit_case(case)
    assert result["deletions"]["katG"]["classification"] == "COMPLETE_GENE_DELETION"
    assert result["deletions"]["katG"]["confidence"] == "HIGH_CONFIDENCE"
    assert result["primary_call"] == "RESISTANT_INTERIM"
    assert result["diagnostics"]["xpert_mtb_xdr"]["isoniazid"] == (
        "PROBE_DROPOUT_INDETERMINATE_DELETION"
    )
    assert result["xpert_probe_dropout_flag"] == 1
    assert result["xpert_escape_flag"] == 0


def test_gc10_katg_partial_deletion_sparing_s315_escapes_xdr() -> None:
    case = _load_case("GC10")
    result = _audit_case(case)
    assert result["deletions"]["katG"]["classification"] == "PARTIAL_LARGE_DELETION"
    assert result["diagnostics"]["xpert_mtb_xdr"]["isoniazid"] == (
        "ESCAPE_LARGE_DELETION_WILDTYPE_FN"
    )
    assert result["xpert_escape_flag"] == 1


def test_gc11_etha_frameshift_tier1_lof_and_xdr_escape() -> None:
    case = _load_case("GC11")
    result = _audit_case(case)
    assert result["primary_call"] == "RESISTANT_INTERIM"
    assert result["diagnostics"]["xpert_mtb_xdr"]["ethionamide"] == "ESCAPE_OFF_TARGET_VARIANT"
    assert result["xpert_escape_flag"] == 1


def test_gc12_rv0678_alone_flags_bpalm_blind_spot() -> None:
    case = _load_case("GC12")
    result = _audit_case(case)
    assert result["bdq_epistasis_status"] == "RESISTANT_INTERIM"
    assert result["bpalm_xdr_blind_spot_flag"] == 1
    assert result["xpert_escape_flag"] == 0
    assert result["diagnostics"]["xpert_mtb_xdr"]["bedaquiline"] == "ASSAY_BLIND_SPOT_BPALM"


def test_gc13_rv0678_with_fixed_mmpl5_lof_epistatically_susceptible() -> None:
    case = _load_case("GC13")
    result = _audit_case(case)
    assert result["bdq_epistasis_status"] == "EPISTATICALLY_SUSCEPTIBLE"
    assert result["bpalm_xdr_blind_spot_flag"] == 0
    assert "bedaquiline" not in result["diagnostics"]["xpert_mtb_xdr"]
    assert any(v["gene"] == "Rv0678" for v in result["raw_variants"])
    assert len(result["raw_variants"]) == 2


def test_gc14_rv0678_with_subclonal_mmpl5_lof_is_ambiguous() -> None:
    case = _load_case("GC14")
    result = _audit_case(case)
    assert result["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert any(v["gene"] == "Rv0678" for v in result["raw_variants"])


def test_gc15_atpe_resistance_not_overridden_by_mmpl5_lof() -> None:
    case = _load_case("GC15")
    result = _audit_case(case)
    assert result["bdq_epistasis_status"] == "RESISTANT"
    assert result["drug_calls"]["bedaquiline"] == "RESISTANT"


def test_gc16_rpoc_confirmed_compensatory_separate_from_rif() -> None:
    case = _load_case("GC16")
    result = _audit_case(case)
    assert result["drug_calls"]["rifampicin_variants"] == ["p.Ser450Leu"]
    assert result["compensatory"]["rpoC"][0]["tier"] == "TIER_1_CONFIRMED_COMPENSATORY"


def test_gc17_rpoc_neutral_lineage_marker_excluded() -> None:
    case = _load_case("GC17")
    result = _audit_case(case)
    assert result["compensatory"]["rpoC"][0]["tier"] == "EXCLUDED_NEUTRAL_LINEAGE_MARKER"
    assert result["comp_mut_rpoA_rpoC_ahpC"] == "none"


def test_gc18_fail_qc_low_depth_disables_katg_deletion() -> None:
    case = _load_case("GC18")
    result = _audit_case(case)
    assert result["qc_status"] == "FAIL_QC"
    assert result["qc_pass_flag"] == 0
    assert result["deletion_calling_disabled"] is True
    assert result["deletions"]["katG"]["classification"] == "NONE"


def test_gc19_mmpl5_missing_vaf_emits_ambiguous_and_preserves_null() -> None:
    case = _load_case("GC19")
    result = _audit_case(case)
    assert result["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    mmpl5 = next(v for v in result["raw_variants"] if v["gene"] == "mmpL5")
    assert mmpl5["vaf"] is None
    assert mmpl5["dp"] is None
    assert mmpl5["ad_alt"] is None


def test_gc20_unpaired_rpoc_not_labeled_compensatory_or_rif_r() -> None:
    case = _load_case("GC20")
    result = _audit_case(case)
    assert result["compensatory"]["rpoC"][0]["tier"] == "UNPAIRED_NON_RESISTANT_CONTEXT"
    assert result["comp_mut_rpoA_rpoC_ahpC"] == "none"
    assert result["drug_calls"]["rifampicin_variants"] == []
