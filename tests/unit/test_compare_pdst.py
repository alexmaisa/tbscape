"""Unit tests for pDST and MTBGT comparison utilities."""

from __future__ import annotations

import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts"


def _load(name: str, filename: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, SCRIPTS_DIR / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_compare_pdst_metrics_and_qc_exclusion() -> None:
    pdst = _load("compare_pdst", "compare_pdst.py")
    tb_rows = [
        {
            "accession_id": "S1",
            "qc_pass_flag": "1",
            "drug_rifampicin": "RESISTANT",
            "bdq_epistasis_status": "RESISTANT",
        },
        {
            "accession_id": "S2",
            "qc_pass_flag": "1",
            "drug_rifampicin": "SUSCEPTIBLE",
            "bdq_epistasis_status": "EPISTATICALLY_SUSCEPTIBLE",
        },
        {
            "accession_id": "S3_FAIL",
            "qc_pass_flag": "0",
            "drug_rifampicin": "RESISTANT",
            "bdq_epistasis_status": "NO_RV0678_RESISTANCE",
        },
    ]
    truth_rows = [
        {"accession_id": "S1", "rifampicin": "R", "bedaquiline": "R"},
        {"accession_id": "S2", "rifampicin": "S", "bedaquiline": "S"},
        {"accession_id": "S3_FAIL", "rifampicin": "S", "bedaquiline": "S"},
    ]
    report = pdst.evaluate_pdst(tb_rows, truth_rows, drugs=["rifampicin", "bedaquiline"])
    assert report["n_shared"] == 3
    for drug in ("rifampicin", "bedaquiline"):
        metrics = report["per_drug"][drug]["metrics"]
        assert metrics["n_compared"] == 2
        assert metrics["sensitivity"] == 1.0
        assert metrics["specificity"] == 1.0
        assert metrics["ppv"] == 1.0
        assert metrics["npv"] == 1.0
        assert metrics["cohens_kappa"] == 1.0
        for ci_key, val_key in (
            ("sensitivity_ci95", "sensitivity"),
            ("specificity_ci95", "specificity"),
        ):
            lo, hi = metrics[ci_key]
            assert 0.0 <= lo <= metrics[val_key] <= hi <= 1.0


def test_compare_pdst_audit_dict_low_depth_and_ambiguous_epistasis() -> None:
    pdst = _load("compare_pdst", "compare_pdst.py")
    drugs = [
        "rifampicin",
        "isoniazid",
        "fluoroquinolones",
        "bedaquiline",
        "clofazimine",
        "ethionamide",
    ]
    audits = [
        {
            "sample_id": "A1",
            "metadata": {"accession_id": "ERR1"},
            "qc_status": "PASS",
            "qc_pass_flag": 1,
            "bdq_epistasis_status": "RESISTANT",
            "drug_calls": {
                "rifampicin": "RESISTANT",
                "isoniazid": "RESISTANT",
                "fluoroquinolones": "RESISTANT_INTERIM",
                "bedaquiline": "RESISTANT",
                "clofazimine": "RESISTANT",
                "ethionamide": "RESISTANT_INTERIM",
            },
        },
        {
            "sample_id": "A2",
            "metadata": {"accession_id": "ERR2"},
            "qc_status": "LOW_DEPTH_CAUTION",
            "qc_pass_flag": 0,
            "bdq_epistasis_status": "EPISTATICALLY_SUSCEPTIBLE",
            "drug_calls": {
                "bedaquiline": "EPISTATICALLY_SUSCEPTIBLE",
                "clofazimine": "EPISTATICALLY_SUSCEPTIBLE",
            },
        },
        {
            "sample_id": "A3",
            "metadata": {"accession_id": "ERR3"},
            "qc_status": "PASS",
            "qc_pass_flag": 1,
            "bdq_epistasis_status": "EPISTASIS_AMBIGUOUS_HETEROGENEOUS",
            "drug_calls": {
                "bedaquiline": "EPISTASIS_AMBIGUOUS_HETEROGENEOUS",
                "clofazimine": "EPISTASIS_AMBIGUOUS_HETEROGENEOUS",
            },
        },
        {
            "sample_id": "A4",
            "metadata": {"accession_id": "ERR4"},
            "qc_status": "FAIL_QC",
            "qc_pass_flag": 0,
            "bdq_epistasis_status": "NO_RV0678_RESISTANCE",
            "drug_calls": {"rifampicin": "RESISTANT"},
        },
    ]
    eval_rows = [pdst.audit_dict_to_eval_row(a, drugs) for a in audits]
    truth_rows = [
        {
            "accession_id": "ERR1",
            "rif": "R",
            "inh": "R",
            "fq": "R",
            "bdq": "R",
            "cfz": "R",
            "eto": "R",
        },
        {
            "accession_id": "ERR2",
            "rif": "S",
            "inh": "S",
            "fq": "S",
            "bdq": "S",
            "cfz": "S",
            "eto": "S",
        },
        {
            "accession_id": "ERR3",
            "rif": "S",
            "inh": "S",
            "fq": "S",
            "bdq": "R",
            "cfz": "S",
            "eto": "S",
        },
        {
            "accession_id": "ERR4",
            "rif": "S",
            "inh": "S",
            "fq": "S",
            "bdq": "S",
            "cfz": "S",
            "eto": "S",
        },
    ]
    report = pdst.evaluate_pdst(eval_rows, truth_rows, drugs=drugs)
    assert report["n_shared"] == 4
    # LOW_DEPTH_CAUTION (ERR2) is retained, FAIL_QC (ERR4) is excluded -> n=3 for RIF/INH/FQ/ETH.
    for drug in ("rifampicin", "isoniazid", "fluoroquinolones", "ethionamide"):
        d_res = report["per_drug"][drug]
        assert d_res["metrics"]["n_compared"] == 3
        assert d_res["metrics"]["sensitivity"] == 1.0
        assert d_res["metrics"]["specificity"] == 1.0
        assert d_res["n_ambiguous_excluded"] == 0
    # Ambiguous epistasis (ERR3) excluded from binary BDQ/CFZ metrics, never coerced to 0 or 1.
    for drug in ("bedaquiline", "clofazimine"):
        d_res = report["per_drug"][drug]
        assert d_res["n_ambiguous_excluded"] == 1
        assert d_res["ambiguous_excluded"] == ["ERR3"]
        assert d_res["metrics"]["n_compared"] == 2
        assert d_res["metrics"]["tp"] == 1
        assert d_res["metrics"]["tn"] == 1
        lo, hi = d_res["metrics"]["sensitivity_ci95"]
        assert 0.0 <= lo <= 1.0 <= hi <= 1.0


def test_compare_pdst_cli_json_and_input_dir(tmp_path: Path) -> None:
    json_dir = tmp_path / "audits"
    json_dir.mkdir()
    (json_dir / "S1.json").write_text(
        json.dumps(
            {
                "sample_id": "S1",
                "metadata": {"accession_id": "S1"},
                "qc_status": "PASS",
                "qc_pass_flag": 1,
                "bdq_epistasis_status": "RESISTANT",
                "drug_calls": {"rifampicin": "RESISTANT", "bedaquiline": "RESISTANT"},
            }
        ),
        encoding="utf-8",
    )
    pdst_csv = tmp_path / "pdst.csv"
    with pdst_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["accession_id", "rif", "bdq"])
        writer.writeheader()
        writer.writerow({"accession_id": "S1", "rif": "R", "bdq": "R"})

    out_json = tmp_path / "out_json.json"
    export_csv = tmp_path / "exported_calls.csv"
    proc = subprocess.run(  # noqa: S603
        [
            sys.executable,
            str(SCRIPTS_DIR / "compare_pdst.py"),
            "--tbscape-json-dir",
            str(json_dir),
            "--pdst-table",
            str(pdst_csv),
            "--drugs",
            "rif,bdq",
            "--export-drug-calls-csv",
            str(export_csv),
            "--output-json",
            str(out_json),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert '"n_shared": 1' in proc.stdout
    assert export_csv.is_file()
    loaded = json.loads(out_json.read_text(encoding="utf-8"))
    assert loaded["per_drug"]["rifampicin"]["metrics"]["tp"] == 1
    assert loaded["per_drug"]["bedaquiline"]["metrics"]["tp"] == 1

    # End-to-end --tbscape-input-dir with native TBScape JSON input format.
    in_dir = tmp_path / "inputs"
    in_dir.mkdir()
    (in_dir / "S1.json").write_text(
        json.dumps(
            {
                "sample_id": "S1",
                "metadata": {"accession_id": "S1"},
                "qc": {"median_depth": 50.0, "breadth_10x_pct": 99.0},
                "variants": [
                    {
                        "chrom": "NC_000962.3",
                        "pos": 761155,
                        "gene": "rpoB",
                        "who_hgvs": "p.Ser450Leu",
                        "who_group": 1,
                        "drugs": ["rifampicin"],
                        "vaf": 0.99,
                        "dp": 50,
                        "ad_alt": 49,
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    out_input = tmp_path / "out_input.json"
    subprocess.run(  # noqa: S603
        [
            sys.executable,
            str(SCRIPTS_DIR / "compare_pdst.py"),
            "--tbscape-input-dir",
            str(in_dir),
            "--format",
            "json",
            "--pdst-table",
            str(pdst_csv),
            "--drugs",
            "rifampicin,bedaquiline",
            "--output-json",
            str(out_input),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    res_in = json.loads(out_input.read_text(encoding="utf-8"))
    assert res_in["per_drug"]["rifampicin"]["metrics"]["tp"] == 1
    assert res_in["per_drug"]["bedaquiline"]["metrics"]["fn"] == 1


def test_compare_mtbgt_parity_and_extra_flags() -> None:
    mtbgt = _load("compare_mtbgt", "compare_mtbgt.py")
    tb_rows = [
        {
            "accession_id": "ERR1",
            "discordance_summary": (
                "xpert_mtb_rif_ultra:rifampicin=ESCAPE_OFF_TARGET_VARIANT;"
                "xpert_mtb_xdr:ethionamide=ESCAPE_OFF_TARGET_VARIANT"
            ),
            "bpalm_xdr_blind_spot_flag": "1",
            "comp_mut_rpoA_rpoC_ahpC": "rpoC:p.Gly594Glu[TIER_1]",
        },
        {
            "accession_id": "ERR2",
            "discordance_summary": "CONCORDANT_ALL",
            "bpalm_xdr_blind_spot_flag": "0",
            "comp_mut_rpoA_rpoC_ahpC": "none",
        },
    ]
    mt_rows = [
        {"sample_id": "ERR1", "xpert_ultra_call": "missed_escape"},
        {"sample_id": "ERR2", "xpert_ultra_call": "detected"},
    ]
    out = mtbgt.compare_with_mtbgt(tb_rows, mt_rows)
    assert out["n_shared"] == 2
    assert out["rpob_ultra_escape_parity_pct"] == 100.0
    assert out["tbscape_additional_findings"] == {
        "bpalm_who_g12_lof_blind_spot": 1,
        "compensatory_t1_t2": 1,
        "xdr_non_rpob_escape": 1,
    }
