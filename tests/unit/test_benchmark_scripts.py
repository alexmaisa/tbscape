"""Unit tests for benchmarking and concordance comparison scripts."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_DIR = REPO_ROOT / "scripts"


def _load_script_module(name: str, filename: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, SCRIPTS_DIR / filename)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_benchmark_tbscape_small_cohort() -> None:
    bench = _load_script_module("benchmark_tbscape", "benchmark_tbscape.py")
    result = bench.run_cohort_benchmark(20)
    assert result["cohort_size"] == 20
    assert result["engine_seconds"] >= 0.0
    assert result["total_seconds"] >= result["engine_seconds"]
    assert result["csv_bytes"] > 0
    assert result["json_total_bytes"] > 0
    assert len(result["rules_bundle_sha256"]) == 12


def test_compare_benchmarks_agreement_and_discordance() -> None:
    cmp_mod = _load_script_module("compare_benchmarks", "compare_benchmarks.py")
    empty = cmp_mod.compute_binary_agreement([])
    assert empty["n_compared"] == 0
    assert empty["cohens_kappa"] is None

    tb_rows = [
        {
            "accession_id": "SRR1",
            "xpert_escape_flag": "1",
            "discordance_summary": "xpert_mtb_xdr:isoniazid=ESCAPE_LARGE_DELETION",
        },
        {
            "accession_id": "SRR2",
            "xpert_escape_flag": "0",
            "discordance_summary": "CONCORDANT_ALL",
        },
        {
            "accession_id": "SRR3",
            "xpert_escape_flag": "1",
            "discordance_summary": "xpert_mtb_rif_ultra:rifampicin=ESCAPE_OFF_TARGET_VARIANT",
        },
        {
            "accession_id": "SRR4",
            "xpert_escape_flag": "0",
            "discordance_summary": "CONCORDANT_ALL",
        },
        {
            "accession_id": "SRR_TB_ONLY",
            "xpert_escape_flag": "0",
            "discordance_summary": "CONCORDANT_ALL",
        },
    ]
    comp_rows = [
        {"accession_id": "SRR1", "ref_flag": "1"},
        {"accession_id": "SRR2", "ref_flag": "0"},
        {"accession_id": "SRR3", "ref_flag": "0"},
        {"accession_id": "SRR4", "ref_flag": "NA"},
        {"accession_id": "SRR_COMP_ONLY", "ref_flag": "1"},
    ]
    summary = cmp_mod.compare_tables(
        tbscape_rows=tb_rows,
        comparator_rows=comp_rows,
        id_col_tbscape="accession_id",
        id_col_comp="accession_id",
        flag_col_tbscape="xpert_escape_flag",
        flag_col_comp="ref_flag",
    )
    assert summary["n_shared"] == 4
    assert summary["n_tbscape_only"] == 1
    assert summary["n_comparator_only"] == 1
    ag = summary["agreement"]
    assert ag["n_compared"] == 3
    assert ag["tp"] == 1
    assert ag["tn"] == 1
    assert ag["fp"] == 1
    assert ag["fn"] == 0
    assert ag["percent_agreement"] == 66.67
    assert ag["sensitivity"] == 1.0
    assert ag["specificity"] == 0.5
    assert summary["discordance_category_counts"] == {
        "ESCAPE_LARGE_DELETION": 1,
        "ESCAPE_OFF_TARGET_VARIANT": 1,
    }
    assert len(summary["discordant_samples"]) == 1
    assert summary["discordant_samples"][0]["accession_id"] == "SRR3"
