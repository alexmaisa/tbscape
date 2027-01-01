"""Structural and RefSeq-sequence integrity checks for golden fixtures."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
FIXTURES_DIR = REPO_ROOT / "tests" / "fixtures"
RULES_DIR = REPO_ROOT / "rules"

FIXTURE_FILES = (
    "golden_cases_diagnostics.json",
    "golden_cases_epistasis_lof.json",
    "golden_cases_qc_compensatory.json",
)


def _load_all_cases() -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []
    for name in FIXTURE_FILES:
        loaded = json.loads((FIXTURES_DIR / name).read_text(encoding="utf-8"))
        assert isinstance(loaded, list)
        cases.extend(loaded)
    return cases


def test_twenty_unique_golden_cases_cover_mandatory_matrix() -> None:
    cases = _load_all_cases()
    case_ids = [case["case_id"] for case in cases]
    assert len(cases) == 20
    assert len(case_ids) == len(set(case_ids))

    mandatory = {f"GC{idx:02d}" for idx in range(1, 19)}
    assert mandatory.issubset(set(case_ids))
    # Additional invariant coverage (GC19-GC20)
    assert {"GC19", "GC20"}.issubset(set(case_ids))


def test_all_fixture_variants_match_nc000962_3_reference_bases() -> None:
    loci = yaml.safe_load((RULES_DIR / "mtb_loci_h37rv.yaml").read_text(encoding="utf-8"))["loci"]
    seqs = json.loads((RULES_DIR / "mtb_loci_seqs.json").read_text(encoding="utf-8"))

    for case in _load_all_cases():
        for variant in case["input"]["variants"]:
            gene = variant["gene"]
            assert gene in loci, f"{case['case_id']}: unknown gene {gene}"
            assert variant["chrom"] == "NC_000962.3"
            assert variant["locus_tag"] == loci[gene]["locus_tag"]

            rec = seqs[gene]
            pos = int(variant["pos"])
            ref = str(variant["ref"])
            start = int(rec["window_start_1based"])
            offset = pos - start
            assert offset >= 0, f"{case['case_id']}: pos {pos} before window start {start}"
            actual_ref = rec["window_seq_plus"][offset : offset + len(ref)]
            assert actual_ref == ref, (
                f"{case['case_id']} {gene}:{pos} ref mismatch: fixture={ref}, refseq={actual_ref}"
            )


def test_missing_numeric_metadata_uses_none_not_zero() -> None:
    cases_by_id = {case["case_id"]: case for case in _load_all_cases()}
    gc19_variants = cases_by_id["GC19"]["input"]["variants"]
    mmpl5 = next(v for v in gc19_variants if v["gene"] == "mmpL5")
    assert mmpl5["vaf"] is None
    assert mmpl5["dp"] is None
    assert mmpl5["ad_alt"] is None
    assert mmpl5["mean_bq"] is None


def test_fabg1_inha_fixture_uses_distinct_genomic_coordinates() -> None:
    cases_by_id = {case["case_id"]: case for case in _load_all_cases()}
    gc07_variants = cases_by_id["GC07"]["input"]["variants"]
    assert len(gc07_variants) == 2
    positions = {v["pos"] for v in gc07_variants}
    assert len(positions) == 2
    assert positions == {1_673_425, 1_674_048}


def test_fixture_json_keys_are_sorted_deterministically() -> None:
    for name in FIXTURE_FILES:
        path = FIXTURES_DIR / name
        raw = path.read_text(encoding="utf-8")
        data = json.loads(raw)
        normalized = json.dumps(data, indent=2, sort_keys=True) + "\n"
        assert raw == normalized, f"{name} is not deterministically sorted"
