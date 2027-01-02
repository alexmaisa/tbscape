"""Regression tests for path validation, NaN/Inf rejection, CSV safety, and bounded I/O."""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
import tempfile
from pathlib import Path
from typing import Any

import pytest
from pydantic import ValidationError
from typer.testing import CliRunner

from tbscape._vcf_metrics import safe_nonneg_float as _safe_float
from tbscape.cli import app
from tbscape.cohort_exporter import export_master_csv, render_master_csv
from tbscape.engine import audit_sample_model, dumps_deterministic
from tbscape.models import SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.mosdepth_loader import (
    attach_mosdepth_to_sample,
    compute_masked_median_depth,
    parse_mosdepth_regions,
    parse_mosdepth_summary,
)
from tbscape.parsers import InputParseError, parse_tbprofiler_json, parse_tbscape_json
from tbscape.rules_loader import load_rules_bundle
from tbscape.security import (
    iter_lines_bounded,
    read_text_bounded,
    safe_child_path,
    sanitize_csv_cell,
    sanitize_filename_stem,
    validate_sample_id,
)
from tbscape.vcf_enricher import find_companion_vcf

runner = CliRunner()
REPO_ROOT = Path(__file__).resolve().parents[2]


def _load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_path_traversal_sample_id_rejected(tmp_path: Path) -> None:
    bad_ids = ("", "../../etc/passwd", "../escape", "a/b", "a\\b", ".hidden", "x\x00y")
    for bad in bad_ids:
        with pytest.raises(ValueError):
            validate_sample_id(bad)

    base = tmp_path / "data"
    base.mkdir()
    outside = tmp_path / "secret.vcf"
    outside.write_text("#CHROM\n", encoding="utf-8")

    assert safe_child_path(base, "../secret.vcf") is None
    assert find_companion_vcf("../secret", base) is None
    assert find_companion_vcf("../../etc/passwd", base) is None

    bad_tbp = tmp_path / "tbp_traversal.json"
    bad_tbp.write_text(json.dumps({"id": "../../secret", "qc": {}}), encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_tbprofiler_json(bad_tbp)

    bad_native = tmp_path / "native_traversal.json"
    bad_native.write_text(json.dumps({"sample_id": "../secret", "qc": {}}), encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_tbscape_json(bad_native)

    sample = SampleAuditInput(sample_id="../secret")
    with pytest.raises(InputParseError):
        attach_mosdepth_to_sample(sample, base)


def test_non_finite_floats_rejected_and_strict_json(tmp_path: Path) -> None:
    with pytest.raises(ValidationError):
        SampleQCInput(median_depth=float("inf"))
    with pytest.raises(ValidationError):
        SampleQCInput(median_depth=float("nan"))

    assert _safe_float("NaN") is None
    assert _safe_float("Infinity") is None
    assert _safe_float("12.5") == 12.5

    bad_sum = tmp_path / "nan.tabular"
    bad_sum.write_text(
        "chrom\tlength\tbases\tmean\tmin\tmax\nChromosome\t100\t100\tNaN\t0\t0\n",
        encoding="utf-8",
    )
    with pytest.raises(InputParseError):
        parse_mosdepth_summary(bad_sum)

    bad_reg = tmp_path / "inf.bed"
    bad_reg.write_text("Chromosome\t0\t100\tkatG|Rv1908c\tInfinity\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_mosdepth_regions(bad_reg, genome_median_depth=50.0)

    bad_pb = tmp_path / "inf.per-base.bed"
    bad_pb.write_text("Chromosome\t0\t10\tinf\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        compute_masked_median_depth(bad_pb, [])

    with pytest.raises(ValueError):
        dumps_deterministic({"bad": float("nan")})

    bad_json = tmp_path / "nan_input.json"
    bad_json.write_text('{"id": "S1", "qc": {"genome_median_depth": NaN}}', encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_tbprofiler_json(bad_json)


def test_csv_formula_injection_neutralized(tmp_path: Path) -> None:
    assert sanitize_csv_cell("=CMD|' /C calc'!A0") == "'=CMD|' /C calc'!A0"
    assert sanitize_csv_cell("+1+1") == "'+1+1"
    assert sanitize_csv_cell("@SUM(A1)") == "'@SUM(A1)"
    assert sanitize_csv_cell("-cmd") == "'-cmd"
    assert sanitize_csv_cell("-5") == "-5"
    assert sanitize_csv_cell("0.95") == "0.95"
    assert sanitize_csv_cell("c.-15C>T") == "c.-15C>T"
    assert sanitize_csv_cell("") == ""

    rules = load_rules_bundle()
    sample = SampleAuditInput(
        sample_id="FORMULA1",
        qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0),
        metadata=SampleMetadata(
            accession_id="=SUM(1,2)",
            province_city="+1+1",
            lineage="@evil",
        ),
    )
    audit = audit_sample_model(sample, rules=rules)
    rendered = render_master_csv([audit], rules=rules)
    assert "'=SUM(1,2)" in rendered
    assert "'+1+1" in rendered
    assert "'@evil" in rendered

    out_csv = tmp_path / "master.csv"
    export_master_csv([audit], out_csv, rules=rules)
    assert out_csv.read_text(encoding="utf-8") == rendered

    pdst = _load_module("compare_pdst_sec", REPO_ROOT / "scripts" / "compare_pdst.py")
    pdst_csv = tmp_path / "pdst_eval.csv"
    pdst._export_eval_rows_csv(
        [
            {
                "accession_id": "=1+1",
                "qc_status": "PASS",
                "qc_pass_flag": "1",
                "bdq_epistasis_status": "NO_RV0678_RESISTANCE",
                "drug_rifampicin": "SUSCEPTIBLE",
            }
        ],
        ["rifampicin"],
        pdst_csv,
    )
    assert "'=1+1" in pdst_csv.read_text(encoding="utf-8")


def test_bounded_readers_and_corrupt_gzip_exit_code_4(tmp_path: Path) -> None:
    big = tmp_path / "big.txt"
    big.write_text("a" * 64, encoding="utf-8")
    with pytest.raises(ValueError):
        read_text_bounded(big, max_bytes=16)

    gz_path = tmp_path / "sample.per-base.bed.gz"
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write("NC_000962.3\t0\t10\t50\n" * 10)
    with pytest.raises(ValueError):
        list(iter_lines_bounded(gz_path, max_bytes=32))

    bad_gz = tmp_path / "corrupt.per-base.bed.gz"
    bad_gz.write_bytes(b"not a valid gzip stream")
    with pytest.raises(ValueError):
        list(iter_lines_bounded(bad_gz, max_bytes=1024))

    # CLI exit code 4 on corrupt companion VCF(.gz) in batch mode
    in_dir = tmp_path / "in"
    in_dir.mkdir()
    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    (in_dir / "S1.json").write_text(
        json.dumps(
            {
                "sample_id": "S1",
                "qc": {"median_depth": 50.0, "breadth_10x_pct": 99.0},
                "variants": [],
            }
        ),
        encoding="utf-8",
    )
    (vcf_dir / "S1.vcf.gz").write_bytes(b"corrupt")
    res = runner.invoke(
        app,
        [
            "batch",
            "--input-dir",
            str(in_dir),
            "--output-csv",
            str(tmp_path / "out.csv"),
            "--vcf-dir",
            str(vcf_dir),
        ],
    )
    assert res.exit_code == 4


def test_streamlit_upload_limits_and_path_scrubbing() -> None:
    assert sanitize_filename_stem("../../weird name!.json") == "weird_name"

    pytest.importorskip("streamlit")
    st_app = _load_module("streamlit_app_sec", REPO_ROOT / "app" / "streamlit_app.py")
    assert st_app._safe_suffix("sample.json") == ".json"
    assert st_app._safe_suffix("sample.exe") == ".tmp"

    with pytest.raises(InputParseError, match="maximum allowed size"):
        st_app._parse_uploaded("big.json", b"x" * (st_app.MAX_UPLOAD_BYTES + 1), "json")

    with pytest.raises(InputParseError) as exc_info:
        st_app._parse_uploaded("broken.json", b"{not-json", "json")
    assert tempfile.gettempdir() not in str(exc_info.value)
    assert "broken.json" in str(exc_info.value)


def test_build_rules_downloader_rejects_non_https_and_bad_sha256(tmp_path: Path) -> None:
    br = _load_module("build_rules_sec", REPO_ROOT / "scripts" / "build_rules.py")
    with pytest.raises(ValueError, match="non-HTTPS"):
        br.download_if_missing("http://example.com/file.gz", tmp_path / "file.gz")
    with pytest.raises(ValueError, match="non-HTTPS"):
        br.download_if_missing("file:///etc/passwd", tmp_path / "passwd")

    cached = tmp_path / "cached.gz"
    cached.write_bytes(b"hello")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        br.download_if_missing(
            "https://example.com/cached.gz",
            cached,
            expected_sha256="0" * 64,
        )
