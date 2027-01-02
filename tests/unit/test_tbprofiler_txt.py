"""Unit tests for the TB-Profiler v6.x TXT report parser."""

from __future__ import annotations

from pathlib import Path

import pytest
from typer.testing import CliRunner

from tbscape.cli import app
from tbscape.engine import audit_sample_model
from tbscape.parsers import InputParseError
from tbscape.tbprofiler_txt import parse_tbprofiler_txt

runner = CliRunner()

SAMPLE_TXT = "\n".join(
    [
        "TBProfiler report",
        "=================",
        "",
        "Summary",
        "-------",
        "ID: tbprofiler",
        "Date: 2026-12-31 09:28:29.000000",
        "Strain: lineage2.2.1",
        "Drug-resistance: Pre-XDR-TB",
        "Median Depth: 226.0",
        "",
        "Lineage report",
        "--------------",
        "Lineage\tFraction\tFamily\tRd",
        "lineage2\t100.000\tEast-Asian\tRD105",
        "lineage2.2.1\t100.000\tEast-Asian (Beijing)\tRD105;RD207;RD181",
        "",
        "Resistance report",
        "-----------------",
        "Drug\tGenotypic Resistance\tMechanisms",
        "Rifampicin\tR\trpoB p.Ser450Leu (1.00)",
        "",
        "Resistance variants report",
        "-----------------",
        (
            "Genome Position\tLocus Tag\tGene Name\tVariant Type\tChange\tDepth\t"
            "Estimated Fraction\tDrug\tConfidence\tComment"
        ),
        (
            "7581\tRv0006\tgyrA\tmissense_variant\tp.Asp94Gly\t253\t0.194\t"
            "moxifloxacin,levofloxacin\tAssoc w R\t"
        ),
        "761155\tRv0667\trpoB\tmissense_variant\tp.Ser450Leu\t230\t1.000\trifampicin\tAssoc w R\t",
        (
            "764841\tRv0668\trpoC\tmissense_variant\tp.Ile491Thr\t310\t0.987\t"
            "rifampicin\tUncertain significance\tCompensatory"
        ),
        (
            "2155985\tRv1908c\tkatG\tframeshift_variant\tc.126delG\t148\t0.926\t"
            "isoniazid\tAssoc w R\t"
        ),
        "",
        "Other variants report",
        "---------------------",
        (
            "Genome Position\tLocus Tag\tGene Name\tVariant Type\tChange\tDepth\t"
            "Estimated Fraction\tGene Associated Drug\tConfidence\tComment"
        ),
        (
            "779942\tRv0678\tmmpR5\tupstream_gene_variant\tc.-953G>A\t243\t0.967\t"
            "clofazimine,bedaquiline\tNot assoc w R - Interim,Not assoc w R\t"
        ),
        (
            "3878600\tRv3457c\trpoA\tupstream_gene_variant\tc.-113_-74del\t85\t1.000\t"
            "rifampicin\tUncertain significance\t"
        ),
        "",
        "QC failed variants report",
        "-------------------------",
        "",
        "Coverage report",
        "---------------------",
        "Target\tPercent_Depth_Pass\tMedian_Depth",
        "rpoB\t100.000\t230.000",
        "katG\t99.800\t200.000",
        "",
    ]
)


def test_parse_tbprofiler_txt_and_audit(tmp_path: Path) -> None:
    report_path = tmp_path / "SRR999.txt"
    report_path.write_text(SAMPLE_TXT, encoding="utf-8")

    sample = parse_tbprofiler_txt(report_path)
    assert sample.sample_id == "SRR999"
    assert sample.qc.median_depth == 226.0
    assert sample.qc.breadth_10x_pct == 99.9
    assert sample.metadata.lineage == "lineage2"
    assert sample.metadata.sublineage == "lineage2.2.1"
    assert any(v.gene == "Rv0678" for v in sample.variants)
    assert all(v.ad_alt is None for v in sample.variants)

    result = audit_sample_model(sample)
    assert result["qc_status"] == "PASS"
    assert result["drug_calls"]["rifampicin_variants"] == ["p.Ser450Leu"]
    assert result["compensatory"]["rpoC"][0]["tier"] == "TIER_1_CONFIRMED_COMPENSATORY"
    assert result["compensatory"]["rpoA"][0]["tier"] == "EXCLUDED_NEUTRAL_LINEAGE_MARKER"
    # Minor FQ candidate lacking ad_alt/mean_bq/mean_mq/strand is fail-closed non-callable.
    assert "MINOR_HETERORESISTANCE_NOT_CALLED_MISSING_VCF_METRICS" in result["warnings"]
    assert result["diagnostics"]["xpert_mtb_xdr"]["fluoroquinolones"] == "CONCORDANT_SUSCEPTIBLE"
    assert result["diagnostics"]["xpert_mtb_xdr"]["isoniazid"] == "ESCAPE_OFF_TARGET_VARIANT"
    assert result["xpert_escape_flag"] == 1


def test_parse_tbprofiler_txt_rejects_invalid_and_cli_works(tmp_path: Path) -> None:
    bad = tmp_path / "bad.txt"
    bad.write_text("not a tbprofiler report\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_tbprofiler_txt(bad)

    good = tmp_path / "SRR100.txt"
    good.write_text(SAMPLE_TXT, encoding="utf-8")
    out_csv = tmp_path / "out.csv"
    res = runner.invoke(
        app,
        [
            "batch",
            "--input-dir",
            str(tmp_path),
            "--format",
            "tbprofiler-txt",
            "--output-csv",
            str(out_csv),
        ],
    )
    assert res.exit_code == 4

    good_dir = tmp_path / "good_only"
    good_dir.mkdir()
    (good_dir / "SRR100.txt").write_text(SAMPLE_TXT, encoding="utf-8")
    res_ok = runner.invoke(
        app,
        [
            "batch",
            "--input-dir",
            str(good_dir),
            "--format",
            "tbprofiler-txt",
            "--output-csv",
            str(out_csv),
        ],
    )
    assert res_ok.exit_code == 0
    assert out_csv.is_file()


def test_group3_bpalm_and_gyra_s95t_lineage_marker_separation(tmp_path: Path) -> None:
    report_path = tmp_path / "SRR_SEP.txt"
    report_path.write_text(
        "\n".join(
            [
                "TBProfiler report",
                "Summary",
                "Strain: lineage2.2.1",
                "Median Depth: 120.0",
                "Other variants report",
                (
                    "Genome Position\tLocus Tag\tGene Name\tVariant Type\tChange\tDepth\t"
                    "Estimated Fraction\tGene Associated Drug\tConfidence\tComment"
                ),
                (
                    "7585\tRv0006\tgyrA\tmissense_variant\tp.Ser95Thr\t120\t1.000\t"
                    "levofloxacin,moxifloxacin\tNot assoc w R\t"
                ),
                (
                    "2223293\tRv1979c\tRv1979c\tupstream_gene_variant\tc.-129A>G\t120\t"
                    "1.000\tclofazimine,bedaquiline\tUncertain significance\t"
                ),
                "Coverage report",
                "Target\tPercent_Depth_Pass\tMedian_Depth",
                "gyrA\t100.000\t120.000",
            ]
        ),
        encoding="utf-8",
    )
    sample_audit = audit_sample_model(parse_tbprofiler_txt(report_path))
    assert sample_audit["bpalm_xdr_blind_spot_flag"] == 0
    assert sample_audit["bpalm_group3_monitored_flag"] == 1
    assert "bedaquiline" not in sample_audit["diagnostics"]["xpert_mtb_xdr"]
    assert sample_audit["diagnostics"]["xpert_mtb_xdr"]["fluoroquinolones"] == (
        "CONCORDANT_SUSCEPTIBLE"
    )
    assert "NEUTRAL_LINEAGE_POLYMORPHISM_IN_PROBE" in sample_audit["warnings"]
