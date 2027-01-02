"""Unit tests for CLI exit codes, parsers, exporter, QC edges, and sliding-window depth."""

from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

from typer.testing import CliRunner

from tbscape import OUTPUT_SCHEMA_VERSION, __version__
from tbscape.cli import app
from tbscape.cohort_exporter import MASTER_CSV_COLUMNS
from tbscape.compensatory_scorer import classify_transmission_cluster
from tbscape.coverage_auditor import (
    audit_deletion_profile,
    evaluate_sample_qc,
    summarize_per_base_depths,
)
from tbscape.engine import audit_sample_dict, dumps_deterministic
from tbscape.epistasis_engine import grade_variant, resolve_bdq_cfz_epistasis
from tbscape.models import CoverageProfileInput, RawVariantInput, SampleQCInput
from tbscape.normalizer import normalize_variant
from tbscape.rules_loader import DEFAULT_RULES_DIR, load_rules_bundle

runner = CliRunner()


def test_cli_version_flag() -> None:
    expected = f"tbscape {__version__} (schema {OUTPUT_SCHEMA_VERSION})"
    for flag in ("--version", "-V"):
        res = runner.invoke(app, [flag])
        assert res.exit_code == 0
        assert res.stdout.strip() == expected


def test_cli_validate_rules_ok_and_tampered(tmp_path: Path) -> None:
    ok_res = runner.invoke(app, ["validate-rules"])
    assert ok_res.exit_code == 0
    assert "OK: verified 11 rule files" in ok_res.stdout

    bad_rules = tmp_path / "rules"
    shutil.copytree(DEFAULT_RULES_DIR, bad_rules)
    (bad_rules / "thresholds.yaml").write_text("tampered: true\n", encoding="utf-8")

    bad_res = runner.invoke(app, ["validate-rules", "--rules-dir", str(bad_rules)])
    assert bad_res.exit_code == 3


def test_cli_audit_exit_codes_and_determinism(tmp_path: Path) -> None:
    missing = runner.invoke(app, ["audit", "--input", str(tmp_path / "nope.json")])
    assert missing.exit_code == 2

    corrupt = tmp_path / "bad.json"
    corrupt.write_text("{not-json", encoding="utf-8")
    bad_parse = runner.invoke(app, ["audit", "--input", str(corrupt)])
    assert bad_parse.exit_code == 4

    sample_path = tmp_path / "gc01.json"
    cases = json.loads(
        (
            Path(__file__).resolve().parents[1] / "fixtures" / "golden_cases_diagnostics.json"
        ).read_text(encoding="utf-8")
    )
    sample_path.write_text(json.dumps(cases[0]["input"]), encoding="utf-8")

    out1 = tmp_path / "out1.json"
    out2 = tmp_path / "out2.json"
    r1 = runner.invoke(app, ["audit", "-i", str(sample_path), "-o", str(out1)])
    r2 = runner.invoke(app, ["audit", "-i", str(sample_path), "-o", str(out2)])
    assert r1.exit_code == 0
    assert r2.exit_code == 0
    assert out1.read_text(encoding="utf-8") == out2.read_text(encoding="utf-8")

    # FAIL_QC sample still exits 0 by contract
    qc_cases = json.loads(
        (
            Path(__file__).resolve().parents[1] / "fixtures" / "golden_cases_qc_compensatory.json"
        ).read_text(encoding="utf-8")
    )
    fail_qc_case = next(c for c in qc_cases if c["case_id"] == "GC18")
    fail_path = tmp_path / "gc18.json"
    fail_path.write_text(json.dumps(fail_qc_case["input"]), encoding="utf-8")
    fail_res = runner.invoke(app, ["audit", "-i", str(fail_path)])
    assert fail_res.exit_code == 0
    assert '"qc_status": "FAIL_QC"' in fail_res.stdout


def test_cli_audit_tbprofiler_and_vcf_formats(tmp_path: Path) -> None:
    tbp_path = tmp_path / "srr001.json"
    tbp_path.write_text(
        json.dumps(
            {
                "id": "SRR001",
                "main_lin": "lineage2",
                "sublin": "lineage2.2.1",
                "qc": {"target_median_depth": 55.0, "pct_reads_mapped": 98.5},
                "dr_variants": [
                    {
                        "chrom": "AL123456.3",
                        "genome_pos": 761155,
                        "ref": "C",
                        "alt": "T",
                        "gene": "rpoB",
                        "change": "p.Ser450Leu",
                        "type": "missense_variant",
                        "freq": 0.96,
                        "depth": 50,
                        "who_group": 1,
                    }
                ],
                "other_variants": [],
            }
        ),
        encoding="utf-8",
    )
    res_tbp = runner.invoke(app, ["audit", "-i", str(tbp_path), "-f", "tbprofiler"])
    assert res_tbp.exit_code == 0
    parsed = json.loads(res_tbp.stdout)
    assert "INPUT_CHROMOSOME_ALIAS_NORMALIZED" in parsed["warnings"]
    assert parsed["dr_profile"] == "RR-TB"

    vcf_path = tmp_path / "srr002.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "NC_000962.3\t761155\t.\tC\tT\t99\tPASS\t"
        "GENE=rpoB;HGVS=S531L;CONSEQUENCE=missense;DP=60;AD_ALT=57;WHO_GROUP=1\n",
        encoding="utf-8",
    )
    res_vcf = runner.invoke(app, ["audit", "-i", str(vcf_path), "-f", "vcf"])
    assert res_vcf.exit_code == 0
    parsed_vcf = json.loads(res_vcf.stdout)
    assert parsed_vcf["variants"][0]["who_hgvs"] == "p.Ser450Leu"
    assert "INPUT_LEGACY_ECOLI_NUMBERING" in parsed_vcf["warnings"]


def test_cli_batch_exports_master_csv_with_snp_dists(tmp_path: Path) -> None:
    in_dir = tmp_path / "samples"
    in_dir.mkdir()
    (in_dir / "s1.json").write_text(
        json.dumps(
            {
                "sample_id": "SRR10",
                "metadata": {"accession_id": "SRR10", "collection_year": 2019},
                "qc": {"median_depth": 50.0, "mean_depth": 52.3, "breadth_10x_pct": 98.0},
                "variants": [
                    {
                        "chrom": "NC_000962.3",
                        "pos": 761155,
                        "ref": "C",
                        "alt": "T",
                        "gene": "rpoB",
                        "who_hgvs": "p.Ser450Leu",
                        "consequence": "missense",
                        "vaf": 0.98,
                        "dp": 50,
                        "ad_alt": 49,
                        "who_group": 1,
                    },
                    {
                        "chrom": "NC_000962.3",
                        "pos": 765000,
                        "ref": "A",
                        "alt": "G",
                        "gene": "rpoC",
                        "who_hgvs": "p.NovelMut",
                        "consequence": "missense",
                        "vaf": 0.95,
                        "dp": 50,
                        "ad_alt": 47,
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    (in_dir / "s2.json").write_text(
        json.dumps(
            {
                "sample_id": "SRR02",
                "metadata": {"accession_id": "SRR02", "collection_year": 2023},
                "qc": {"median_depth": 45.0, "breadth_10x_pct": 97.5, "kraken2_mtbc_pct": 95.0},
                "variants": [],
            }
        ),
        encoding="utf-8",
    )
    dists_path = tmp_path / "dists.tsv"
    dists_path.write_text(
        "snp-dists\tSRR02\tSRR10\nSRR02\t0\t4\nSRR10\t4\t0\n",
        encoding="utf-8",
    )
    out_csv = tmp_path / "master.csv"
    res = runner.invoke(
        app,
        [
            "batch",
            "--input-dir",
            str(in_dir),
            "--output-csv",
            str(out_csv),
            "--snp-dists",
            str(dists_path),
        ],
    )
    assert res.exit_code == 0
    with out_csv.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == MASTER_CSV_COLUMNS
        rows = list(reader)
    assert [r["accession_id"] for r in rows] == ["SRR02", "SRR10"]
    assert rows[0]["era_group"] == "post_2020"
    assert rows[0]["transmission_cluster_tier"] == "DIRECT_RECENT_CLUSTER"
    assert rows[1]["era_group"] == "pre_2020"
    assert rows[1]["region"] == "Unrecorded"
    assert rows[1]["comp_mut_rpoA_rpoC_ahpC"] == "rpoC:p.NovelMut[TIER_2]"


def test_sliding_window_depth_and_qc_edge_cases() -> None:
    rules = load_rules_bundle()

    # Empty depth profile returns None metrics
    empty = summarize_per_base_depths("katG", [], 0.0, rules)
    assert empty.locus_mean_depth is None

    # Complete deletion: 200 bp at 0x against 50x median
    comp_prof = summarize_per_base_depths(
        "katG",
        [0.0] * 200,
        50.0,
        rules,
        flank_upstream_ratio=1.0,
        flank_downstream_ratio=0.95,
    )
    comp_call = audit_deletion_profile(comp_prof, "PASS", 50.0, rules)
    assert comp_call.classification == "COMPLETE_GENE_DELETION"
    assert comp_call.confidence == "HIGH_CONFIDENCE"

    # Subclonal deletion candidate: 150 bp at 0.35x ratio
    sub_prof = summarize_per_base_depths(
        "katG", [50.0] * 50 + [17.5] * 150 + [50.0] * 50, 50.0, rules
    )
    sub_call = audit_deletion_profile(sub_prof, "LOW_DEPTH_CAUTION", 20.0, rules)
    assert sub_call.classification == "SUBCLONAL_DELETION_CANDIDATE"
    assert sub_call.confidence == "MANUAL_IGV_REVIEW_REQUIRED"

    # QC edge cases
    assert evaluate_sample_qc(SampleQCInput(median_depth=20.0, breadth_10x_pct=90.0), rules)[0] == (
        "LOW_DEPTH_CAUTION"
    )
    assert (
        evaluate_sample_qc(
            SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0, kraken2_mtbc_pct=70.0), rules
        )[0]
        == "FAIL_QC"
    )
    assert classify_transmission_cluster(8, rules) == "PLAUSIBLE_TRANSMISSION_CLUSTER"
    assert classify_transmission_cluster(25, rules) == "UNCLUSTERED"
    assert classify_transmission_cluster(None, rules) == "NOT_PROVIDED"

    # Strand bias filters minor heteroresistance
    biased_raw = RawVariantInput(
        chrom="NC_000962.3",
        pos=761155,
        ref="C",
        alt="T",
        gene="rpoB",
        who_hgvs="p.Ser450Leu",
        vaf=0.10,
        dp=80,
        ad_alt=8,
        mean_bq=30.0,
        mean_mq=60.0,
        strand_fwd_alt=8,
        strand_rev_alt=0,
        who_group=1,
    )
    graded_biased = grade_variant(normalize_variant(biased_raw, rules), rules)
    assert graded_biased.heteroresistance_tier == "FILTERED_NOISE"

    # Complete deletion of mmpL5 overrides Rv0678 resistance
    rv_raw = RawVariantInput(
        chrom="NC_000962.3",
        pos=779129,
        ref="AT",
        alt="A",
        gene="Rv0678",
        who_hgvs="c.141del",
        consequence="frameshift",
        vaf=0.90,
        dp=50,
        ad_alt=45,
        who_group=2,
    )
    graded_rv = grade_variant(normalize_variant(rv_raw, rules), rules)
    epi_del = resolve_bdq_cfz_epistasis([graded_rv], rules, complete_deleted_genes={"mmpL5"})
    assert epi_del.status == "EPISTATICALLY_SUSCEPTIBLE"

    # Deterministic dumps + partial deletion check without overlap
    payload = {
        "sample_id": "DET1",
        "qc": {"median_depth": 40.0, "breadth_10x_pct": 98.0},
        "variants": [],
        "coverage_profile": CoverageProfileInput(
            gene="pncA", longest_low_depth_block_bp=10, cds_bases_below_0_15_ratio_pct=1.0
        ).model_dump(),
    }
    res = audit_sample_dict(payload, rules=rules)
    assert res["deletions"]["pncA"]["classification"] == "NONE"
    assert dumps_deterministic(res) == dumps_deterministic(res)


def test_rrs_a1401g_concordant_and_g1484t_off_target_escape() -> None:
    rules = load_rules_bundle()
    base_qc = {"median_depth": 50.0, "breadth_10x_pct": 98.5, "kraken2_mtbc_pct": 98.0}

    a1401g = audit_sample_dict(
        {
            "sample_id": "RRS_A1401G",
            "qc": base_qc,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 1473246,
                    "ref": "A",
                    "alt": "G",
                    "gene": "rrs",
                    "who_hgvs": "n.1401A>G",
                    "consequence": "missense",
                    "vaf": 0.98,
                    "dp": 50,
                    "ad_alt": 49,
                    "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert a1401g["diagnostics"]["xpert_mtb_xdr"]["amikacin"] == "CONCORDANT_DETECTED"
    assert a1401g["xpert_escape_flag"] == 0

    g1484t = audit_sample_dict(
        {
            "sample_id": "RRS_G1484T",
            "qc": base_qc,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 1473329,
                    "ref": "G",
                    "alt": "T",
                    "gene": "rrs",
                    "who_hgvs": "n.1484G>T",
                    "consequence": "missense",
                    "vaf": 0.97,
                    "dp": 50,
                    "ad_alt": 48,
                    "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    for drug in ("amikacin", "kanamycin", "capreomycin"):
        assert g1484t["diagnostics"]["xpert_mtb_xdr"][drug] == "ESCAPE_OFF_TARGET_VARIANT"
    assert g1484t["xpert_escape_flag"] == 1


def test_cli_audit_tbprofiler_v6_json_schema(tmp_path: Path) -> None:
    v6_path = tmp_path / "SRR_V6.json"
    v6_path.write_text(
        json.dumps(
            {
                "id": "tbprofiler",
                "main_lineage": "lineage1",
                "sub_lineage": "lineage1.1.1.1",
                "qc": {
                    "genome_median_depth": 95.0,
                    "target_qc": [
                        {"target": "rpoB", "percent_depth_pass": 100.0},
                        {"target": "mmpR5", "percent_depth_pass": 100.0},
                    ],
                },
                "dr_variants": [
                    {
                        "chrom": "Chromosome",
                        "pos": 779273,
                        "ref": "T",
                        "alt": "TCG",
                        "gene_name": "mmpR5",
                        "locus_tag": "Rv0678",
                        "type": "frameshift_variant",
                        "change": "p.Pro97fs",
                        "depth": 97,
                        "forward_reads": 53,
                        "reverse_reads": 44,
                        "freq": 1.0,
                        "drugs": [{"drug": "bedaquiline", "confidence": "Assoc w R"}],
                    }
                ],
                "other_variants": [],
            }
        ),
        encoding="utf-8",
    )
    res = runner.invoke(app, ["audit", "-i", str(v6_path), "-f", "tbprofiler"])
    assert res.exit_code == 0
    parsed = json.loads(res.stdout)
    assert parsed["sample_id"] == "SRR_V6"
    assert parsed["metadata"]["sublineage"] == "lineage1.1.1.1"
    assert parsed["bpalm_xdr_blind_spot_flag"] == 1
    assert parsed["variants"][0]["gene"] == "Rv0678"
    assert parsed["variants"][0]["ad_alt"] == 97
    assert parsed["variants"][0]["strand_fwd_alt"] == 53
    assert parsed["diagnostics"]["xpert_mtb_xdr"]["bedaquiline"] == "ASSAY_BLIND_SPOT_BPALM"


def test_rrs_517_streptomycin_only_does_not_trigger_slid_escape(tmp_path: Path) -> None:
    p = tmp_path / "SRR_RRS517.json"
    p.write_text(
        json.dumps(
            {
                "id": "SRR_RRS517",
                "main_lineage": "lineage2",
                "sub_lineage": "lineage2.2.2",
                "qc": {
                    "genome_median_depth": 115.0,
                    "target_qc": [{"target": "rrs", "percent_depth_pass": 100.0}],
                },
                "dr_variants": [
                    {
                        "chrom": "Chromosome",
                        "pos": 1472362,
                        "ref": "C",
                        "alt": "T",
                        "gene_name": "rrs",
                        "type": "non_coding_transcript_exon_variant",
                        "change": "n.517C>T",
                        "depth": 112,
                        "forward_reads": 55,
                        "reverse_reads": 56,
                        "freq": 0.99,
                        "drugs": [{"drug": "streptomycin", "confidence": "Assoc w R"}],
                    }
                ],
                "other_variants": [],
            }
        ),
        encoding="utf-8",
    )
    res = runner.invoke(app, ["audit", "-i", str(p), "-f", "tbprofiler"])
    assert res.exit_code == 0
    parsed = json.loads(res.stdout)
    assert parsed["xpert_escape_flag"] == 0
    for drug in ("amikacin", "kanamycin", "capreomycin"):
        assert parsed["diagnostics"]["xpert_mtb_xdr"][drug] == "CONCORDANT_SUSCEPTIBLE"
