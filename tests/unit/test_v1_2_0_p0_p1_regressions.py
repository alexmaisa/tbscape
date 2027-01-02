"""Regression tests for TBScape v1.2.0 P0/P1 scientific fixes and S-01..S-07 controls."""

from __future__ import annotations

import gzip
import importlib.util
import json
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from tbscape._epistasis_rules import counts_consistent
from tbscape._hgvs_utils import normalize_legacy_operon_promoter
from tbscape._stats import wilson_lower_bound, wilson_upper_bound
from tbscape._vcf_metrics import canonical_trim_allele, extract_vcf_record_metrics
from tbscape.cli import app
from tbscape.cohort_exporter import MASTER_CSV_COLUMNS, audit_to_master_row
from tbscape.coverage_auditor import summarize_per_base_depths
from tbscape.engine import audit_sample_dict, audit_sample_model
from tbscape.models import (
    CoverageProfileInput,
    RawVariantInput,
    SampleAuditInput,
    SampleQCInput,
)
from tbscape.mosdepth_loader import attach_mosdepth_to_sample, parse_mosdepth_per_base
from tbscape.normalizer import normalize_variant
from tbscape.rules_loader import DEFAULT_RULES_DIR, RulesVerificationError, load_rules_bundle
from tbscape.security import InputParseError
from tbscape.vcf_enricher import attach_vcf_quality_to_sample, parse_vcf_file

REPO_ROOT = Path(__file__).resolve().parents[2]
QC_PASS = {"median_depth": 60.0, "breadth_10x_pct": 99.0, "kraken2_mtbc_pct": 98.0}
runner = CliRunner()


def _load_script(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_g01_g02_epistasis_wilson_clonality_mmps5_and_s02_counts() -> None:
    rules = load_rules_bundle()
    # S-02: Wilson bounds and ad_alt > dp / VAF drift domain guards
    with pytest.raises(ValueError):
        wilson_lower_bound(0, 0)
    with pytest.raises(ValueError):
        wilson_upper_bound(0, 0)
    with pytest.raises(ValueError):
        wilson_lower_bound(11, 10)
    mk = lambda vaf, ad, dp: normalize_variant(  # noqa: E731
        RawVariantInput(chrom="NC_000962.3", pos=777979, gene="mmpL5", vaf=vaf, ad_alt=ad, dp=dp),
        rules,
    )
    assert counts_consistent(mk(0.95, 95, 100), 0.15) is True
    assert counts_consistent(mk(0.95, 105, 100), 0.15) is False
    assert counts_consistent(mk(0.95, 50, 100), 0.15) is False

    # G-01: High-depth clonal mmpL5 LoF passes Wilson 1-sided 95% -> EPISTATICALLY_SUSCEPTIBLE
    mmpl5_ok = audit_sample_dict(
        {
            "sample_id": "G01_MMPL5_OK",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.96, "dp": 100, "ad_alt": 96, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 777979, "gene": "mmpL5",
                    "who_hgvs": "c.501del", "consequence": "frameshift",
                    "vaf": 0.97, "dp": 100, "ad_alt": 97,
                },
            ],
        },
        rules=rules,
    )
    assert mmpl5_ok["bdq_epistasis_status"] == "EPISTATICALLY_SUSCEPTIBLE"

    # G-01: mmpS5-only clonal LoF -> EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST (no hard override)
    mmps5_only = audit_sample_dict(
        {
            "sample_id": "G01_MMPS5_ONLY",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.96, "dp": 100, "ad_alt": 96, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 778600, "gene": "mmpS5",
                    "who_hgvs": "p.Trp10*", "consequence": "stop_gained",
                    "vaf": 0.97, "dp": 100, "ad_alt": 97,
                },
            ],
        },
        rules=rules,
    )
    assert mmps5_only["bdq_epistasis_status"] == "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST"
    assert mmps5_only["drug_calls"]["bedaquiline"] == "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST"
    assert mmps5_only["primary_call"] == "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST"
    assert "BDQ_EPISTASIS_AMBIGUOUS" in mmps5_only["dr_profile_ambiguity_flags"]
    assert "BPALM_BLIND_SPOT_EPISTASIS_AMBIGUOUS" in mmps5_only["warnings"]

    # G-02: Lineage 4 neutral rpoC p.Gly594Glu & Beijing p.Glu1092Asp excluded
    g02 = audit_sample_dict(
        {
            "sample_id": "G02_RPOC_NEUTRAL",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu", "vaf": 0.98, "dp": 60, "ad_alt": 59, "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3", "pos": 765150, "gene": "rpoC",
                    "who_hgvs": "p.Gly594Glu", "vaf": 0.98, "dp": 60, "ad_alt": 59,
                },
                {
                    "chrom": "NC_000962.3", "pos": 766644, "gene": "rpoC",
                    "who_hgvs": "p.Glu1092Asp", "vaf": 0.98, "dp": 60, "ad_alt": 59,
                },
            ],
        },
        rules=rules,
    )
    assert [c["tier"] for c in g02["compensatory"]["rpoC"]] == [
        "EXCLUDED_NEUTRAL_LINEAGE_MARKER",
        "EXCLUDED_NEUTRAL_LINEAGE_MARKER",
    ]
    assert g02["comp_mut_rpoA_rpoC_ahpC"] == "none"

    # VAF/AD/DP drift emits warning without overriding
    drift = audit_sample_dict(
        {
            "sample_id": "S02_DRIFT",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.95, "dp": 100, "ad_alt": 95, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 777979, "gene": "mmpL5",
                    "who_hgvs": "c.501del", "consequence": "frameshift",
                    "vaf": 0.95, "dp": 100, "ad_alt": 50,
                },
            ],
        },
        rules=rules,
    )
    assert drift["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert "VAF_AD_DP_INCONSISTENT" in drift["warnings"]


def test_b01_borderline_rpob_and_b05_minor_hetero_and_b08_fail_closed() -> None:
    rules = load_rules_bundle()
    # B-01: Borderline rpoB mutation with missing who_group graded natively
    b01 = audit_sample_dict(
        {
            "sample_id": "B01_BORDERLINE",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761277, "gene": "rpoB",
                    "who_hgvs": "p.Ile491Phe", "vaf": 0.96, "dp": 60, "ad_alt": 58,
                    "mean_bq": 35.0, "mean_mq": 60.0, "who_group": None,
                }
            ],
        },
        rules=rules,
    )
    assert "BORDERLINE_RIF_NATIVE_GRADED" in b01["warnings"]
    assert b01["drug_calls"]["rifampicin"] in ("RESISTANT", "RESISTANT_INTERIM")
    assert b01["clinical_stratification"]["borderline_rif_pdst_caveat"] is True

    # B-05: Verified minor heteroresistance -> RESISTANT_MINOR_HETERO in drug_calls
    minor_ok = audit_sample_dict(
        {
            "sample_id": "MINOR_OK",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu", "vaf": 0.12, "dp": 100, "ad_alt": 12,
                    "mean_bq": 32.0, "mean_mq": 60.0, "strand_fwd_alt": 6, "strand_rev_alt": 6,
                    "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert minor_ok["drug_calls"]["rifampicin"] == "RESISTANT_MINOR_HETERO"
    assert "MINOR_HETERORESISTANCE_DRIVEN" in minor_ok["dr_profile_ambiguity_flags"]
    assert "DRUG_CALL_BASED_ON_MINOR_HETERORESISTANCE_ONLY" in minor_ok["warnings"]

    # B-05: Low MQ on FIXED variant -> FILTERED_NOISE
    low_mq = audit_sample_dict(
        {
            "sample_id": "LOW_MQ_FIXED",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu", "vaf": 0.95, "dp": 60, "ad_alt": 57,
                    "mean_bq": 32.0, "mean_mq": 5.0, "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert low_mq["variants"][0]["heteroresistance_tier"] == "FILTERED_NOISE"

    # B-08: Unverified minor candidate without strand/MQ -> UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED
    unver = audit_sample_dict(
        {
            "sample_id": "MINOR_UNVER",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu", "vaf": 0.12, "dp": 100, "ad_alt": 12,
                    "mean_bq": 32.0, "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert unver["variants"][0]["heteroresistance_tier"] == "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED"
    assert unver["primary_call"] == "SUSCEPTIBLE"
    assert "rifampicin" not in unver["drug_calls"]


def test_m01_m02_m03_diagnostics_ahpc_eis_rrs_and_p01_p02_p03() -> None:
    rules = load_rules_bundle()
    # M-02: ahpC surrogate detects katG deletion as CONCORDANT_DETECTED with surrogate warning
    ahpc_paired = audit_sample_dict(
        {
            "sample_id": "AHPC_PAIRED",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 2726145, "ref": "C", "alt": "T",
                    "gene": "ahpC", "who_hgvs": "c.-48C>T", "consequence": "promoter",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57,
                }
            ],
            "coverage_profile": CoverageProfileInput(
                gene="katG", cds_bases_below_0_15_ratio_pct=95.0,
                flank_upstream_ratio=1.0, flank_downstream_ratio=1.0,
                overlaps_probe_window=True,
            ).model_dump(),
        },
        rules=rules,
    )
    assert ahpc_paired["diagnostics"]["xpert_mtb_xdr"]["isoniazid"] == "CONCORDANT_DETECTED"
    assert "DETECTED_VIA_AHPC_SURROGATE" in ahpc_paired["warnings"]

    # M-02: Unpaired ahpC surrogate -> FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT
    ahpc_solo = audit_sample_dict(
        {
            "sample_id": "AHPC_SOLO",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 2726145, "ref": "C", "alt": "T",
                    "gene": "ahpC", "who_hgvs": "c.-48C>T", "consequence": "promoter",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57,
                }
            ],
        },
        rules=rules,
    )
    assert (
        ahpc_solo["diagnostics"]["xpert_mtb_xdr"]["isoniazid"]
        == "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT"
    )
    assert "UNPAIRED_AHPC_SURROGATE_PROBE_SHIFT" in ahpc_solo["warnings"]

    # M-03: eis c.-14C>T hits amikacin; eis c.-10G>A only hits kanamycin (not amikacin)
    eis_10 = audit_sample_dict(
        {
            "sample_id": "EIS_10",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 2715342, "ref": "G", "alt": "A",
                    "gene": "eis", "who_hgvs": "c.-10G>A", "consequence": "promoter",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57, "who_group": 1,
                    "drugs": ["kanamycin", "amikacin"],
                    "drug_who_groups": {"kanamycin": 1, "amikacin": 1},
                }
            ],
        },
        rules=rules,
    )
    assert eis_10["diagnostics"]["xpert_mtb_xdr"]["kanamycin"] == "CONCORDANT_DETECTED"
    assert eis_10["diagnostics"]["xpert_mtb_xdr"]["amikacin"] == "ESCAPE_OFF_TARGET_VARIANT"

    # M-03: rrs per-drug neutral probe shift (R for kanamycin, Group 5 neutral for capreomycin)
    rrs_split = audit_sample_dict(
        {
            "sample_id": "RRS_SPLIT",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 1473246, "ref": "A", "alt": "G",
                    "gene": "rrs", "who_hgvs": "n.1401A>G", "consequence": "non_coding",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57,
                    "drugs": ["kanamycin", "capreomycin"],
                    "drug_who_groups": {"kanamycin": 1, "capreomycin": 5},
                }
            ],
        },
        rules=rules,
    )
    assert rrs_split["diagnostics"]["xpert_mtb_xdr"]["kanamycin"] == "CONCORDANT_DETECTED"
    assert (
        rrs_split["diagnostics"]["xpert_mtb_xdr"]["capreomycin"]
        == "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT"
    )

    # P-01 / P-02 / P-03: Hr-TB + FQ, MFX stratification, fbiD caveat, NPV caveats, CSV cols
    hr_fq = audit_sample_dict(
        {
            "sample_id": "HR_TB_FQ",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 2155168, "gene": "katG",
                    "who_hgvs": "p.Ser315Thr", "vaf": 0.98, "dp": 60, "ad_alt": 59,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3", "pos": 7570, "gene": "gyrA",
                    "who_hgvs": "p.Ala90Val", "vaf": 0.98, "dp": 60, "ad_alt": 59,
                    "who_group": 1, "drugs": ["levofloxacin", "moxifloxacin"],
                },
                {
                    "chrom": "NC_000962.3", "pos": 3339200, "gene": "fbiD",
                    "who_hgvs": "c.83del", "consequence": "frameshift",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57,
                },
            ],
        },
        rules=rules,
    )
    assert hr_fq["dr_profile"] == "Hr-TB"
    assert "HR_TB_FQ_RESISTANT" in hr_fq["dr_profile_ambiguity_flags"]
    assert hr_fq["clinical_stratification"]["inh_resistance_level"] == "HIGH_LEVEL_KATG"
    assert (
        hr_fq["clinical_stratification"]["mfx_resistance_level"]
        == "LOW_LEVEL_MFX_CONSIDER_HIGH_DOSE"
    )
    assert "FBID_DLM_CROSS_RESISTANCE_UNCERTAIN" in hr_fq["warnings"]
    assert hr_fq["drug_npv_caveats"]["bedaquiline"] == "LOW_GENOTYPIC_SENSITIVITY_CONFIRM_PDST"
    assert hr_fq["deletion_audit_status"] == "NOT_EVALUATED_MISSING_COVERAGE_INPUT"
    row = audit_to_master_row(hr_fq, rules=rules)
    for col in ("qc_status", "deletion_audit_status", "dr_profile_ambiguity_flags"):
        assert col in MASTER_CSV_COLUMNS
        assert row[col] != ""


def test_b04_coverage_window_and_s01_bed_bounds(tmp_path: Path) -> None:
    rules = load_rules_bundle()
    # B-04: 40 bp low-depth block must NOT inflate to 60 bp via trimmed window
    depths = [50.0] * 100
    for i in range(30, 70):
        depths[i] = 1.0
    prof = summarize_per_base_depths("katG", depths, 50.0, rules, cds_start_1based=2153889)
    assert prof.longest_low_depth_block_bp == 40
    assert prof.longest_low_depth_start_1based == 2153889 + 30
    assert prof.longest_low_depth_end_1based == 2153889 + 69

    # S-01: Out-of-bounds and overlapping per-base BED rejected
    oob = tmp_path / "oob.per-base.bed"
    oob.write_text("NC_000962.3\t4411500\t4411540\t10.0\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_mosdepth_per_base(oob, rules, 50.0)

    ov = tmp_path / "ov.per-base.bed"
    ov.write_text(
        "NC_000962.3\t100\t200\t50.0\nNC_000962.3\t150\t250\t50.0\n",
        encoding="utf-8",
    )
    with pytest.raises(InputParseError):
        parse_mosdepth_per_base(ov, rules, 50.0)

    # B-08: regions.bed alone rejected unless --allow-degraded-region-bed
    md = tmp_path / "md"
    md.mkdir()
    (md / "S1.regions.bed").write_text("NC_000962.3\t2152888\t2157111\tkatG\t1.0\n", "utf-8")
    sample = SampleAuditInput(sample_id="S1", qc=SampleQCInput(median_depth=50.0))
    with pytest.raises(InputParseError):
        attach_mosdepth_to_sample(sample, md, rules=rules)
    degraded = attach_mosdepth_to_sample(
        sample, md, rules=rules, allow_degraded_region_bed=True
    )
    assert degraded.degraded_region_bed is True
    assert degraded.execution_flags["allow_degraded_region_bed"] is True


def test_b06_vcf_multicaller_filter_s03_s06_hgvs_and_s04_symlink(tmp_path: Path) -> None:
    rules = load_rules_bundle()
    # Multi-allelic Number=R alt_idx+1; DP4/SB gated strictly to n_alts == 1
    ma = extract_vcf_record_metrics(
        "99",
        {"MQ": "58.0"},
        {"DP": "100", "AD": "70,10,20", "ADF": "35,4,10", "ADR": "35,6,10", "DP4": "1,1,9,9"},
        alt_idx=1,
        n_alts=2,
    )
    assert ma["ad_alt"] == 20
    assert ma["strand_fwd_alt"] == 10
    assert ma["strand_rev_alt"] == 10
    assert ma["mean_mq"] == 58.0

    # canonical_trim_allele
    assert canonical_trim_allele(100, "ACGTA", "ATTTA") == (101, "CG", "TT")

    # S-03: >64 ALTs and >50 kb allele rejected
    too_many_alts = tmp_path / "alts.vcf"
    alts_s = ",".join(["A"] * 65)
    too_many_alts.write_text(
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nNC_000962.3\t10\t.\tC\t{alts_s}\t99\tPASS\tGENE=rpoB\n",
        encoding="utf-8",
    )
    with pytest.raises(InputParseError):
        parse_vcf_file(too_many_alts)

    huge_allele = tmp_path / "huge.vcf"
    huge_ref = "A" * 50_001
    huge_allele.write_text(
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nNC_000962.3\t10\t.\t{huge_ref}\tG\t99\tPASS\tGENE=rpoB\n",
        encoding="utf-8",
    )
    with pytest.raises(InputParseError):
        parse_vcf_file(huge_allele)

    # Multi-allelic unsplit INFO emits warning instead of cross-contaminating ALT2
    unsplit_vcf = tmp_path / "unsplit.vcf"
    unsplit_vcf.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "NC_000962.3\t761155\t.\tC\tT,G\t99\tPASS\t"
        "GENE=rpoB;WHO_HGVS=p.Ser450Leu;WHO_GROUP=1\n",
        encoding="utf-8",
    )
    parsed_u = parse_vcf_file(unsplit_vcf)
    assert "VCF_MULTIALLELIC_UNSPLIT_ANNOTATION" in parsed_u.sample_warnings
    assert all(v.who_hgvs is None for v in parsed_u.variants)

    # tbprofiler-txt pos-only allele-mismatch skip
    comp_vcf = tmp_path / "comp.vcf.gz"
    with gzip.open(comp_vcf, "wt", encoding="utf-8") as fh:
        fh.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "NC_000962.3\t761155\t.\tC\tA\t99\tPASS\tDP=100\tGT:AD\t0/1:80,20\n"
        )
    s_txt = SampleAuditInput(
        sample_id="T1",
        variants=[
            RawVariantInput(
                chrom="NC_000962.3", pos=761155, ref=None, alt=None,
                gene="rpoB", who_hgvs="p.Ser450Leu", vaf=0.20, dp=100, who_group=1,
            )
        ],
    )
    enriched = attach_vcf_quality_to_sample(s_txt, comp_vcf, rules=rules)
    assert "VCF_ENRICHMENT_SKIPPED_MISSING_REF_ALT" in enriched.sample_warnings
    assert enriched.variants[0].ad_alt is None

    # S-06: 10,000-char HGVS completes well under 10 ms (anti-ReDoS)
    t0 = time.perf_counter()
    res_hgvs = normalize_legacy_operon_promoter("fabG1", "c.-" + "1" * 10_000 + "C>T", None, rules)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    assert res_hgvs is None
    assert elapsed_ms < 10.0

    # Dynamic fabG1-inhA offset (c.-15 -> c.-777, never conflated with c.-154)
    op = normalize_legacy_operon_promoter("fabG1", "c.-17G>T", None, rules)
    assert op == ("inhA", "c.-779G>T", "inhA_promoter")
    norm_15 = normalize_variant(
        RawVariantInput(chrom="NC_000962.3", gene="inhA", input_notation="c.-15C>T"), rules
    )
    assert norm_15.who_hgvs == "c.-777C>T"

    # S-04: batch symlink escape rejected with exit code 4
    in_dir = tmp_path / "batch_in"
    in_dir.mkdir()
    outside = tmp_path / "outside.json"
    outside.write_text(json.dumps({"sample_id": "ESC", "variants": []}), encoding="utf-8")
    (in_dir / "esc.json").symlink_to(outside)
    res_batch = runner.invoke(
        app,
        ["batch", "--input-dir", str(in_dir), "--output-csv", str(tmp_path / "out.csv")],
    )
    assert res_batch.exit_code == 4


def test_s05_stale_rules_schema_exit_3_and_s07_compare_pdst_sensitivity(tmp_path: Path) -> None:
    # S-05: Stale rules dir missing required v1.2.0 schema keys -> exit code 3
    bad_rules = tmp_path / "bad_rules"
    shutil.copytree(DEFAULT_RULES_DIR, bad_rules)
    # Remove a newly required key from thresholds.yaml and recompute manifest checksum
    thr_path = bad_rules / "thresholds.yaml"
    thr_text = thr_path.read_text(encoding="utf-8").replace(
        "fixed_major_min_mean_mq: 15.0\n", ""
    )
    thr_path.write_text(thr_text, encoding="utf-8")
    import hashlib

    man_path = bad_rules / "manifest.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    man["files_sha256"]["thresholds.yaml"] = hashlib.sha256(thr_path.read_bytes()).hexdigest()
    man_path.write_text(json.dumps(man, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    with pytest.raises(RulesVerificationError):
        load_rules_bundle(bad_rules)

    # S-07: compare_pdst separates LFX/MFX and emits ambiguity + minor-hetero sensitivity analyses
    pdst_mod = _load_script("cmp_pdst_v12", REPO_ROOT / "scripts" / "compare_pdst.py")
    assert pdst_mod.normalize_drug_name("lfx") == "levofloxacin"
    assert pdst_mod.normalize_drug_name("mfx") == "moxifloxacin"
    ev = pdst_mod.evaluate_pdst(
        tbscape_rows=[
            {
                "accession_id": "A",
                "qc_status": "PASS",
                "drug_bedaquiline": "RESISTANT_MINOR_HETERO",
            },
            {
                "accession_id": "B",
                "qc_status": "PASS",
                "drug_bedaquiline": "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST",
            },
            {"accession_id": "C", "qc_status": "FAIL_QC", "drug_bedaquiline": "RESISTANT"},
        ],
        pdst_rows=[
            {"accession_id": "A", "bedaquiline": "R"},
            {"accession_id": "B", "bedaquiline": "R"},
            {"accession_id": "C", "bedaquiline": "R"},
        ],
        drugs=["bedaquiline"],
    )
    bdq = ev["per_drug"]["bedaquiline"]
    assert bdq["n_ambiguous_excluded"] == 1
    assert bdq["metrics"]["tp"] == 1
    assert bdq["sensitivity_analysis_ambiguous_as_resistant"]["tp"] == 2
    assert bdq["sensitivity_analysis_ambiguous_as_susceptible"]["fn"] == 1
    assert bdq["sensitivity_analysis_excluding_minor_hetero"]["n_compared"] == 0
    # Verify audit_sample_model emits clean schema for JSON export
    assert audit_sample_model(SampleAuditInput(sample_id="MIN"))["deletion_audit_status"] == (
        "DISABLED_FAIL_QC"
    )
    assert (
        audit_sample_model(
            SampleAuditInput(
                sample_id="NO_COV",
                qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0),
            )
        )["deletion_audit_status"]
        == "NOT_EVALUATED_MISSING_COVERAGE_INPUT"
    )


def test_v121_minor_only_rv0678_and_atpe_preserve_minor_hetero_status() -> None:
    rules = load_rules_bundle()
    # Minor-only Rv0678 p.Glu104* paired with FILTERED_NOISE mmpL5 (mirrors ERR2510260)
    rv_minor = audit_sample_dict(
        {
            "sample_id": "V121_RV0678_MINOR",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 779300,
                    "gene": "Rv0678",
                    "who_hgvs": "p.Glu104*",
                    "consequence": "stop_gained",
                    "vaf": 0.173,
                    "ad_alt": 9,
                    "dp": 52,
                    "mean_bq": 32.0,
                    "mean_mq": 60.0,
                    "strand_fwd_alt": 5,
                    "strand_rev_alt": 4,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 778000,
                    "gene": "mmpL5",
                    "who_hgvs": "p.Ser160*",
                    "consequence": "stop_gained",
                    "vaf": 0.152,
                    "ad_alt": 7,
                    "dp": 46,
                    "mean_bq": 32.0,
                    "mean_mq": 60.0,
                    "strand_fwd_alt": 3,
                    "strand_rev_alt": 4,
                    "who_group": 3,
                },
            ],
        },
        rules=rules,
    )
    assert rv_minor["bdq_epistasis_status"] == "RESISTANT_MINOR_HETERO"
    assert rv_minor["drug_calls"]["bedaquiline"] == "RESISTANT_MINOR_HETERO"
    assert rv_minor["drug_calls"]["clofazimine"] == "RESISTANT_MINOR_HETERO"
    assert "MINOR_HETERORESISTANCE_DRIVEN" in rv_minor["dr_profile_ambiguity_flags"]

    # Minor-only direct target atpE p.Asp28Val similarly preserves minor-hetero status
    atpe_minor = audit_sample_dict(
        {
            "sample_id": "V121_ATPE_MINOR",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 1461127,
                    "gene": "atpE",
                    "who_hgvs": "p.Asp28Val",
                    "consequence": "missense",
                    "vaf": 0.12,
                    "ad_alt": 12,
                    "dp": 100,
                    "mean_bq": 32.0,
                    "mean_mq": 60.0,
                    "strand_fwd_alt": 6,
                    "strand_rev_alt": 6,
                    "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert atpe_minor["bdq_epistasis_status"] == "RESISTANT_MINOR_HETERO"
    assert atpe_minor["drug_calls"]["bedaquiline"] == "RESISTANT_MINOR_HETERO"
