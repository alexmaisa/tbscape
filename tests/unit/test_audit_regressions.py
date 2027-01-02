"""Regression tests for diagnostic precision, epistasis, normalization, and coverage."""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path

from tbscape.cohort_exporter import audit_to_master_row
from tbscape.engine import audit_sample_dict, audit_sample_model
from tbscape.epistasis_engine import grade_variant
from tbscape.models import CoverageProfileInput, RawVariantInput, SampleAuditInput, SampleQCInput
from tbscape.mosdepth_loader import (
    attach_mosdepth_to_sample,
    compute_masked_median_depth,
    parse_mosdepth_per_base,
    parse_mosdepth_regions,
)
from tbscape.normalizer import normalize_variant
from tbscape.parsers import parse_vcf_file
from tbscape.rules_loader import DEFAULT_RULES_DIR, load_rules_bundle, sha256_file

BASE_QC = {"median_depth": 80.0, "breadth_10x_pct": 99.0, "kraken2_mtbc_pct": 98.0}


def test_atpe_only_flags_bedaquiline_only_not_all_bpalm_drugs() -> None:
    rules = load_rules_bundle()
    res = audit_sample_dict(
        {
            "sample_id": "ATPE_ONLY",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 1461127,
                    "ref": "A",
                    "alt": "G",
                    "gene": "atpE",
                    "who_hgvs": "p.Asp28Gly",
                    "vaf": 0.90,
                    "dp": 80,
                    "ad_alt": 72,
                    "who_group": 2,
                    "drugs": ["bedaquiline"],
                }
            ],
        },
        rules=rules,
    )
    for assay in ("xpert_mtb_rif_classic", "xpert_mtb_rif_ultra", "xpert_mtb_xdr"):
        assert res["diagnostics"][assay]["bedaquiline"] == "ASSAY_BLIND_SPOT_BPALM"
        for other in ("clofazimine", "linezolid", "pretomanid", "delamanid"):
            assert other not in res["diagnostics"][assay]
    assert res["bpalm_xdr_blind_spot_flag"] == 1


def test_atpe_rv0678_fixed_mmpl5_overrides_clofazimine_only() -> None:
    rules = load_rules_bundle()
    res = audit_sample_dict(
        {
            "sample_id": "ATPE_RV_MMPL5",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 1461127,
                    "ref": "A",
                    "alt": "G",
                    "gene": "atpE",
                    "who_hgvs": "p.Asp28Gly",
                    "vaf": 0.95,
                    "dp": 80,
                    "ad_alt": 76,
                    "who_group": 1,
                    "drugs": ["bedaquiline"],
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 779129,
                    "ref": "AT",
                    "alt": "A",
                    "gene": "Rv0678",
                    "who_hgvs": "c.141del",
                    "consequence": "frameshift",
                    "vaf": 0.92,
                    "dp": 80,
                    "ad_alt": 74,
                    "who_group": 2,
                    "drugs": ["bedaquiline", "clofazimine"],
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 777581,
                    "ref": "G",
                    "alt": "T",
                    "gene": "mmpL5",
                    "who_hgvs": "p.Tyr300*",
                    "consequence": "stop_gained",
                    "vaf": 0.98,
                    "dp": 80,
                    "ad_alt": 78,
                },
            ],
        },
        rules=rules,
    )
    assert res["drug_calls"]["bedaquiline"] == "RESISTANT"
    assert res["drug_calls"]["clofazimine"] == "EPISTATICALLY_SUSCEPTIBLE"
    assert res["diagnostics"]["xpert_mtb_xdr"]["bedaquiline"] == "ASSAY_BLIND_SPOT_BPALM"
    assert "clofazimine" not in res["diagnostics"]["xpert_mtb_xdr"]


def test_ambiguous_epistasis_propagates_to_bedaquiline_and_clofazimine() -> None:
    rules = load_rules_bundle()
    res = audit_sample_dict(
        {
            "sample_id": "EPI_AMB",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 779129,
                    "ref": "AT",
                    "alt": "A",
                    "gene": "Rv0678",
                    "who_hgvs": "c.141del",
                    "consequence": "frameshift",
                    "vaf": 0.90,
                    "dp": 80,
                    "ad_alt": 72,
                    "who_group": 2,
                    "drugs": ["bedaquiline", "clofazimine"],
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 777581,
                    "ref": "G",
                    "alt": "T",
                    "gene": "mmpL5",
                    "who_hgvs": "p.Tyr300*",
                    "consequence": "stop_gained",
                    "vaf": 0.40,
                    "dp": 80,
                    "ad_alt": 32,
                },
            ],
        },
        rules=rules,
    )
    assert res["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert res["drug_calls"]["bedaquiline"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert res["drug_calls"]["clofazimine"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"


def test_multi_mutation_and_cumulative_same_probe_vaf_are_detected() -> None:
    rules = load_rules_bundle()
    # ERR4020182-like: on-target RRDR Met434Ile + off-target Ile491Phe
    res_rif = audit_sample_dict(
        {
            "sample_id": "MULTI_RIF",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 761108,
                    "gene": "rpoB",
                    "who_hgvs": "p.Met434Ile",
                    "vaf": 0.78,
                    "dp": 100,
                    "ad_alt": 78,
                    "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 761277,
                    "gene": "rpoB",
                    "who_hgvs": "p.Ile491Phe",
                    "vaf": 0.72,
                    "dp": 100,
                    "ad_alt": 72,
                    "who_group": 1,
                },
            ],
        },
        rules=rules,
    )
    assert res_rif["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_DETECTED"
    assert res_rif["xpert_escape_flag"] == 0
    assert "CO_OCCURRING_SECONDARY_ESCAPE_VARIANT" in res_rif["warnings"]

    # SRR12416822-like: gyrA Asp94Tyr (0.74) + Asp94Gly (0.19)
    res_fq = audit_sample_dict(
        {
            "sample_id": "MULTI_FQ",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 7581,
                    "gene": "gyrA",
                    "who_hgvs": "p.Asp94Tyr",
                    "vaf": 0.74,
                    "dp": 200,
                    "ad_alt": 148,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 7581,
                    "gene": "gyrA",
                    "who_hgvs": "p.Asp94Gly",
                    "vaf": 0.19,
                    "dp": 200,
                    "ad_alt": 38,
                    "who_group": 1,
                },
            ],
        },
        rules=rules,
    )
    assert res_fq["diagnostics"]["xpert_mtb_xdr"]["fluoroquinolones"] == "CONCORDANT_DETECTED"
    assert res_fq["xpert_escape_flag"] == 0

    # Cumulative same-probe sub-LoD alleles: 0.12 + 0.12 >= 0.20 Ultra LoD
    res_cum = audit_sample_dict(
        {
            "sample_id": "CUM_LOD",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 761155,
                    "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu",
                    "vaf": 0.12,
                    "dp": 100,
                    "ad_alt": 12,
                    "mean_bq": 30.0,
                    "mean_mq": 60.0,
                    "strand_fwd_alt": 6,
                    "strand_rev_alt": 6,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 761155,
                    "gene": "rpoB",
                    "who_hgvs": "p.Ser450Trp",
                    "vaf": 0.12,
                    "dp": 100,
                    "ad_alt": 12,
                    "mean_bq": 30.0,
                    "mean_mq": 60.0,
                    "strand_fwd_alt": 6,
                    "strand_rev_alt": 6,
                    "who_group": 1,
                },
            ],
        },
        rules=rules,
    )
    assert res_cum["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_DETECTED"
    assert res_cum["diagnostics"]["xpert_mtb_rif_classic"]["rifampicin"] == (
        "ESCAPE_LOW_VAF_HETERORESISTANCE"
    )


def test_mmpl5_deletion_does_not_emit_escape_large_deletion() -> None:
    rules = load_rules_bundle()
    res = audit_sample_dict(
        {
            "sample_id": "MMPL5_DEL",
            "qc": BASE_QC,
            "variants": [],
            "coverage_profile": CoverageProfileInput(
                gene="mmpL5",
                cds_bases_below_0_15_ratio_pct=95.0,
                flank_upstream_ratio=1.0,
                flank_downstream_ratio=1.0,
            ).model_dump(),
        },
        rules=rules,
    )
    assert res["deletions"]["mmpL5"]["classification"] == "COMPLETE_GENE_DELETION"
    assert res["xpert_escape_flag"] == 0
    for assay_map in res["diagnostics"].values():
        assert all(cat != "ESCAPE_LARGE_DELETION" for cat in assay_map.values())


def test_minor_heteroresistance_enforces_gates_without_bq_and_low_depth_qc() -> None:
    rules = load_rules_bundle()
    low_dp = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=1472362,
            gene="rrs",
            who_hgvs="n.517C>T",
            vaf=0.15,
            dp=40,
            ad_alt=6,
            strand_fwd_alt=3,
            strand_rev_alt=3,
            mean_bq=None,
            who_group=1,
        ),
        rules,
    )
    # Missing mean_bq/mean_mq on minor candidate -> UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED
    assert grade_variant(low_dp, rules).heteroresistance_tier == (
        "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED"
    )

    uni_strand = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=761155,
            gene="rpoB",
            who_hgvs="p.Ser450Leu",
            vaf=0.12,
            dp=80,
            ad_alt=10,
            strand_fwd_alt=10,
            strand_rev_alt=0,
            mean_bq=30.0,
            mean_mq=60.0,
            who_group=1,
        ),
        rules,
    )
    assert grade_variant(uni_strand, rules).heteroresistance_tier == "FILTERED_NOISE"

    low_ad = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=761155,
            gene="rpoB",
            who_hgvs="p.Ser450Leu",
            vaf=0.06,
            dp=60,
            ad_alt=4,
            strand_fwd_alt=2,
            strand_rev_alt=2,
            mean_bq=None,
            who_group=1,
        ),
        rules,
    )
    assert grade_variant(low_ad, rules).heteroresistance_tier == (
        "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED"
    )

    valid_no_bq = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=761155,
            gene="rpoB",
            who_hgvs="p.Ser450Leu",
            vaf=0.12,
            dp=80,
            ad_alt=10,
            strand_fwd_alt=5,
            strand_rev_alt=5,
            mean_bq=None,
            who_group=1,
        ),
        rules,
    )
    graded_unver = grade_variant(valid_no_bq, rules, qc_status="PASS")
    assert graded_unver.heteroresistance_tier == "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED"
    assert "MINOR_HETERORESISTANCE_NOT_CALLED_MISSING_VCF_METRICS" in graded_unver.warnings

    valid_full = valid_no_bq.model_copy(update={"mean_bq": 30.0, "mean_mq": 60.0})
    graded_ok = grade_variant(valid_full, rules, qc_status="PASS")
    assert graded_ok.heteroresistance_tier == "MINOR_HETERORESISTANCE_WARNING"

    suppressed = grade_variant(valid_full, rules, qc_status="LOW_DEPTH_CAUTION")
    assert suppressed.heteroresistance_tier == "FILTERED_NOISE"
    assert "MINOR_HETERORESISTANCE_SUPPRESSED_LOW_DEPTH" in suppressed.warnings


def test_generic_legacy_codon_projection_and_missing_pos_inference() -> None:
    rules = load_rules_bundle()
    # rpoB legacy codon 522 (not in static known_aliases) -> 522 - 81 = 441
    rpob = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=None,
            gene="rpoB",
            input_notation="S522L",
            vaf=0.95,
            dp=60,
            ad_alt=57,
            who_group=1,
        ),
        rules,
    )
    assert rpob.who_hgvs == "p.Ser441Leu"
    assert rpob.pos is not None and 761082 <= rpob.pos <= 761162
    assert "INPUT_LEGACY_ECOLI_NUMBERING" in rpob.warnings
    assert "GENOMIC_POS_INFERRED_FROM_HGVS" in rpob.warnings

    # gyrB legacy codon 539 (not in static known_aliases) -> 539 - 39 = 500
    gyrb = normalize_variant(
        RawVariantInput(
            chrom="NC_000962.3",
            pos=None,
            gene="gyrB",
            input_notation="T539N",
            vaf=0.95,
            dp=60,
            ad_alt=57,
            who_group=1,
        ),
        rules,
    )
    assert gyrb.who_hgvs == "p.Thr500Asn"
    assert gyrb.pos is not None and 6716 <= gyrb.pos <= 6754
    assert "INPUT_LEGACY_GYRB_NUMBERING" in gyrb.warnings
    assert "GENOMIC_POS_INFERRED_FROM_HGVS" in gyrb.warnings


def test_optional_local_who_catalogue_grades_standalone_vcf(tmp_path: Path) -> None:
    rules_copy = tmp_path / "rules"
    shutil.copytree(DEFAULT_RULES_DIR, rules_copy)
    cat_path = rules_copy / "who_catalogue_v2.tsv.gz"
    with gzip.open(cat_path, "wt", encoding="utf-8") as handle:
        handle.write("gene\tvariant\tdrug\tfinal_conf_grading\n")
        handle.write("rpoB\tp.Ser450Leu\trifampicin\t1) Assoc w R\n")

    import json

    manifest_path = rules_copy / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["files_sha256"]["who_catalogue_v2.tsv.gz"] = sha256_file(cat_path)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    bundle = load_rules_bundle(rules_copy)
    vcf_path = tmp_path / "raw.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "NC_000962.3\t761155\t.\tC\tT\t99\tPASS\t"
        "GENE=rpoB;HGVS=p.Ser450Leu;CONSEQUENCE=missense;DP=60;AD_ALT=58\n",
        encoding="utf-8",
    )
    sample = parse_vcf_file(vcf_path)
    sample = sample.model_copy(
        update={"qc": SampleQCInput(median_depth=60.0, breadth_10x_pct=99.0)}
    )
    res = audit_sample_model(sample, rules=bundle)
    assert res["drug_calls"]["rifampicin"] == "RESISTANT"
    assert res["variants"][0]["who_group"] == 1


def test_who2021_pre_xdr_and_sample_hetero_and_csv_filtering() -> None:
    rules = load_rules_bundle()
    # RR-TB + FQ (no INH) must be Pre-XDR under WHO 2021; neutral markers stay out of CSV
    res = audit_sample_dict(
        {
            "sample_id": "WHO2021_TEST",
            "qc": BASE_QC,
            "variants": [
                {
                    "chrom": "NC_000962.3",
                    "pos": 761155,
                    "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu",
                    "vaf": 0.99,
                    "dp": 80,
                    "ad_alt": 79,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 7581,
                    "gene": "gyrA",
                    "who_hgvs": "p.Asp94Gly",
                    "vaf": 0.99,
                    "dp": 80,
                    "ad_alt": 79,
                    "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 7585,
                    "gene": "gyrA",
                    "who_hgvs": "p.Ser95Thr",
                    "vaf": 1.0,
                    "dp": 80,
                    "ad_alt": 80,
                    "who_group": 5,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 2154724,
                    "gene": "katG",
                    "who_hgvs": "p.Arg463Leu",
                    "vaf": 0.45,
                    "dp": 80,
                    "ad_alt": 36,
                    "who_group": 5,
                },
                {
                    "chrom": "NC_000962.3",
                    "pos": 1416124,
                    "gene": "Rv1258c",
                    "who_hgvs": "c.580_581insC",
                    "consequence": "frameshift",
                    "vaf": 0.99,
                    "dp": 80,
                    "ad_alt": 79,
                    "who_group": 3,
                },
            ],
        },
        rules=rules,
    )
    assert res["dr_profile"] == "Pre-XDR"
    assert res["heteroresistance_tier"] == "FIXED_VARIANT"

    row = audit_to_master_row(res, rules=rules)
    assert row["fq_variant"] == "gyrA:p.Asp94Gly"
    assert row["katG_inhA_variant"] == "WT"
    assert row["large_del_lof_flag"] == "none"
    assert row["region"] == "Unrecorded"


def test_mosdepth_per_base_masked_median_and_short_gene_deletion(tmp_path: Path) -> None:
    rules = load_rules_bundle()
    rv0678 = rules.loci["Rv0678"]
    s0 = int(rv0678["start"]) - 1
    e1 = int(rv0678["end"])

    # Synthetic per-base BED.gz: normal 50x flanks, 0x across entire 498-bp Rv0678 CDS,
    # plus an inflated 5000x depth inside a masked PE/PPE region (must be excluded from median).
    m_start, m_end, _ = rules.mask_intervals[0]
    pb_path = tmp_path / "PB_TEST.per-base.bed.gz"
    with gzip.open(pb_path, "wt", encoding="utf-8") as handle:
        handle.write(f"NC_000962.3\t{s0 - 1000}\t{s0}\t50\n")
        handle.write(f"NC_000962.3\t{s0}\t{e1}\t0\n")
        handle.write(f"NC_000962.3\t{e1}\t{e1 + 1000}\t50\n")
        handle.write(f"NC_000962.3\t{m_start - 1}\t{m_end}\t5000\n")

    masked_med = compute_masked_median_depth(pb_path, rules.mask_intervals)
    assert masked_med == 50.0

    profiles = parse_mosdepth_per_base(pb_path, rules=rules, genome_median_depth=masked_med)
    rv_prof = next(p for p in profiles if p.gene == "Rv0678")
    assert rv_prof.cds_bases_below_0_15_ratio_pct == 100.0
    assert rv_prof.flank_upstream_ratio == 1.0
    assert rv_prof.flank_downstream_ratio == 1.0

    sample = SampleAuditInput(
        sample_id="PB_TEST",
        qc=SampleQCInput(median_depth=None, breadth_10x_pct=99.0),
    )
    enriched = attach_mosdepth_to_sample(sample, tmp_path, rules=rules)
    audit = audit_sample_model(enriched, rules=rules)
    assert audit["deletions"]["Rv0678"]["classification"] == "COMPLETE_GENE_DELETION"
    assert audit["deletions"]["Rv0678"]["confidence"] == "HIGH_CONFIDENCE"

    # Flanked region BED emits warning about reduced short-gene sensitivity
    reg_path = tmp_path / "FLANKED.bed"
    reg_path.write_text(
        f"Chromosome\t{s0 - 1000}\t{e1 + 1000}\tRv0678|Rv0678\t40.0\n",
        encoding="utf-8",
    )
    reg_profs = parse_mosdepth_regions(reg_path, genome_median_depth=50.0, rules=rules)
    assert "FLANKED_REGION_BED" in reg_profs[0].region_note
