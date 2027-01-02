"""Regression tests for TBScape v1.1.0 biological, epistasis, and diagnostic fixes."""

from __future__ import annotations

from tbscape.cohort_exporter import audit_to_master_row
from tbscape.engine import audit_sample_dict
from tbscape.models import CoverageProfileInput
from tbscape.normalizer import normalize_variant
from tbscape.parsers import _normalize_consequence
from tbscape.rules_loader import load_rules_bundle

QC_PASS = {"median_depth": 60.0, "breadth_10x_pct": 99.0, "kraken2_mtbc_pct": 98.0}


def test_bpalm_deletion_triggers_blind_spot_and_rv0678_operon_epistasis() -> None:
    rules = load_rules_bundle()
    ddn_del = audit_sample_dict(
        {
            "sample_id": "DDN_DEL",
            "qc": QC_PASS,
            "variants": [],
            "coverage_profile": CoverageProfileInput(
                gene="ddn", cds_bases_below_0_15_ratio_pct=100.0,
                flank_upstream_ratio=1.0, flank_downstream_ratio=1.0,
            ).model_dump(),
        },
        rules=rules,
    )
    assert ddn_del["bpalm_xdr_blind_spot_flag"] == 1
    assert ddn_del["diagnostics"]["xpert_mtb_xdr"]["delamanid"] == "ASSAY_BLIND_SPOT_BPALM"
    assert ddn_del["diagnostics"]["xpert_mtb_xdr"]["pretomanid"] == "ASSAY_BLIND_SPOT_BPALM"
    row = audit_to_master_row(ddn_del, rules=rules)
    assert row["bpalm_who_group"] == "Group_2_Interim"

    # Standalone Rv0678 deletion -> RESISTANT_INTERIM in epistasis
    rv_del = audit_sample_dict(
        {
            "sample_id": "RV_DEL",
            "qc": QC_PASS,
            "coverage_profile": CoverageProfileInput(
                gene="Rv0678", cds_bases_below_0_15_ratio_pct=100.0,
                flank_upstream_ratio=1.0, flank_downstream_ratio=1.0,
            ).model_dump(),
        },
        rules=rules,
    )
    assert rv_del["bdq_epistasis_status"] == "RESISTANT_INTERIM"
    assert rv_del["bpalm_xdr_blind_spot_flag"] == 1

    # Contiguous Rv0678 + mmpL5 complete deletion -> EPISTATICALLY_SUSCEPTIBLE & primary_call
    operon = audit_sample_dict(
        {
            "sample_id": "OPERON_DEL",
            "qc": QC_PASS,
            "coverage_profiles": [
                CoverageProfileInput(
                    gene="Rv0678", cds_bases_below_0_15_ratio_pct=100.0,
                    flank_upstream_ratio=1.0, flank_downstream_ratio=1.0,
                ).model_dump(),
                CoverageProfileInput(
                    gene="mmpL5", cds_bases_below_0_15_ratio_pct=100.0,
                    flank_upstream_ratio=1.0, flank_downstream_ratio=1.0,
                ).model_dump(),
            ],
        },
        rules=rules,
    )
    assert operon["bdq_epistasis_status"] == "EPISTATICALLY_SUSCEPTIBLE"
    assert operon["primary_call"] == "EPISTATICALLY_SUSCEPTIBLE"
    assert operon["bpalm_xdr_blind_spot_flag"] == 0


def test_pigeonhole_epistasis_partial_mmpl5_atpe_ambiguous_and_mmps5_note() -> None:
    rules = load_rules_bundle()
    # Mutually exclusive subclones (0.25 + 0.75 == 1.0) -> AMBIGUOUS
    disjoint = audit_sample_dict(
        {
            "sample_id": "PIG_DISJOINT",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.25, "dp": 100, "ad_alt": 25, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 777581, "gene": "mmpL5",
                    "who_hgvs": "p.Tyr300*", "consequence": "stop_gained",
                    "vaf": 0.75, "dp": 100, "ad_alt": 75,
                },
            ],
        },
        rules=rules,
    )
    assert disjoint["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"

    # Clonal double mutant (0.86 / 0.86) -> EPISTATICALLY_SUSCEPTIBLE (preserves specificity)
    clonal = audit_sample_dict(
        {
            "sample_id": "PIG_CLONAL",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.86, "dp": 100, "ad_alt": 86, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 778600, "gene": "Rv0677c",
                    "who_hgvs": "p.Trp10*", "consequence": "stop_gained",
                    "vaf": 0.86, "dp": 100, "ad_alt": 86,
                },
            ],
        },
        rules=rules,
    )
    # 0.86/0.86 mmpS5-only fails stricter Wilson 1-sided 95% clonality -> AMBIGUOUS
    assert clonal["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert clonal["primary_call"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
    assert "BDQ_EPISTASIS_AMBIGUOUS" in clonal["dr_profile_ambiguity_flags"]
    assert "insufficient binomial depth" in clonal["bdq_epistasis_note"]

    # Partial mmpL5 deletion -> AMBIGUOUS
    part = audit_sample_dict(
        {
            "sample_id": "PART_MMPL5",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.92, "dp": 80, "ad_alt": 74, "who_group": 2,
                },
            ],
            "coverage_profile": CoverageProfileInput(
                gene="mmpL5", longest_low_depth_block_bp=1200,
                cds_bases_below_0_15_ratio_pct=40.0,
            ).model_dump(),
        },
        rules=rules,
    )
    assert part["bdq_epistasis_status"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"

    # atpE + Rv0678 + subclonal mmpL5 -> BDQ RESISTANT, CFZ AMBIGUOUS
    atpe_amb = audit_sample_dict(
        {
            "sample_id": "ATPE_AMB",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 1461127, "gene": "atpE",
                    "who_hgvs": "p.Asp28Gly", "vaf": 0.95, "dp": 80, "ad_alt": 76,
                    "who_group": 1, "drugs": ["bedaquiline"],
                },
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.90, "dp": 80, "ad_alt": 72, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 777581, "gene": "mmpL5",
                    "who_hgvs": "p.Tyr300*", "consequence": "stop_gained",
                    "vaf": 0.40, "dp": 80, "ad_alt": 32,
                },
            ],
        },
        rules=rules,
    )
    assert atpe_amb["drug_calls"]["bedaquiline"] == "RESISTANT"
    assert atpe_amb["drug_calls"]["clofazimine"] == "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"


def test_per_drug_who_isolation_independent_cfz_and_tier1_group45() -> None:
    rules = load_rules_bundle()
    # eis c.-10G>A: KAN Group 1, AMK Group 5 -> no leak, no false neutral probe shift
    eis = audit_sample_dict(
        {
            "sample_id": "EIS_SPLIT",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 2715342, "gene": "eis",
                    "who_hgvs": "c.-10G>A", "consequence": "promoter",
                    "vaf": 0.95, "dp": 80, "ad_alt": 76,
                    "who_group": 1, "drugs": ["kanamycin", "amikacin"],
                    "drug_who_groups": {"kanamycin": 1, "amikacin": 5},
                },
                {
                    "chrom": "NC_000962.3", "pos": 2714500, "gene": "eis",
                    "who_hgvs": "c.832delG", "consequence": "frameshift",
                    "vaf": 0.95, "dp": 80, "ad_alt": 76,
                },
            ],
        },
        rules=rules,
    )
    assert eis["drug_calls"]["kanamycin"] == "RESISTANT"
    assert eis["drug_calls"]["amikacin"] == "SUSCEPTIBLE_BENIGN"
    assert eis["diagnostics"]["xpert_mtb_xdr"]["kanamycin"] == "CONCORDANT_DETECTED"
    assert eis["diagnostics"]["xpert_mtb_xdr"]["amikacin"] == "CONCORDANT_SUSCEPTIBLE"
    assert "EIS_PROMOTER_LOF_EPISTASIS_CANDIDATE" in eis["warnings"]

    # Independent Rv1979c CFZ resistance preserved under Rv0678 + mmpL5 override
    indep = audit_sample_dict(
        {
            "sample_id": "INDEP_CFZ",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 779129, "gene": "Rv0678",
                    "who_hgvs": "c.141del", "consequence": "frameshift",
                    "vaf": 0.95, "dp": 80, "ad_alt": 76, "who_group": 2,
                },
                {
                    "chrom": "NC_000962.3", "pos": 777581, "gene": "mmpL5",
                    "who_hgvs": "p.Tyr300*", "consequence": "stop_gained",
                    "vaf": 0.98, "dp": 80, "ad_alt": 78,
                },
                {
                    "chrom": "NC_000962.3", "pos": 2222000, "gene": "Rv1979c",
                    "who_hgvs": "p.Val52Gly", "vaf": 0.95, "dp": 80, "ad_alt": 76,
                    "who_group": 1, "drugs": ["clofazimine"],
                },
            ],
        },
        rules=rules,
    )
    assert indep["drug_calls"]["bedaquiline"] == "EPISTATICALLY_SUSCEPTIBLE"
    assert indep["drug_calls"]["clofazimine"] == "RESISTANT"

    # Explicit WHO Group 4/5 LoF is NOT overwritten to RESISTANT_INTERIM
    benign_lof = audit_sample_dict(
        {
            "sample_id": "BENIGN_LOF",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 4326100, "gene": "ethA",
                    "who_hgvs": "p.Gln480*", "consequence": "stop_gained",
                    "vaf": 0.95, "dp": 80, "ad_alt": 76, "who_group": 5,
                }
            ],
        },
        rules=rules,
    )
    assert benign_lof["drug_calls"]["ethionamide"] == "SUSCEPTIBLE_BENIGN"


def test_major_min_dp_10_noise_warning_rpoa_exclusion_and_indel_overlap() -> None:
    rules = load_rules_bundle()
    # major_min_dp=10 retains VAF=0.74, DP=19, AD=14
    maj = audit_sample_dict(
        {
            "sample_id": "MAJ_DP19",
            "qc": {"median_depth": 20.0, "breadth_10x_pct": 92.0},
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB",
                    "who_hgvs": "p.Ser450Leu", "vaf": 0.74, "dp": 19, "ad_alt": 14, "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert maj["variants"][0]["heteroresistance_tier"] == "MAJOR_HETERORESISTANCE"

    # Resistance variant filtered as noise emits warning and suppresses borderline flag
    noisy = audit_sample_dict(
        {
            "sample_id": "NOISY_I491F",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761277, "gene": "rpoB",
                    "who_hgvs": "p.Ile491Phe", "vaf": 0.05, "dp": 100, "ad_alt": 5,
                    "mean_bq": 10.0, "mean_mq": 60.0,
                    "strand_fwd_alt": 2, "strand_rev_alt": 3, "who_group": 1,
                },
                {
                    "chrom": "NC_000962.3", "pos": 765000, "gene": "rpoC",
                    "who_hgvs": "p.Val483Ala", "consequence": "missense",
                    "vaf": 0.95, "dp": 60, "ad_alt": 57, "who_group": 1,
                },
            ],
        },
        rules=rules,
    )
    assert "RESISTANCE_VARIANT_FILTERED_AS_NOISE" in noisy["warnings"]
    assert noisy["borderline_rif_mutation"] is False
    assert "BORDERLINE_RIF_MUTATION" not in noisy["warnings"]
    assert noisy["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_SUSCEPTIBLE"
    assert noisy["primary_call"] == "SUSCEPTIBLE"

    # Boundary-spanning deletion starting 2 bp before RRDR (761082) enters probe window
    span = audit_sample_dict(
        {
            "sample_id": "SPAN_DEL",
            "qc": QC_PASS,
            "variants": [
                {
                    "chrom": "NC_000962.3", "pos": 761080, "ref": "ACGTAC", "alt": "A",
                    "gene": "rpoB", "who_hgvs": "p.Thr425_Ser426del",
                    "vaf": 0.90, "dp": 60, "ad_alt": 54, "who_group": 1,
                }
            ],
        },
        rules=rules,
    )
    assert span["diagnostics"]["xpert_mtb_rif_ultra"]["rifampicin"] == "CONCORDANT_DETECTED"


def test_consequences_cum_warnings_canonical_codon_and_hgvs_pos() -> None:
    rules = load_rules_bundle()
    assert _normalize_consequence("transcript_ablation") == "large_deletion"
    assert _normalize_consequence("initiator_codon_variant") == "start_lost"
    assert _normalize_consequence("downstream_gene_variant") == "intergenic"
    assert _normalize_consequence("non_coding_transcript_exon_variant") == "non_coding"

    # Cumulative sub-LoD and missing-VAF warnings
    cum = audit_sample_dict(
        {
            "sample_id": "CUM_WARN",
            "qc": QC_PASS,
            "variants": [
                {"chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB", "who_hgvs": "p.Ser450Leu",
                 "vaf": 0.12, "dp": 100, "ad_alt": 12, "mean_bq": 30.0, "mean_mq": 60.0,
                 "strand_fwd_alt": 6, "strand_rev_alt": 6, "who_group": 1},
                {"chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB", "who_hgvs": "p.Ser450Trp",
                 "vaf": 0.12, "dp": 100, "ad_alt": 12, "mean_bq": 30.0, "mean_mq": 60.0,
                 "strand_fwd_alt": 6, "strand_rev_alt": 6, "who_group": 1},
            ],
        },
        rules=rules,
    )
    assert "CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION" in cum["warnings"]

    miss_vaf = audit_sample_dict(
        {
            "sample_id": "MISS_VAF",
            "qc": QC_PASS,
            "variants": [
                {"chrom": "NC_000962.3", "pos": 761155, "gene": "rpoB", "who_hgvs": "p.Ser450Leu",
                 "vaf": None, "who_group": 1},
            ],
        },
        rules=rules,
    )
    assert "ASSAY_LOD_UNVERIFIED_MISSING_VAF" in miss_vaf["warnings"]

    # Canonical H37Rv rpoB codon 520 is NOT shifted when pos points to codon 520
    canon_pos = 759807 + (520 - 1) * 3
    canon_var = normalize_variant(
        rules_var := __import__("tbscape.models", fromlist=["RawVariantInput"]).RawVariantInput(
            chrom="NC_000962.3", pos=canon_pos, gene="rpoB",
            input_notation="p.Gly520Arg", vaf=0.95, dp=50, ad_alt=47,
        ),
        rules,
    )
    assert rules_var.pos == canon_pos
    assert canon_var.who_hgvs == "p.Gly520Arg"
    assert "INPUT_LEGACY_ECOLI_NUMBERING" not in canon_var.warnings

    # Coding/upstream/rRNA indel position inference
    for gene, hgvs in (("katG", "c.126delG"), ("fabG1", "c.-15_-14insT"), ("rrs", "n.1401delA")):
        raw = __import__("tbscape.models", fromlist=["RawVariantInput"]).RawVariantInput(
            chrom="NC_000962.3", pos=None, gene=gene, who_hgvs=hgvs, vaf=0.95, dp=50, ad_alt=47,
        )
        nv = normalize_variant(raw, rules)
        assert nv.pos is not None
        assert "GENOMIC_POS_INFERRED_FROM_HGVS" in nv.warnings
