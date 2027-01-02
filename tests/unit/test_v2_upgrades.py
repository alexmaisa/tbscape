"""Unit tests for WP1.1 (VCF enrichment), WP1.2 (deletion confidence), and WP1.3 (co-occurrence)."""

from __future__ import annotations

import json
from pathlib import Path

from typer.testing import CliRunner

from tbscape.cli import app
from tbscape.coverage_auditor import audit_deletion_profile
from tbscape.engine import audit_sample_model
from tbscape.models import (
    CoverageProfileInput,
    RawVariantInput,
    SampleAuditInput,
    SampleQCInput,
)
from tbscape.mosdepth_loader import parse_mosdepth_per_base
from tbscape.rules_loader import load_rules_bundle
from tbscape.vcf_enricher import attach_vcf_quality_to_sample

runner = CliRunner()


def _write_sample_vcf(path: Path, extra_lines: list[str] | None = None) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
        # Canonical minor rpoB p.His445Tyr with low diploid QUAL (1.7e-12) but strong BQ/MQ/strand
        "Chromosome\t761139\t.\tC\tT\t1.75e-12\t.\t"
        "DP=85;AO=9;QA=315;SAF=4;SAR=5;MQM=60\tGT:DP:AD:AO:QA\t0/1:85:76,9:9:315",
        # Multi-allelic record where target ALT is index 1 (low MQM=10 -> should filter noise)
        "Chromosome\t7570\t.\tA\tC,G\t500\t.\t"
        "DP=100;AO=5,10;QA=150,320;SAF=2,4;SAR=3,6;MQM=60,10\tGT:DP:AD:AO:QA\t0/1:100:85,5,10:5,10:150,320",
        # Complex pos-only record (pos 761155 has CC->TT instead of C->T)
        "Chromosome\t761155\t.\tCC\tTT\t900\t.\t"
        "DP=60;AO=30;QA=1050;SAF=15;SAR=15;MQM=60\tGT:DP:AD:AO:QA\t1/1:60:30,30:30:1050",
    ]
    if extra_lines:
        lines.extend(extra_lines)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_companion_vcf_enrichment_preserves_low_qual_and_flags_complex(
    tmp_path: Path,
) -> None:
    rules = load_rules_bundle()
    vcf_path = tmp_path / "S1.vcf"
    _write_sample_vcf(vcf_path)

    sample = SampleAuditInput(
        sample_id="S1",
        qc=SampleQCInput(median_depth=80.0, breadth_10x_pct=99.0),
        variants=[
            RawVariantInput(
                chrom="NC_000962.3",
                pos=761139,
                ref="C",
                alt="T",
                gene="rpoB",
                who_hgvs="p.His445Tyr",
                vaf=0.106,
                dp=85,
                ad_alt=9,
                who_group=1,
                drugs=["rifampicin"],
            ),
            RawVariantInput(
                chrom="NC_000962.3",
                pos=7570,
                ref="A",
                alt="G",
                gene="gyrA",
                who_hgvs="p.Asp94Gly",
                vaf=0.10,
                dp=100,
                ad_alt=10,
                who_group=1,
                drugs=["fluoroquinolones"],
            ),
            RawVariantInput(
                chrom="NC_000962.3",
                pos=761155,
                ref="C",
                alt="T",
                gene="rpoB",
                who_hgvs="p.Ser450Leu",
                vaf=0.50,
                dp=60,
                ad_alt=30,
                who_group=1,
                drugs=["rifampicin"],
            ),
        ],
    )

    enriched = attach_vcf_quality_to_sample(sample, vcf_path, rules=rules)
    result = audit_sample_model(enriched, rules=rules)
    by_hgvs = {v["who_hgvs"]: v for v in result["variants"]}

    # Low diploid QUAL does NOT discard minor rpoB variant when BQ/MQ/strand pass
    h445y = by_hgvs["p.His445Tyr"]
    assert h445y["qual"] == 1.75e-12
    assert h445y["mean_bq"] == 35.0
    assert h445y["mean_mq"] == 60.0
    assert h445y["heteroresistance_tier"] == "MINOR_HETERORESISTANCE_WARNING"
    assert "QUALITY_UNVERIFIED_EXTERNAL_CALL" not in h445y["warnings"]

    # Multi-allelic alt_idx=1 with MQM=10 is filtered as noise
    d94g = by_hgvs["p.Asp94Gly"]
    assert d94g["mean_mq"] == 10.0
    assert d94g["heteroresistance_tier"] == "FILTERED_NOISE"

    # Pos-only complex record keeps missing fields None and emits warning
    s450l = by_hgvs["p.Ser450Leu"]
    assert s450l["qual"] is None
    assert s450l["mean_bq"] is None
    assert "VCF_COMPLEX_RECORD_UNMATCHED" in result["warnings"]


def test_oxidative_damage_sample_caution_burst(tmp_path: Path) -> None:
    rules = load_rules_bundle()
    burst = [
        f"Chromosome\t{1000 + i}\t.\tG\tT\t0.01\t.\tDP=50;AO=5;QA=175;SAF=2;SAR=3;MQM=60\t"
        f"GT:DP:AD:AO:QA\t0/1:50:45,5:5:175"
        for i in range(12)
    ]
    vcf_path = tmp_path / "OX.vcf"
    _write_sample_vcf(vcf_path, extra_lines=burst)
    sample = SampleAuditInput(
        sample_id="OX",
        qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0),
    )
    enriched = attach_vcf_quality_to_sample(sample, vcf_path, rules=rules)
    result = audit_sample_model(enriched, rules=rules)
    assert "OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION" in result["warnings"]


def test_cli_audit_and_batch_with_companion_vcf(tmp_path: Path) -> None:
    in_dir = tmp_path / "json_in"
    vcf_dir = tmp_path / "vcf_in"
    in_dir.mkdir()
    vcf_dir.mkdir()
    sample_json = {
        "id": "S_CLI",
        "qc": {"target_median_depth": 60.0, "pct_reads_mapped": 99.0},
        "dr_variants": [
            {
                "chrom": "NC_000962.3",
                "genome_pos": 761139,
                "ref": "C",
                "alt": "T",
                "gene_name": "rpoB",
                "change": "p.His445Tyr",
                "freq": 0.106,
                "depth": 85,
                "forward_reads": 4,
                "reverse_reads": 5,
                "drugs": [{"drug": "rifampicin", "confidence": "Assoc w R"}],
            }
        ],
    }
    in_file = in_dir / "S_CLI.json"
    in_file.write_text(json.dumps(sample_json), encoding="utf-8")
    _write_sample_vcf(vcf_dir / "S_CLI.vcf")

    out_json = tmp_path / "out.json"
    res = runner.invoke(
        app,
        [
            "audit",
            "-i",
            str(in_file),
            "-f",
            "tbprofiler",
            "--vcf",
            str(vcf_dir / "S_CLI.vcf"),
            "-o",
            str(out_json),
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(out_json.read_text(encoding="utf-8"))
    assert payload["variants"][0]["mean_bq"] == 35.0
    assert payload["variants"][0]["mean_mq"] == 60.0

    out_csv = tmp_path / "master.csv"
    res_batch = runner.invoke(
        app,
        [
            "batch",
            "--input-dir",
            str(in_dir),
            "-f",
            "tbprofiler",
            "--vcf-dir",
            str(vcf_dir),
            "--output-csv",
            str(out_csv),
        ],
    )
    assert res_batch.exit_code == 0, res_batch.output
    assert out_csv.is_file()


def test_deletion_confidence_classification_and_probe_overlap(tmp_path: Path) -> None:
    rules = load_rules_bundle()

    # Intact flanks -> HIGH_CONFIDENCE
    call_hi = audit_deletion_profile(
        CoverageProfileInput(
            gene="katG",
            cds_bases_below_0_15_ratio_pct=100.0,
            flank_upstream_ratio=0.95,
            flank_downstream_ratio=0.92,
        ),
        qc_status="PASS",
        genome_median_depth=50.0,
        rules=rules,
    )
    assert call_hi.confidence == "HIGH_CONFIDENCE"

    # Region BED with no flank data -> MODERATE_CONFIDENCE + REGION_MEAN_NO_FLANK_DATA
    call_reg = audit_deletion_profile(
        CoverageProfileInput(gene="katG", cds_bases_below_0_15_ratio_pct=85.0),
        qc_status="PASS",
        genome_median_depth=50.0,
        rules=rules,
    )
    assert call_reg.confidence == "MODERATE_CONFIDENCE"
    assert "REGION_MEAN_NO_FLANK_DATA" in call_reg.note

    # Unmasked per-base deletion with both flanks < 0.15 -> MULTI_KB_DELETION_SPANNING_FLANKS
    call_span = audit_deletion_profile(
        CoverageProfileInput(
            gene="katG",
            cds_bases_below_0_15_ratio_pct=100.0,
            flank_upstream_ratio=0.0,
            flank_downstream_ratio=0.0,
        ),
        qc_status="PASS",
        genome_median_depth=50.0,
        rules=rules,
    )
    assert call_span.confidence == "MODERATE_CONFIDENCE"
    assert "MULTI_KB_DELETION_SPANNING_FLANKS" in call_span.note

    # Intermediate flank ratio (0.30) -> CHECK_LOW_MAPPABILITY
    call_low = audit_deletion_profile(
        CoverageProfileInput(
            gene="katG",
            cds_bases_below_0_15_ratio_pct=100.0,
            flank_upstream_ratio=0.30,
            flank_downstream_ratio=0.90,
        ),
        qc_status="PASS",
        genome_median_depth=50.0,
        rules=rules,
    )
    assert call_low.confidence == "CHECK_LOW_MAPPABILITY"

    # parse_mosdepth_per_base sets overlaps_probe_window and skips non-MTBC contigs
    pb = tmp_path / "pb.bed"
    katg = rules.loci["katG"]
    pb.write_text(
        f"plasmidX\t0\t5000\t100\n"
        f"Chromosome\t{katg['start'] - 1}\t{katg['end']}\t0\n",
        encoding="utf-8",
    )
    profiles = parse_mosdepth_per_base(pb, rules=rules, genome_median_depth=50.0)
    by_gene = {p.gene: p for p in profiles}
    assert by_gene["katG"].overlaps_probe_window is True
    assert by_gene["ethA"].overlaps_probe_window is False


def test_cooccurring_katg_deletion_and_inha_promoter_snp() -> None:
    rules = load_rules_bundle()
    sample = SampleAuditInput(
        sample_id="COOCCUR",
        qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0),
        variants=[
            RawVariantInput(
                chrom="NC_000962.3",
                pos=1673425,
                ref="C",
                alt="T",
                gene="fabG1",
                input_notation="c.-15C>T",
                consequence="promoter",
                vaf=0.95,
                dp=60,
                ad_alt=57,
                who_group=1,
                drugs=["isoniazid", "ethionamide"],
            )
        ],
        coverage_profiles=[
            CoverageProfileInput(
                gene="katG",
                cds_bases_below_0_15_ratio_pct=100.0,
                flank_upstream_ratio=0.90,
                flank_downstream_ratio=0.90,
            )
        ],
    )
    result = audit_sample_model(sample, rules=rules)
    assert result["diagnostics"]["xpert_mtb_xdr"]["isoniazid"] == "CONCORDANT_DETECTED"
    assert "CO_OCCURRING_SECONDARY_ESCAPE_VARIANT" in result["warnings"]
    assert result["deletions"]["katG"]["classification"] == "COMPLETE_GENE_DELETION"
