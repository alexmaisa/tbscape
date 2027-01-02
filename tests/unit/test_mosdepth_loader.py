"""Unit tests for the mosdepth summary and regions BED loader."""

from __future__ import annotations

from pathlib import Path

import pytest

from tbscape.engine import audit_sample_model
from tbscape.models import SampleAuditInput, SampleQCInput
from tbscape.mosdepth_loader import (
    attach_mosdepth_to_sample,
    parse_mosdepth_regions,
    parse_mosdepth_summary,
)
from tbscape.parsers import InputParseError


def test_parse_and_attach_mosdepth_outputs(tmp_path: Path) -> None:
    summary_dir = tmp_path / "summary"
    summary_dir.mkdir()
    (summary_dir / "SRR_MD.tabular").write_text(
        "chrom\tlength\tbases\tmean\tmin\tmax\n"
        "Chromosome\t4411532\t220576600\t50.00\t0\t120\n",
        encoding="utf-8",
    )
    (tmp_path / "SRR_MD.bed").write_text(
        "Chromosome\t2152888\t2157111\tkatG|Rv1908c\t2.00\n"
        "Chromosome\t758806\t764325\trpoB|Rv0667\t49.50\n",
        encoding="utf-8",
    )

    sample = SampleAuditInput(
        sample_id="SRR_MD",
        qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0),
    )
    with pytest.raises(InputParseError):
        attach_mosdepth_to_sample(sample, tmp_path)

    enriched = attach_mosdepth_to_sample(sample, tmp_path, allow_degraded_region_bed=True)
    assert enriched.degraded_region_bed is True
    assert enriched.execution_flags.get("allow_degraded_region_bed") is True
    assert enriched.qc.mean_depth == 50.0
    assert len(enriched.coverage_profiles) == 2

    audit = audit_sample_model(enriched)
    assert audit["deletion_audit_status"] == "DEGRADED_REGION_BED_PARTIAL_NOT_EVALUATED"
    assert audit["deletions"]["katG"]["classification"] == "COMPLETE_GENE_DELETION"
    assert audit["deletions"]["rpoB"]["classification"] == "NONE"

    # FAIL_QC sample blocks false deletion even when mosdepth mean looks high
    fail_sample = SampleAuditInput(
        sample_id="SRR_MD",
        qc=SampleQCInput(median_depth=5.0, breadth_10x_pct=40.0),
    )
    fail_enriched = attach_mosdepth_to_sample(
        fail_sample, tmp_path, allow_degraded_region_bed=True
    )
    fail_audit = audit_sample_model(fail_enriched)
    assert fail_audit["qc_status"] == "FAIL_QC"
    assert fail_audit["deletions"]["katG"]["classification"] == "NONE"


def test_mosdepth_loader_rejects_malformed_files(tmp_path: Path) -> None:
    empty_sum = tmp_path / "empty.tabular"
    empty_sum.write_text("chrom\tlength\tbases\tmean\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_mosdepth_summary(empty_sum)

    bad_bed = tmp_path / "bad.bed"
    bad_bed.write_text("Chromosome\t1\t2\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_mosdepth_regions(bad_bed, genome_median_depth=50.0)
