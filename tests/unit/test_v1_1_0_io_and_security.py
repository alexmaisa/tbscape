"""Regression tests for TBScape v1.1.0 coverage, parser, security, and script fixes."""

from __future__ import annotations

import gzip
import importlib.util
import json
import shutil
import sys
from pathlib import Path
from typing import Any

import pytest
from typer.testing import CliRunner

from tbscape.cli import app
from tbscape.coverage_auditor import compute_masked_median_depth, summarize_per_base_depths
from tbscape.models import SampleAuditInput, SampleQCInput
from tbscape.mosdepth_loader import attach_mosdepth_to_sample, parse_mosdepth_per_base
from tbscape.parsers import InputParseError, parse_snp_dists_matrix, parse_vcf_file
from tbscape.rules_loader import (
    DEFAULT_RULES_DIR,
    RulesVerificationError,
    load_rules_bundle,
    sha256_file,
)
from tbscape.security import (
    read_text_bounded,
    sanitize_csv_cell,
    sanitize_filename_stem,
    validate_sample_id,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
runner = CliRunner()


def _load(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def test_coverage_contig_filter_tail_window_regions_gz_and_probe_scope(tmp_path: Path) -> None:
    rules = load_rules_bundle()
    # Non-MTBC contig ignored in compute_masked_median_depth
    pb = tmp_path / "PB.per-base.bed.gz"
    katg = rules.loci["katG"]
    s0, e1 = int(katg["start"]) - 1, int(katg["end"])
    with gzip.open(pb, "wt", encoding="utf-8") as fh:
        fh.write("plasmidX\t0\t50000\t9999\n")
        fh.write(f"NC_000962.3\t{s0}\t{s0 + 300}\t0\n")  # partial del sparing codons 311-319
        fh.write(f"NC_000962.3\t{s0 + 300}\t{e1}\t50\n")
    assert compute_masked_median_depth(pb, rules.mask_intervals) == 50.0

    profs = parse_mosdepth_per_base(pb, rules=rules, genome_median_depth=50.0)
    katg_prof = next(p for p in profs if p.gene == "katG")
    assert katg_prof.overlaps_probe_window is False

    # 3'-tail window caught on ddn length (456 bp; (456 - 50) % 10 != 0)
    tail_depths = [50.0] * 400 + [0.0] * 56
    tail_prof = summarize_per_base_depths("ddn", tail_depths, 50.0, rules)
    assert tail_prof.longest_low_depth_block_bp is not None
    assert tail_prof.longest_low_depth_block_bp >= 50

    # regions.bed.gz supported and emits PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED
    reg_dir = tmp_path / "md"
    reg_dir.mkdir()
    reg_gz = reg_dir / "REG1.regions.bed.gz"
    with gzip.open(reg_gz, "wt", encoding="utf-8") as fh:
        fh.write("plasmidX\t0\t1000\tfoo\t0.0\n")
        fh.write(f"NC_000962.3\t{s0}\t{e1}\tkatG|Rv1908c\t50.0\n")
    sample = SampleAuditInput(
        sample_id="REG1", qc=SampleQCInput(median_depth=50.0, breadth_10x_pct=99.0)
    )
    with pytest.raises(InputParseError):
        attach_mosdepth_to_sample(sample, reg_dir, rules=rules)
    attached = attach_mosdepth_to_sample(
        sample, reg_dir, rules=rules, allow_degraded_region_bed=True
    )
    assert len(attached.coverage_profiles) == 1
    assert "PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED" in attached.sample_warnings


def test_multiallelic_vcf_gz_na_vaf_and_snp_dists_validation(tmp_path: Path) -> None:
    vcf_gz = tmp_path / "MV1.vcf.gz"
    with gzip.open(vcf_gz, "wt", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write(
            "NC_000962.3\t761155\t.\tC\tT,G\t99\tPASS\t"
            "GENE=rpoB;HGVS=p.Ser450Leu;DP=100;AD_ALT=80,10;WHO_GROUP=1\n"
        )
    parsed = parse_vcf_file(vcf_gz)
    assert parsed.sample_id == "MV1"
    assert [v.alt for v in parsed.variants] == ["T", "G"]
    assert [v.ad_alt for v in parsed.variants] == [80, 10]

    # Hidden VCF stem rejected
    bad_vcf = tmp_path / "..evil.vcf"
    bad_vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_vcf_file(bad_vcf)

    # Percentage VAF rejected; NaN JSON rejected
    pct_json = tmp_path / "pct.json"
    pct_json.write_text(
        json.dumps(
            {
                "id": "PCT1",
                "qc": {"genome_median_depth": 50.0, "breadth_10x_pct": 99.0},
                "dr_variants": [{"gene_name": "rpoB", "freq": 95.0}],
            }
        ),
        encoding="utf-8",
    )
    res_pct = runner.invoke(app, ["audit", "-i", str(pct_json), "-f", "tbprofiler"])
    assert res_pct.exit_code == 4

    nan_json = tmp_path / "nan.json"
    nan_json.write_text('{"sample_id": "N1", "qc": {"median_depth": NaN}}', encoding="utf-8")
    res_nan = runner.invoke(app, ["audit", "-i", str(nan_json)])
    assert res_nan.exit_code == 4

    # Negative SNP distance rejected
    neg_tsv = tmp_path / "neg.tsv"
    neg_tsv.write_text("id\tA\tB\nA\t0\t-1\nB\t-1\t0\n", encoding="utf-8")
    with pytest.raises(InputParseError):
        parse_snp_dists_matrix(neg_tsv)


def test_who_v3_catalogue_selection_and_xdr_lod_cli(tmp_path: Path) -> None:
    rules_copy = tmp_path / "rules"
    shutil.copytree(DEFAULT_RULES_DIR, rules_copy)
    cat_v3 = rules_copy / "who_catalogue_v3.tsv.gz"
    with gzip.open(cat_v3, "wt", encoding="utf-8") as fh:
        fh.write("gene\tvariant\tdrug\tfinal_confidence_grading\n")
        fh.write("eis\tc.-10G>A\tkanamycin\t1) Assoc w R\n")
        fh.write("eis\tc.-10G>A\tamikacin\t5) Not assoc w R\n")
    manifest_path = rules_copy / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["files_sha256"]["who_catalogue_v3.tsv.gz"] = sha256_file(cat_v3)
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    bundle = load_rules_bundle(rules_copy)
    assert bundle.who_catalogue_per_drug[("eis", "c.-10G>A")] == {
        "amikacin": 5,
        "kanamycin": 1,
    }

    # --xdr-lod validation & override
    sample_file = tmp_path / "s.json"
    sample_file.write_text(
        json.dumps(
            {
                "sample_id": "XDR_LOD",
                "qc": {"median_depth": 80.0, "breadth_10x_pct": 99.0},
                "variants": [
                    {
                        "chrom": "NC_000962.3", "pos": 7581, "gene": "gyrA",
                        "who_hgvs": "p.Asp94Gly", "vaf": 0.25, "dp": 80, "ad_alt": 20,
                        "who_group": 1,
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    bad_lod = runner.invoke(app, ["audit", "-i", str(sample_file), "--xdr-lod", "1.5"])
    assert bad_lod.exit_code == 2
    ok_lod = runner.invoke(app, ["audit", "-i", str(sample_file), "--xdr-lod", "0.35"])
    assert ok_lod.exit_code == 0
    assert json.loads(ok_lod.stdout)["diagnostics"]["xpert_mtb_xdr"]["fluoroquinolones"] == (
        "ESCAPE_LOW_VAF_HETERORESISTANCE"
    )


def test_security_control_chars_bounded_read_csv_ws_rules_symlink_and_comparators(
    tmp_path: Path,
) -> None:
    for bad_id in ("bad\nid", "bad\x1b[31m", "x" * 201):
        with pytest.raises(ValueError):
            validate_sample_id(bad_id)

    assert sanitize_csv_cell(" =CMD|calc") == "' =CMD|calc"
    assert sanitize_csv_cell("  +1+1") == "'  +1+1"
    assert sanitize_csv_cell(" -5") == " -5"
    assert sanitize_filename_stem("ERR1.vcf.gz") == "ERR1"

    big = tmp_path / "big.txt"
    big.write_bytes(b"a" * 32)
    with pytest.raises(ValueError):
        read_text_bounded(big, max_bytes=16)

    # Escaping symlink rejected by rules_loader
    outside = tmp_path / "outside.yaml"
    outside.write_text("a: 1\n", encoding="utf-8")
    rules_bad = tmp_path / "rules_bad"
    shutil.copytree(DEFAULT_RULES_DIR, rules_bad)
    (rules_bad / "thresholds.yaml").unlink()
    (rules_bad / "thresholds.yaml").symlink_to(outside)
    with pytest.raises(RulesVerificationError):
        load_rules_bundle(rules_bad)

    # compare_pdst does not infer BDQ=0 when non-WT bpalm_gene_variant present
    pdst = _load("cmp_pdst_v11", REPO_ROOT / "scripts" / "compare_pdst.py")
    assert pdst._parse_tbscape_drug_call(
        {"bdq_epistasis_status": "NO_RV0678_RESISTANCE", "bpalm_gene_variant": "pepQ:p.Ala1Val"},
        "bedaquiline",
    )[0] is None

    # compare_mtbgt does not classify "negative" (susceptible) as escape
    mtbgt = _load("cmp_mtbgt_v11", REPO_ROOT / "scripts" / "compare_mtbgt.py")
    out = mtbgt.compare_with_mtbgt(
        [{"accession_id": "E1", "discordance_summary": "CONCORDANT_ALL"}],
        [{"sample_id": "E1", "xpert_ultra_call": "negative"}],
    )
    assert out["rpob_ultra_escape_parity_count"] == 1

    # HTTPS-only redirect handler blocks http:// downgrade
    refseq = _load("refseq_v11", REPO_ROOT / "scripts" / "_refseq_specs.py")
    handler = refseq._HttpsOnlyRedirectHandler()
    with pytest.raises(ValueError):
        handler.redirect_request(None, None, 302, "Found", {}, "http://example.com/a.gz")


def test_streamlit_v110_caps_and_deduplication() -> None:
    pytest.importorskip("streamlit")
    st_app = _load("st_app_v11", REPO_ROOT / "app" / "streamlit_app.py")
    assert st_app.MAX_TOTAL_UPLOAD_BYTES == 250 * 1024 * 1024
    assert st_app._safe_suffix("sample.vcf.gz") == ".vcf.gz"
    seen: set[str] = set()
    assert st_app._deduplicate_sample_id("ERR1", seen) == "ERR1"
    assert st_app._deduplicate_sample_id("ERR1", seen) == "ERR1_2"
