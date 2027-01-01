"""Integrity tests for the checksum-locked H37Rv rule bundle in rules/."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
RULES_DIR = REPO_ROOT / "rules"


def _load_yaml(name: str) -> dict[str, Any]:
    data = yaml.safe_load((RULES_DIR / name).read_text(encoding="utf-8"))
    assert isinstance(data, dict)
    return data


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_manifest_sha256_matches_all_rule_files() -> None:
    manifest = json.loads((RULES_DIR / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["reference_accession"] == "NC_000962.3"

    expected_files: dict[str, str] = manifest["files_sha256"]
    actual_files = {
        path.name for path in RULES_DIR.iterdir() if path.is_file() and path.name != "manifest.json"
    }
    assert actual_files == set(expected_files), "Unmanifested or missing file in rules/"

    for filename, expected_hash in sorted(expected_files.items()):
        assert _sha256_file(RULES_DIR / filename) == expected_hash, f"Hash mismatch: {filename}"


def test_core_loci_consistent_across_yaml_bed_and_seqs() -> None:
    loci_doc = _load_yaml("mtb_loci_h37rv.yaml")
    assert loci_doc["reference_accession"] == "NC_000962.3"
    assert loci_doc["genome_length_bp"] == 4_411_532

    loci: dict[str, dict[str, Any]] = loci_doc["loci"]
    seqs: dict[str, dict[str, Any]] = json.loads(
        (RULES_DIR / "mtb_loci_seqs.json").read_text(encoding="utf-8")
    )
    bed_lines = (RULES_DIR / "mtb_loci_h37rv.bed").read_text(encoding="utf-8").strip().splitlines()

    assert len(loci) == 29
    assert set(loci) == set(seqs)
    assert len(bed_lines) == len(loci)

    for gene, entry in loci.items():
        seq_entry = seqs[gene]
        assert entry["chrom"] == "NC_000962.3"
        assert entry["start"] == seq_entry["cds_start_1based"]
        assert entry["end"] == seq_entry["cds_end_1based"]
        assert entry["strand"] == seq_entry["strand"]
        assert len(seq_entry["cds_seq_oriented"]) == entry["length_bp"]


def test_mask_regions_exclude_repeats_without_masking_pepq() -> None:
    mask_lines = (
        (RULES_DIR / "mask_regions_h37rv.bed").read_text(encoding="utf-8").strip().splitlines()
    )
    assert len(mask_lines) >= 250

    loci = _load_yaml("mtb_loci_h37rv.yaml")["loci"]
    pepq = loci["pepQ"]
    labels: list[str] = []
    for line in mask_lines:
        chrom, start_s, end_s, label = line.split("\t")
        assert chrom == "NC_000962.3"
        start_1based = int(start_s) + 1
        end_1based = int(end_s)
        assert start_1based <= end_1based
        labels.append(label)
        assert end_1based < pepq["start"] or start_1based > pepq["end"], (
            f"pepQ overlapped by mask entry {label}"
        )

    assert not any(label.lower().startswith("pep") for label in labels)


def test_diagnostic_panels_genomic_windows_and_distinct_inha_targets() -> None:
    diag = _load_yaml("diagnostic_panels.yaml")
    assays = diag["assays"]

    classic_rrdr = assays["xpert_mtb_rif_classic"]["targets"][0]
    assert classic_rrdr["genomic_end_1based"] - classic_rrdr["genomic_start_1based"] + 1 == 81

    xdr_targets = {t["id"]: t for t in assays["xpert_mtb_xdr"]["targets"]}
    assert len(xdr_targets) == 8
    # inhA_promoter (inhA c.-777) and fabG1_cds (inhA c.-154) must never overlap
    p_target = xdr_targets["inhA_promoter"]
    c_target = xdr_targets["fabG1_cds"]
    assert p_target["genomic_end_1based"] < c_target["genomic_start_1based"]


def test_nomenclature_contract_separates_fabg1_inha_mutations() -> None:
    aliases = _load_yaml("nomenclature_aliases.yaml")
    entries = aliases["fabg1_inha_distinct_mutations"]
    assert len(entries) == 2

    by_hgvs = {item["canonical_hgvs"]: item for item in entries}
    assert set(by_hgvs) == {"c.-777C>T", "c.-154G>A"}
    assert by_hgvs["c.-777C>T"]["xpert_xdr_target"] == "inhA_promoter"
    assert by_hgvs["c.-154G>A"]["xpert_xdr_target"] == "fabG1_cds"


def test_who_expert_rules_never_apply_lof_to_essential_genes() -> None:
    rules = _load_yaml("who_expert_rules.yaml")
    lof_genes = set(rules["tier1_lof_genes"])
    essential_genes = set(rules["essential_or_non_lof_genes"])
    assert lof_genes.isdisjoint(essential_genes)
    assert "rpoB" in essential_genes
    assert "atpE" in essential_genes
    assert "Rv0678" in lof_genes
    assert "ethA" in lof_genes


def test_compensatory_and_neutral_lists_are_disjoint() -> None:
    comp = _load_yaml("compensatory_loci.yaml")["tier1_confirmed_mutations"]
    excl = _load_yaml("neutral_exclusions.yaml")["excluded_neutral_markers"]
    for gene in ("rpoA", "rpoC", "ahpC"):
        comp_set = set(comp.get(gene, []))
        excl_set = {item["variant"] for item in excl.get(gene, [])}
        assert comp_set.isdisjoint(excl_set), f"Overlap between Tier 1 and neutral list in {gene}"
