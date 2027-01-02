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


def test_all_yaml_rule_mutations_match_h37rv_reference_sequence() -> None:
    """Guard against wrong-reference-allele dead rules across all YAML rule files (G-01)."""
    import re

    from tbscape.normalizer import _AA1_TO_AA3, _CODON_AA1

    seqs: dict[str, dict[str, Any]] = json.loads(
        (RULES_DIR / "mtb_loci_seqs.json").read_text(encoding="utf-8")
    )
    comp_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
    prot_re = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|fs|=)$")
    up_re = re.compile(r"^c\.-(\d+)([ACGT])>([ACGT])$")

    def _assert_mut(gene: str, notation: str, ctx: str) -> None:
        assert gene in seqs, f"{ctx}: unknown gene {gene}"
        rec = seqs[gene]
        pm = prot_re.match(notation)
        if pm:
            ref_aa, cod_s, _ = pm.groups()
            cod = int(cod_s)
            cds = str(rec["cds_seq_oriented"])
            assert cod * 3 <= len(cds), f"{ctx}: {gene} {notation} codon out of range"
            actual_aa1 = _CODON_AA1[cds[(cod - 1) * 3 : cod * 3]]
            assert _AA1_TO_AA3[actual_aa1] == ref_aa, (
                f"{ctx}: {gene} {notation} ref mismatch (H37Rv={_AA1_TO_AA3[actual_aa1]})"
            )
            return
        um = up_re.match(notation)
        if um:
            dist, ref_b, _ = um.groups()
            d = int(dist)
            ws = int(rec["window_start_1based"])
            wseq = str(rec["window_seq_plus"])
            if rec["strand"] == "+":
                pos = int(rec["cds_start_1based"]) - d
                actual_b = wseq[pos - ws]
            else:
                pos = int(rec["cds_end_1based"]) + d
                actual_b = comp_map[wseq[pos - ws]]
            assert actual_b == ref_b, (
                f"{ctx}: {gene} {notation} ref mismatch (H37Rv={actual_b} at {pos})"
            )

    comp = _load_yaml("compensatory_loci.yaml")["tier1_confirmed_mutations"]
    for gene, muts in comp.items():
        for m in muts:
            _assert_mut(gene, str(m), "compensatory_loci.yaml")

    excl_doc = _load_yaml("neutral_exclusions.yaml")
    for section in ("excluded_neutral_markers", "probe_neutral_lineage_markers"):
        for gene, items in excl_doc[section].items():
            for item in items:
                _assert_mut(gene, str(item["variant"]), f"neutral_exclusions.{section}")

    who = _load_yaml("who_expert_rules.yaml")
    for m in who["borderline_rpob_mutations"]:
        _assert_mut("rpoB", str(m), "who_expert_rules.borderline_rpob_mutations")
    for tier_key, gene_map in who["moxifloxacin_mic_stratification"].items():
        for gene, muts in gene_map.items():
            for m in muts:
                _assert_mut(gene, str(m), f"moxifloxacin_mic_stratification.{tier_key}")

    aliases = _load_yaml("nomenclature_aliases.yaml")
    for key, gene in (("rpob_numbering", "rpoB"), ("gyrb_numbering", "gyrB")):
        for _leg, canon in aliases[key]["known_aliases"].items():
            _assert_mut(gene, str(canon), f"nomenclature_aliases.{key}")
    diag = _load_yaml("diagnostic_panels.yaml")["assays"]
    for gene, muts in diag["xpert_mtb_rif_ultra"]["tm_excluded_silent_variants"].items():
        for m in muts:
            _assert_mut(gene, str(m), "diagnostic_panels.ultra_tm_excluded")
    for target in diag["xpert_mtb_xdr"]["targets"]:
        for _drug, muts in target.get("allele_specific_drugs", {}).items():
            for m in muts:
                _assert_mut(str(target["gene"]), str(m), f"diagnostic_panels.{target['id']}")
