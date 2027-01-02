"""Checksum-locked loader for the external TBScape biological rules bundle."""

from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from tbscape.security import (
    MAX_GZIP_DECOMPRESSED_BYTES,
    MAX_TEXT_BYTES,
    iter_lines_bounded,
    read_text_bounded,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
_PACKAGED_RULES_DIR = Path(__file__).resolve().parent / "_rules"


def resolve_default_rules_dir() -> Path:
    """Resolve rules directory from a source checkout or an installed wheel."""
    source_rules = REPO_ROOT / "rules"
    if (source_rules / "manifest.json").is_file():
        return source_rules
    if (_PACKAGED_RULES_DIR / "manifest.json").is_file():
        return _PACKAGED_RULES_DIR
    return source_rules


DEFAULT_RULES_DIR = resolve_default_rules_dir()


class RulesVerificationError(RuntimeError):
    """Raised when rules/manifest.json verification fails (CLI exit code 3)."""


def sha256_file(path: Path) -> str:
    """Return the lowercase hexadecimal SHA-256 digest of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class RulesBundle:
    """Verified, immutable in-memory view of the TBScape rules bundle."""

    rules_dir: Path
    bundle_version: str
    reference_accession: str
    manifest_sha256: str
    loci_doc: dict[str, Any]
    diagnostic_panels: dict[str, Any]
    who_expert_rules: dict[str, Any]
    nomenclature_aliases: dict[str, Any]
    compensatory_loci: dict[str, Any]
    neutral_exclusions: dict[str, Any]
    thresholds: dict[str, Any]
    loci_seqs: dict[str, Any]
    mask_intervals: list[tuple[int, int, str]]
    who_catalogue: dict[tuple[str, str], tuple[int, list[str]]] = field(default_factory=dict)
    who_catalogue_per_drug: dict[tuple[str, str], dict[str, int]] = field(default_factory=dict)

    @property
    def loci(self) -> dict[str, dict[str, Any]]:
        result: dict[str, dict[str, Any]] = self.loci_doc["loci"]
        return result

    @property
    def short_sha256(self) -> str:
        return self.manifest_sha256[:12]


def _read_yaml(path: Path) -> dict[str, Any]:
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
        data = yaml.safe_load(raw_text)
    except (OSError, UnicodeDecodeError, ValueError, yaml.YAMLError) as exc:
        raise RulesVerificationError(f"Unreadable YAML rule file {path.name}: {exc}") from exc
    if not isinstance(data, dict):
        raise RulesVerificationError(f"Expected YAML mapping in {path.name}")
    return data


def _read_bed_intervals(path: Path) -> list[tuple[int, int, str]]:
    intervals: list[tuple[int, int, str]] = []
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise RulesVerificationError(f"Unreadable BED rule file {path.name}: {exc}") from exc
    for raw_line in raw_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 4:
            raise RulesVerificationError(f"Malformed BED line in {path.name}: {line}")
        try:
            start_1 = int(parts[1]) + 1
            end_1 = int(parts[2])
        except ValueError as exc:
            raise RulesVerificationError(f"Invalid coordinates in {path.name}: {line}") from exc
        intervals.append((start_1, end_1, parts[3]))
    return intervals


def _ensure_within_rules_dir(resolved_base: Path, target: Path) -> Path:
    try:
        resolved_target = target.resolve(strict=True)
    except OSError as exc:
        raise RulesVerificationError(f"Unresolvable rule file {target.name}: {exc}") from exc
    if not resolved_target.is_relative_to(resolved_base):
        raise RulesVerificationError(f"Rule file symlink escapes rules directory: {target.name}")
    return resolved_target


def verify_rules_manifest(rules_dir: Path = DEFAULT_RULES_DIR) -> tuple[dict[str, Any], str]:
    """Verify every file in rules_dir against manifest.json SHA-256 checksums."""
    try:
        resolved_base = rules_dir.resolve(strict=True)
    except OSError as exc:
        raise RulesVerificationError(f"Invalid rules directory {rules_dir}: {exc}") from exc

    manifest_path = rules_dir / "manifest.json"
    if not manifest_path.is_file():
        raise RulesVerificationError(f"Missing rules manifest: {manifest_path}")
    manifest_resolved = _ensure_within_rules_dir(resolved_base, manifest_path)

    try:
        manifest_text = read_text_bounded(manifest_resolved, max_bytes=MAX_TEXT_BYTES)
        manifest = json.loads(manifest_text)
    except (OSError, UnicodeDecodeError, ValueError, json.JSONDecodeError) as exc:
        raise RulesVerificationError(f"Invalid JSON in manifest.json: {exc}") from exc

    if not isinstance(manifest, dict) or "files_sha256" not in manifest:
        raise RulesVerificationError("manifest.json missing required 'files_sha256' mapping")
    if "reference_accession" not in manifest:
        raise RulesVerificationError("manifest.json missing required 'reference_accession'")

    expected = manifest["files_sha256"]
    if not isinstance(expected, dict) or not all(
        isinstance(k, str) and isinstance(v, str) for k, v in expected.items()
    ):
        raise RulesVerificationError("manifest.json 'files_sha256' must be a string mapping")

    try:
        actual_files = {
            path.name
            for path in rules_dir.iterdir()
            if (path.is_file() or path.is_symlink()) and path.name != "manifest.json"
        }
    except OSError as exc:
        raise RulesVerificationError(f"Cannot list rules directory {rules_dir}: {exc}") from exc

    missing = sorted(set(expected) - actual_files)
    extra = sorted(actual_files - set(expected))
    if missing:
        raise RulesVerificationError(f"Missing rule files listed in manifest: {missing}")
    if extra:
        raise RulesVerificationError(f"Unmanifested files detected in rules directory: {extra}")

    for filename, expected_digest in sorted(expected.items()):
        target_resolved = _ensure_within_rules_dir(resolved_base, rules_dir / filename)
        actual_digest = sha256_file(target_resolved)
        if actual_digest != expected_digest:
            raise RulesVerificationError(
                f"SHA-256 mismatch for {filename}: expected {expected_digest}, got {actual_digest}"
            )

    return manifest, sha256_file(manifest_resolved)


_CONFIDENCE_TO_GROUP: dict[str, int] = {
    "assoc w r": 1,
    "assoc w r - interim": 2,
    "uncertain significance": 3,
    "not assoc w r - interim": 4,
    "not assoc w r": 5,
}
_CATALOGUE_CANDIDATES = (
    "who_catalogue_v3.tsv.gz",
    "who_catalogue.tsv.gz",
    "who_catalogue_v2.tsv.gz",
)
_DRUG_ALIASES_CAT: dict[str, str] = {
    "lfx": "levofloxacin",
    "mfx": "moxifloxacin",
    "ofx": "ofloxacin",
    "cip": "ciprofloxacin",
    "fq": "fluoroquinolones",
    "fluoroquinolone": "fluoroquinolones",
}


def _validate_bundle_schema(
    thresholds: dict[str, Any],
    who_expert_rules: dict[str, Any],
    diagnostic_panels: dict[str, Any],
) -> None:
    """Ensure required v1.2.0 schema keys exist; fail cleanly with exit code 3 otherwise."""
    req_het = (
        "fixed_major_min_mean_bq",
        "fixed_major_min_mean_mq",
        "major_require_bidirectional_min_ad",
        "fixed_extreme_strand_bias_min_ad",
        "minor_require_complete_read_metrics",
    )
    het = thresholds.get("heteroresistance")
    if not isinstance(het, dict) or any(k not in het for k in req_het):
        raise RulesVerificationError(
            "thresholds.yaml missing required v1.2.0 heteroresistance keys"
        )
    req_epi = (
        "rv0678_mmpl5_fixed_lof_min_vaf",
        "rv0678_mmpl5_min_wilson_lower_95",
        "rv0678_mmpl5_vaf_tolerance",
        "rv0678_mmpl5_max_vaf_ad_dp_drift",
    )
    epi = thresholds.get("epistasis")
    if not isinstance(epi, dict) or any(k not in epi for k in req_epi):
        raise RulesVerificationError("thresholds.yaml missing required v1.2.0 epistasis keys")
    req_del = ("mask_overlap_max_fraction", "min_unmasked_bed_coverage_fraction")
    del_cfg = thresholds.get("deletion_audit")
    if not isinstance(del_cfg, dict) or any(k not in del_cfg for k in req_del):
        raise RulesVerificationError(
            "thresholds.yaml missing required v1.2.0 deletion_audit keys"
        )
    req_who = (
        "moxifloxacin_mic_stratification",
        "inh_high_level_genes",
        "inh_low_level_genes",
        "nitroimidazole_asymmetric_caveat_genes",
        "low_genotypic_sensitivity_drugs",
    )
    if any(k not in who_expert_rules for k in req_who):
        raise RulesVerificationError(
            "who_expert_rules.yaml missing required v1.2.0 stratification keys"
        )
    assays = diagnostic_panels.get("assays")
    if not isinstance(assays, dict) or "xpert_mtb_rif_ultra" not in assays:
        raise RulesVerificationError("diagnostic_panels.yaml missing required assay definitions")


def _select_who_catalogue_path(rules_dir: Path) -> Path | None:
    """Return strictly one manifested WHO catalogue file in v3 > generic > v2 order."""
    for name in _CATALOGUE_CANDIDATES:
        candidate = rules_dir / name
        if candidate.is_file():
            return candidate
    return None


def _parse_catalogue_group(raw_group: str) -> int | None:
    if raw_group.isdigit():
        val = int(raw_group)
        return val if 1 <= val <= 5 else None
    low = raw_group.lower()
    if low.startswith(("1", "2", "3", "4", "5")) and (
        len(low) == 1 or low[1] in (" ", ")", ".", ":")
    ):
        return int(low[0])
    return _CONFIDENCE_TO_GROUP.get(low)


def _load_optional_who_catalogue(
    path: Path | None,
) -> tuple[dict[tuple[str, str], tuple[int, list[str]]], dict[tuple[str, str], dict[str, int]]]:
    """Load strictly one optional WHO v3/v2 TSV.gz preserving per-drug WHO grades."""
    if path is None or not path.is_file():
        return {}, {}
    per_drug: dict[tuple[str, str], dict[str, int]] = {}
    try:
        reader = csv.DictReader(
            iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES),
            delimiter="\t",
        )
        for row in reader:
            norm = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
            gene = norm.get("gene") or norm.get("gene_name") or ""
            variant = (
                norm.get("variant") or norm.get("mutation") or norm.get("hgvs_change") or ""
            )
            raw_drug = (norm.get("drug") or norm.get("antibiotic") or "").lower()
            drug = _DRUG_ALIASES_CAT.get(raw_drug, raw_drug)
            raw_group = (
                norm.get("who_group")
                or norm.get("group")
                or norm.get("final_conf_grading")
                or norm.get("final_confidence_grading")
                or norm.get("confidence")
                or ""
            )
            if not gene or not variant:
                continue
            group = _parse_catalogue_group(raw_group)
            if group is None:
                continue
            key = (gene, variant)
            drug_map = per_drug.setdefault(key, {})
            if drug:
                prev = drug_map.get(drug)
                drug_map[drug] = group if prev is None else min(prev, group)
            else:
                prev_all = drug_map.get("")
                drug_map[""] = group if prev_all is None else min(prev_all, group)
    except (OSError, ValueError, csv.Error) as exc:
        raise RulesVerificationError(f"Unreadable WHO catalogue {path.name}: {exc}") from exc

    summary: dict[tuple[str, str], tuple[int, list[str]]] = {}
    clean_per_drug: dict[tuple[str, str], dict[str, int]] = {}
    for key, drug_map in per_drug.items():
        min_group = min(drug_map.values())
        drugs = sorted(d for d in drug_map if d)
        summary[key] = (min_group, drugs)
        clean_map = {d: grp for d, grp in sorted(drug_map.items()) if d}
        if clean_map:
            clean_per_drug[key] = clean_map
    return summary, clean_per_drug


def load_rules_bundle(rules_dir: Path = DEFAULT_RULES_DIR) -> RulesBundle:
    """Validate SHA-256 integrity and load all TBScape biological rule files."""
    manifest, manifest_sha = verify_rules_manifest(rules_dir)
    try:
        loci_seqs_text = read_text_bounded(
            rules_dir / "mtb_loci_seqs.json", max_bytes=MAX_TEXT_BYTES
        )
        loci_seqs = json.loads(loci_seqs_text)
    except (OSError, UnicodeDecodeError, ValueError, json.JSONDecodeError) as exc:
        raise RulesVerificationError(f"Unreadable mtb_loci_seqs.json: {exc}") from exc
    if not isinstance(loci_seqs, dict):
        raise RulesVerificationError("Expected JSON object in mtb_loci_seqs.json")

    thresholds = _read_yaml(rules_dir / "thresholds.yaml")
    who_expert_rules = _read_yaml(rules_dir / "who_expert_rules.yaml")
    diagnostic_panels = _read_yaml(rules_dir / "diagnostic_panels.yaml")
    _validate_bundle_schema(thresholds, who_expert_rules, diagnostic_panels)
    who_cat, who_per_drug = _load_optional_who_catalogue(_select_who_catalogue_path(rules_dir))
    return RulesBundle(
        rules_dir=rules_dir,
        bundle_version=str(manifest.get("bundle_version", "unknown")),
        reference_accession=str(manifest["reference_accession"]),
        manifest_sha256=manifest_sha,
        loci_doc=_read_yaml(rules_dir / "mtb_loci_h37rv.yaml"),
        diagnostic_panels=diagnostic_panels,
        who_expert_rules=who_expert_rules,
        nomenclature_aliases=_read_yaml(rules_dir / "nomenclature_aliases.yaml"),
        compensatory_loci=_read_yaml(rules_dir / "compensatory_loci.yaml"),
        neutral_exclusions=_read_yaml(rules_dir / "neutral_exclusions.yaml"),
        thresholds=thresholds,
        loci_seqs=loci_seqs,
        mask_intervals=_read_bed_intervals(rules_dir / "mask_regions_h37rv.bed"),
        who_catalogue=who_cat,
        who_catalogue_per_drug=who_per_drug,
    )
