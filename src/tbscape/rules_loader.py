"""Checksum-locked loader for the external TBScape biological rules bundle."""

from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from tbscape.security import MAX_GZIP_DECOMPRESSED_BYTES, iter_lines_bounded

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

    @property
    def loci(self) -> dict[str, dict[str, Any]]:
        result: dict[str, dict[str, Any]] = self.loci_doc["loci"]
        return result

    @property
    def short_sha256(self) -> str:
        return self.manifest_sha256[:12]


def _read_yaml(path: Path) -> dict[str, Any]:
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise RulesVerificationError(f"Expected YAML mapping in {path.name}")
    return data


def _read_bed_intervals(path: Path) -> list[tuple[int, int, str]]:
    intervals: list[tuple[int, int, str]] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 4:
            raise RulesVerificationError(f"Malformed BED line in {path.name}: {line}")
        intervals.append((int(parts[1]) + 1, int(parts[2]), parts[3]))
    return intervals


def verify_rules_manifest(rules_dir: Path = DEFAULT_RULES_DIR) -> tuple[dict[str, Any], str]:
    """Verify every file in rules_dir against manifest.json SHA-256 checksums."""
    manifest_path = rules_dir / "manifest.json"
    if not manifest_path.is_file():
        raise RulesVerificationError(f"Missing rules manifest: {manifest_path}")

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise RulesVerificationError(f"Invalid JSON in manifest.json: {exc}") from exc

    if not isinstance(manifest, dict) or "files_sha256" not in manifest:
        raise RulesVerificationError("manifest.json missing required 'files_sha256' mapping")

    expected: dict[str, str] = manifest["files_sha256"]
    actual_files = {
        path.name for path in rules_dir.iterdir() if path.is_file() and path.name != "manifest.json"
    }
    missing = sorted(set(expected) - actual_files)
    extra = sorted(actual_files - set(expected))
    if missing:
        raise RulesVerificationError(f"Missing rule files listed in manifest: {missing}")
    if extra:
        raise RulesVerificationError(f"Unmanifested files detected in rules directory: {extra}")

    for filename, expected_digest in sorted(expected.items()):
        actual_digest = sha256_file(rules_dir / filename)
        if actual_digest != expected_digest:
            raise RulesVerificationError(
                f"SHA-256 mismatch for {filename}: expected {expected_digest}, got {actual_digest}"
            )

    return manifest, sha256_file(manifest_path)


_CONFIDENCE_TO_GROUP: dict[str, int] = {
    "assoc w r": 1,
    "assoc w r - interim": 2,
    "uncertain significance": 3,
    "not assoc w r - interim": 4,
    "not assoc w r": 5,
}


def _load_optional_who_catalogue(path: Path) -> dict[tuple[str, str], tuple[int, list[str]]]:
    """Load optional local who_catalogue_v2.tsv.gz into (gene, variant) -> (group, drugs)."""
    if not path.is_file():
        return {}
    entries: dict[tuple[str, str], tuple[int, set[str]]] = {}
    try:
        reader = csv.DictReader(
            iter_lines_bounded(path, max_bytes=MAX_GZIP_DECOMPRESSED_BYTES),
            delimiter="\t",
        )
        for row in reader:
            norm = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
            gene = norm.get("gene") or norm.get("gene_name") or ""
            variant = norm.get("variant") or norm.get("mutation") or ""
            drug = (norm.get("drug") or "").lower()
            raw_group = (
                norm.get("who_group")
                or norm.get("group")
                or norm.get("final_conf_grading")
                or ""
            )
            if not gene or not variant:
                continue
            group: int | None = None
            if raw_group.isdigit():
                val = int(raw_group)
                if 1 <= val <= 5:
                    group = val
            else:
                low = raw_group.lower()
                if low.startswith(("1", "2", "3", "4", "5")) and (
                    len(low) == 1 or low[1] in (" ", ")", ".", ":")
                ):
                    group = int(low[0])
                else:
                    group = _CONFIDENCE_TO_GROUP.get(low)
            if group is None:
                continue
            key = (gene, variant)
            if key not in entries:
                entries[key] = (group, {drug} if drug else set())
            else:
                prev_group, prev_drugs = entries[key]
                if drug:
                    prev_drugs.add(drug)
                entries[key] = (min(prev_group, group), prev_drugs)
    except (OSError, ValueError) as exc:
        raise RulesVerificationError(f"Unreadable WHO catalogue {path.name}: {exc}") from exc
    return {key: (grp, sorted(drugs)) for key, (grp, drugs) in entries.items()}


def load_rules_bundle(rules_dir: Path = DEFAULT_RULES_DIR) -> RulesBundle:
    """Validate SHA-256 integrity and load all TBScape biological rule files."""
    manifest, manifest_sha = verify_rules_manifest(rules_dir)
    loci_seqs = json.loads((rules_dir / "mtb_loci_seqs.json").read_text(encoding="utf-8"))
    if not isinstance(loci_seqs, dict):
        raise RulesVerificationError("Expected JSON object in mtb_loci_seqs.json")

    return RulesBundle(
        rules_dir=rules_dir,
        bundle_version=str(manifest.get("bundle_version", "unknown")),
        reference_accession=str(manifest["reference_accession"]),
        manifest_sha256=manifest_sha,
        loci_doc=_read_yaml(rules_dir / "mtb_loci_h37rv.yaml"),
        diagnostic_panels=_read_yaml(rules_dir / "diagnostic_panels.yaml"),
        who_expert_rules=_read_yaml(rules_dir / "who_expert_rules.yaml"),
        nomenclature_aliases=_read_yaml(rules_dir / "nomenclature_aliases.yaml"),
        compensatory_loci=_read_yaml(rules_dir / "compensatory_loci.yaml"),
        neutral_exclusions=_read_yaml(rules_dir / "neutral_exclusions.yaml"),
        thresholds=_read_yaml(rules_dir / "thresholds.yaml"),
        loci_seqs=loci_seqs,
        mask_intervals=_read_bed_intervals(rules_dir / "mask_regions_h37rv.bed"),
        who_catalogue=_load_optional_who_catalogue(rules_dir / "who_catalogue_v2.tsv.gz"),
    )
