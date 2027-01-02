"""Input parsers for TBScape JSON, TB-Profiler JSON, VCF, and snp-dists matrices."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from tbscape.models import RawVariantInput, SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.security import (
    MAX_TEXT_BYTES,
    InputParseError,
    read_text_bounded,
    validate_sample_id,
)
from tbscape.vcf_enricher import (
    normalize_consequence as _normalize_consequence,
)
from tbscape.vcf_enricher import (
    parse_vcf_file,
)

__all__ = [
    "InputParseError",
    "parse_snp_dists_matrix",
    "parse_tbprofiler_json",
    "parse_tbscape_json",
    "parse_vcf_file",
]

_MISSING_TOKENS = {"", ".", "na", "n/a"}
_DRUG_ALIASES: dict[str, str] = {
    "lfx": "levofloxacin",
    "mfx": "moxifloxacin",
    "ofx": "ofloxacin",
    "cip": "ciprofloxacin",
    "fq": "fluoroquinolones",
    "fluoroquinolone": "fluoroquinolones",
}


def _reject_json_constant(token: str) -> Any:
    raise ValueError(f"Non-standard JSON constant rejected: {token!r}")


def _opt_float(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, str) and value.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise InputParseError(f"Invalid float metadata value: {value!r}") from exc
    if not math.isfinite(parsed):
        raise InputParseError(f"Non-finite float metadata value rejected: {value!r}")
    return parsed


def _opt_int(value: Any) -> int | None:
    if value is None:
        return None
    if isinstance(value, str) and value.strip().lower() in _MISSING_TOKENS:
        return None
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise InputParseError(f"Invalid integer metadata value: {value!r}") from exc


def _validate_vaf(value: Any) -> float | None:
    parsed = _opt_float(value)
    if parsed is None:
        return None
    if parsed < 0.0 or parsed > 1.05:
        raise InputParseError(
            f"VAF out of valid fraction range [0.0, 1.0]: {value!r} "
            "(percentages must be converted to fractions)"
        )
    return min(parsed, 1.0)


def parse_tbscape_json(path: Path) -> SampleAuditInput:
    """Parse a native TBScape single-sample JSON file."""
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
        payload = json.loads(raw_text, parse_constant=_reject_json_constant)
    except (OSError, UnicodeDecodeError, ValueError, json.JSONDecodeError) as exc:
        raise InputParseError(f"Invalid JSON in {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise InputParseError(f"Expected JSON object in {path}")
    # Support fixture wrapper format {"input": {...}} transparently.
    inner = payload.get("input") if "input" in payload and "sample_id" not in payload else payload
    try:
        sample = SampleAuditInput.model_validate(inner)
        validated_id = validate_sample_id(sample.sample_id)
    except (ValidationError, ValueError) as exc:
        raise InputParseError(f"Invalid TBScape sample schema in {path}: {exc}") from exc
    return sample.model_copy(update={"sample_id": validated_id})


_CONFIDENCE_TO_WHO_GROUP: dict[str, int] = {
    "assoc w r": 1,
    "assoc w r - interim": 2,
    "uncertain significance": 3,
    "not assoc w r - interim": 4,
    "not assoc w r": 5,
}

_GENE_ALIASES: dict[str, str] = {
    "mmpR5": "Rv0678",
}


def _extract_drug_who_info(
    entry: dict[str, Any], is_dr_bucket: bool
) -> tuple[int | None, dict[str, int] | None, list[str] | None]:
    explicit = _opt_int(entry.get("who_group"))
    per_drug: dict[str, int] = {}
    extracted_drugs: set[str] = set()
    confs: list[int] = []

    def _record(raw_drug: Any, raw_conf: Any) -> None:
        drug_clean = str(raw_drug or "").strip().lower()
        drug_canon = _DRUG_ALIASES.get(drug_clean, drug_clean)
        if drug_canon:
            extracted_drugs.add(drug_canon)
        mapped = (
            _CONFIDENCE_TO_WHO_GROUP.get(str(raw_conf).strip().lower()) if raw_conf else None
        )
        if mapped is not None:
            confs.append(mapped)
            if drug_canon:
                prev = per_drug.get(drug_canon)
                per_drug[drug_canon] = mapped if prev is None else min(prev, mapped)

    drugs_list = entry.get("drugs")
    if isinstance(drugs_list, list):
        for item in drugs_list:
            if isinstance(item, dict):
                _record(item.get("drug"), item.get("confidence"))

    consequences = entry.get("consequences")
    if isinstance(consequences, list):
        for csq in consequences:
            if not isinstance(csq, dict):
                continue
            ann = csq.get("annotation")
            if isinstance(ann, list):
                for item in ann:
                    if isinstance(item, dict):
                        _record(item.get("drug"), item.get("confidence"))

    if explicit is not None:
        who_group: int | None = explicit
    elif confs:
        who_group = min(confs)
    else:
        who_group = 3 if is_dr_bucket else None
    return (
        who_group,
        dict(sorted(per_drug.items())) if per_drug else None,
        sorted(extracted_drugs) if extracted_drugs else None,
    )


def parse_tbprofiler_json(path: Path) -> SampleAuditInput:
    """Parse a TB-Profiler v4-v6 result JSON into a canonical SampleAuditInput."""
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
        payload = json.loads(raw_text, parse_constant=_reject_json_constant)
    except (OSError, UnicodeDecodeError, ValueError, json.JSONDecodeError) as exc:
        raise InputParseError(f"Invalid TB-Profiler JSON in {path}: {exc}") from exc
    if not isinstance(payload, dict):
        raise InputParseError(f"Expected JSON object in {path}")

    raw_id = str(payload.get("id") or "").strip()
    try:
        sample_id = validate_sample_id(path.stem if raw_id in ("", "tbprofiler") else raw_id)
    except ValueError as exc:
        raise InputParseError(f"Invalid sample ID in {path}: {exc}") from exc
    raw_qc = payload.get("qc")
    qc_block: dict[str, Any] = raw_qc if isinstance(raw_qc, dict) else {}

    target_qc = qc_block.get("target_qc")
    sample_warnings: list[str] = []
    breadth: float | None = None
    if isinstance(target_qc, list) and target_qc:
        pcts = [
            val
            for item in target_qc
            if isinstance(item, dict)
            and (val := _opt_float(item.get("percent_depth_pass"))) is not None
        ]
        if pcts:
            breadth = round(sum(pcts) / len(pcts), 2)
            sample_warnings.append("BREADTH_PROXY_TARGET_GENES_ONLY")
    if breadth is None:
        breadth = _opt_float(qc_block.get("breadth_10x_pct"))

    qc = SampleQCInput(
        median_depth=_opt_float(
            qc_block.get("genome_median_depth")
            or qc_block.get("target_median_depth")
            or qc_block.get("median_depth")
        ),
        mean_depth=_opt_float(qc_block.get("mean_depth")),
        breadth_10x_pct=breadth,
        kraken2_mtbc_pct=_opt_float(qc_block.get("kraken2_mtbc_pct")),
    )

    variants: list[RawVariantInput] = []
    for bucket in ("dr_variants", "other_variants"):
        entries = payload.get(bucket) or []
        if not isinstance(entries, list):
            raise InputParseError(f"Expected list for '{bucket}' in {path}")
        is_dr = bucket == "dr_variants"
        for entry in entries:
            if not isinstance(entry, dict):
                continue
            raw_gene = str(
                entry.get("gene_name") or entry.get("gene") or entry.get("locus_tag") or ""
            )
            if not raw_gene:
                continue
            gene = _GENE_ALIASES.get(raw_gene, raw_gene)
            change = (
                entry.get("change") or entry.get("protein_change") or entry.get("nucleotide_change")
            )
            fwd = _opt_int(entry.get("forward_reads"))
            rev = _opt_int(entry.get("reverse_reads"))
            ad_alt = _opt_int(entry.get("ad_alt"))
            if ad_alt is None and fwd is not None and rev is not None:
                ad_alt = fwd + rev
            raw_type = str(entry.get("type") or "missense")
            consequence = (
                "large_deletion"
                if entry.get("sv") and "del" in raw_type.lower()
                else _normalize_consequence(raw_type)
            )
            vaf = _validate_vaf(entry.get("freq") if "freq" in entry else entry.get("vaf"))
            who_group, drug_who_groups, var_drugs = _extract_drug_who_info(
                entry, is_dr_bucket=is_dr
            )
            variants.append(
                RawVariantInput(
                    chrom=str(entry.get("chrom") or "NC_000962.3"),
                    pos=_opt_int(entry.get("genome_pos") or entry.get("pos")),
                    ref=entry.get("ref"),
                    alt=entry.get("alt"),
                    gene=gene,
                    locus_tag=entry.get("locus_tag"),
                    input_notation=str(change) if change is not None else None,
                    who_hgvs=str(change) if change is not None else None,
                    consequence=consequence,
                    vaf=vaf,
                    dp=_opt_int(entry.get("depth") if "depth" in entry else entry.get("dp")),
                    ad_alt=ad_alt,
                    strand_fwd_alt=fwd,
                    strand_rev_alt=rev,
                    who_group=who_group,
                    drug_who_groups=drug_who_groups,
                    drugs=var_drugs,
                    source_tool="tb-profiler",
                )
            )

    metadata = SampleMetadata(
        accession_id=sample_id,
        lineage=str(payload.get("main_lineage") or payload.get("main_lin") or ""),
        sublineage=str(payload.get("sub_lineage") or payload.get("sublin") or ""),
    )
    return SampleAuditInput(
        sample_id=sample_id,
        qc=qc,
        variants=variants,
        metadata=metadata,
        sample_warnings=sample_warnings,
    )


def parse_snp_dists_matrix(path: Path) -> dict[str, int]:
    """Return each sample's minimum pairwise core-SNP distance to any other sample."""
    try:
        lines = [
            ln
            for ln in read_text_bounded(path, max_bytes=MAX_TEXT_BYTES).splitlines()
            if ln.strip()
        ]
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise InputParseError(f"Unreadable snp-dists matrix {path}: {exc}") from exc

    if len(lines) < 2:
        raise InputParseError(f"snp-dists matrix requires header and >=1 row: {path}")

    header = lines[0].split("\t")
    col_ids = header[1:]
    min_dists: dict[str, int] = {}
    for row_line in lines[1:]:
        parts = row_line.split("\t")
        if len(parts) != len(header):
            raise InputParseError(f"Column count mismatch in snp-dists matrix: {row_line}")
        row_id = parts[0]
        other_dists: list[int] = []
        for col_id, val_s in zip(col_ids, parts[1:], strict=True):
            if col_id == row_id:
                continue
            try:
                dist = int(val_s)
            except ValueError as exc:
                raise InputParseError(f"Non-integer SNP distance {val_s!r} in {path}") from exc
            if dist < 0:
                raise InputParseError(f"Negative SNP distance {dist} in {path}")
            other_dists.append(dist)
        if other_dists:
            min_dists[row_id] = min(other_dists)
    return min_dists
