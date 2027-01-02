"""Input parsers for TBScape JSON, TB-Profiler JSON, VCF, and snp-dists matrices."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from pydantic import ValidationError

from tbscape.models import RawVariantInput, SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.security import MAX_TEXT_BYTES, read_text_bounded, validate_sample_id
from tbscape.vcf_enricher import (
    extract_vcf_record_metrics,
    parse_vcf_format,
    parse_vcf_info,
)


class InputParseError(ValueError):
    """Raised when an input file is corrupt or unparseable (CLI exit code 4)."""


def _opt_float(value: Any) -> float | None:
    if value is None or value == "" or value == ".":
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise InputParseError(f"Invalid float metadata value: {value!r}") from exc
    if not math.isfinite(parsed):
        raise InputParseError(f"Non-finite float metadata value rejected: {value!r}")
    return parsed


def _opt_int(value: Any) -> int | None:
    if value is None or value == "" or value == ".":
        return None
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise InputParseError(f"Invalid integer metadata value: {value!r}") from exc


def _normalize_consequence(raw_type: str) -> str:
    lowered = raw_type.lower()
    if "frameshift" in lowered:
        return "frameshift"
    if "stop_gained" in lowered or "nonsense" in lowered:
        return "stop_gained"
    if "start_lost" in lowered:
        return "start_lost"
    if "large_deletion" in lowered or "feature_ablation" in lowered:
        return "large_deletion"
    if "synonymous" in lowered:
        return "synonymous"
    if "upstream" in lowered or "promoter" in lowered:
        return "promoter"
    if "inframe" in lowered:
        return "inframe_indel"
    return "missense"


def parse_tbscape_json(path: Path) -> SampleAuditInput:
    """Parse a native TBScape single-sample JSON file."""
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
        payload = json.loads(raw_text)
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


def _extract_who_group_v6(entry: dict[str, Any], is_dr_bucket: bool) -> int | None:
    explicit = _opt_int(entry.get("who_group"))
    if explicit is not None:
        return explicit

    confs: list[int] = []
    drugs_list = entry.get("drugs")
    if isinstance(drugs_list, list):
        for item in drugs_list:
            if isinstance(item, dict) and item.get("confidence"):
                mapped = _CONFIDENCE_TO_WHO_GROUP.get(str(item["confidence"]).strip().lower())
                if mapped is not None:
                    confs.append(mapped)

    consequences = entry.get("consequences")
    if isinstance(consequences, list):
        for csq in consequences:
            if not isinstance(csq, dict):
                continue
            ann = csq.get("annotation")
            if isinstance(ann, list):
                for item in ann:
                    if isinstance(item, dict) and item.get("confidence"):
                        mapped = _CONFIDENCE_TO_WHO_GROUP.get(
                            str(item["confidence"]).strip().lower()
                        )
                        if mapped is not None:
                            confs.append(mapped)

    if confs:
        return min(confs)
    return 3 if is_dr_bucket else None


def parse_tbprofiler_json(path: Path) -> SampleAuditInput:
    """Parse a TB-Profiler v4-v6 result JSON into a canonical SampleAuditInput."""
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES)
        payload = json.loads(raw_text)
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
    breadth: float | None = None
    if isinstance(target_qc, list) and target_qc:
        pcts = [
            float(item["percent_depth_pass"])
            for item in target_qc
            if isinstance(item, dict) and item.get("percent_depth_pass") is not None
        ]
        if pcts:
            breadth = round(sum(pcts) / len(pcts), 2)
    if breadth is None:
        breadth = _opt_float(qc_block.get("breadth_10x_pct") or qc_block.get("pct_reads_mapped"))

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
            vaf = _opt_float(entry.get("freq") if "freq" in entry else entry.get("vaf"))
            if vaf is not None:
                vaf = min(max(vaf, 0.0), 1.0)
            var_drugs: list[str] | None = None
            if is_dr and isinstance(entry.get("drugs"), list):
                extracted_drugs = sorted(
                    {
                        str(item["drug"]).strip().lower()
                        for item in entry["drugs"]
                        if isinstance(item, dict) and item.get("drug")
                    }
                )
                if extracted_drugs:
                    var_drugs = extracted_drugs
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
                    who_group=_extract_who_group_v6(entry, is_dr_bucket=is_dr),
                    drugs=var_drugs,
                    source_tool="tb-profiler",
                )
            )

    metadata = SampleMetadata(
        accession_id=sample_id,
        lineage=str(payload.get("main_lineage") or payload.get("main_lin") or ""),
        sublineage=str(payload.get("sub_lineage") or payload.get("sublin") or ""),
    )
    return SampleAuditInput(sample_id=sample_id, qc=qc, variants=variants, metadata=metadata)


def parse_vcf_file(path: Path) -> SampleAuditInput:
    """Parse a minimal VCF file into a SampleAuditInput (preserving missing fields as None)."""
    try:
        lines = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES).splitlines()
    except (OSError, UnicodeDecodeError, ValueError) as exc:
        raise InputParseError(f"Unreadable VCF file {path}: {exc}") from exc

    if not any(line.startswith("#CHROM") for line in lines):
        raise InputParseError(f"Missing #CHROM header line in VCF: {path}")

    variants: list[RawVariantInput] = []
    for line in lines:
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 8:
            raise InputParseError(f"Malformed VCF record in {path}: {line}")
        chrom, pos_s, _vid, ref, alt, qual_raw, _flt, info_raw = parts[:8]
        info = parse_vcf_info(info_raw)
        fmt = parse_vcf_format(parts[8], parts[9]) if len(parts) >= 10 else {}

        gene = info.get("GENE") or info.get("gene") or ""
        if not gene:
            continue
        metrics = extract_vcf_record_metrics(qual_raw, info, fmt, alt_idx=0)
        dp = metrics["dp"]
        ad_alt = metrics["ad_alt"]
        vaf = metrics["vaf"]

        variants.append(
            RawVariantInput(
                chrom=chrom,
                pos=_opt_int(pos_s),
                ref=ref,
                alt=alt,
                gene=gene,
                locus_tag=info.get("LOCUS_TAG"),
                input_notation=info.get("HGVS") or info.get("CHANGE"),
                who_hgvs=info.get("WHO_HGVS"),
                consequence=_normalize_consequence(info.get("CONSEQUENCE", "missense")),
                vaf=vaf,
                dp=dp,
                ad_alt=ad_alt,
                qual=metrics["qual"],
                mean_bq=metrics["mean_bq"],
                mean_mq=metrics["mean_mq"],
                strand_fwd_alt=metrics["strand_fwd_alt"],
                strand_rev_alt=metrics["strand_rev_alt"],
                who_group=_opt_int(info.get("WHO_GROUP")),
                source_tool="vcf",
            )
        )

    return SampleAuditInput(
        sample_id=path.stem,
        qc=SampleQCInput(),
        variants=variants,
        metadata=SampleMetadata(accession_id=path.stem),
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
                other_dists.append(int(val_s))
            except ValueError as exc:
                raise InputParseError(f"Non-integer SNP distance {val_s!r} in {path}") from exc
        if other_dists:
            min_dists[row_id] = min(other_dists)
    return min_dists
