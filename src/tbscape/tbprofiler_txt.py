"""Parser for TB-Profiler v6.x tabular text reports (.txt)."""

from __future__ import annotations

from pathlib import Path

from tbscape.models import RawVariantInput, SampleAuditInput, SampleMetadata, SampleQCInput
from tbscape.parsers import InputParseError, _normalize_consequence, _opt_float, _opt_int
from tbscape.security import MAX_TEXT_BYTES, read_text_bounded, validate_sample_id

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


def _map_confidence_to_who_group(raw_confidence: str) -> int | None:
    """Map single or comma-separated TB-Profiler confidence labels to WHO group 1-5."""
    cleaned = raw_confidence.strip()
    if not cleaned:
        return None
    groups: list[int] = []
    for token in cleaned.split(","):
        mapped = _CONFIDENCE_TO_WHO_GROUP.get(token.strip().lower())
        if mapped is not None:
            groups.append(mapped)
    return min(groups) if groups else None


def _parse_variant_row(line: str, is_dr_bucket: bool) -> RawVariantInput | None:
    cols = line.split("\t")
    if len(cols) < 7:
        return None
    pos = _opt_int(cols[0].strip())
    locus_tag = cols[1].strip() or None
    raw_gene = cols[2].strip()
    if not raw_gene:
        return None
    gene = _GENE_ALIASES.get(raw_gene, raw_gene)
    var_type = cols[3].strip()
    change = cols[4].strip() or None
    dp = _opt_int(cols[5].strip())
    vaf = _opt_float(cols[6].strip())
    if vaf is not None:
        vaf = min(max(vaf, 0.0), 1.0)
    raw_drugs = cols[7].strip() if len(cols) >= 8 else ""
    var_drugs: list[str] | None = None
    if is_dr_bucket and raw_drugs:
        parsed_drugs = sorted({tok.strip().lower() for tok in raw_drugs.split(",") if tok.strip()})
        if parsed_drugs:
            var_drugs = parsed_drugs
    confidence = cols[8].strip() if len(cols) >= 9 else ""
    who_group = _map_confidence_to_who_group(confidence)
    if who_group is None and is_dr_bucket:
        who_group = 3

    return RawVariantInput(
        chrom="NC_000962.3",
        pos=pos,
        ref=None,
        alt=None,
        gene=gene,
        locus_tag=locus_tag,
        input_notation=change,
        who_hgvs=change,
        consequence=_normalize_consequence(var_type),
        vaf=vaf,
        dp=dp,
        ad_alt=None,
        mean_bq=None,
        who_group=who_group,
        drugs=var_drugs,
        source_tool="tb-profiler",
    )


def parse_tbprofiler_txt(path: Path) -> SampleAuditInput:
    """Parse a TB-Profiler v6.x .txt report into a canonical SampleAuditInput.

    Preserves missing read-level fields (ad_alt, mean_bq) as None without coercion.
    """
    try:
        raw_text = read_text_bounded(path, max_bytes=MAX_TEXT_BYTES, errors="replace")
    except (OSError, ValueError) as exc:
        raise InputParseError(f"Unreadable TB-Profiler report {path}: {exc}") from exc

    if "TBProfiler report" not in raw_text:
        raise InputParseError(f"File does not appear to be a TB-Profiler TXT report: {path}")

    lines = raw_text.splitlines()
    try:
        sample_id = validate_sample_id(path.stem)
    except ValueError as exc:
        raise InputParseError(f"Invalid sample ID in {path}: {exc}") from exc
    strain = ""
    median_depth: float | None = None
    main_lin = ""
    sublin = ""
    section: str | None = None
    variants: list[RawVariantInput] = []
    coverage_pcts: list[float] = []

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("Summary"):
            section = "summary"
            continue
        if stripped.startswith("Lineage report"):
            section = "lineage"
            continue
        if stripped.startswith("Resistance report"):
            section = "resistance_summary"
            continue
        if stripped.startswith("Resistance variants report"):
            section = "dr_variants"
            continue
        if stripped.startswith("Other variants report"):
            section = "other_variants"
            continue
        if stripped.startswith("QC failed variants report"):
            section = "qc_failed"
            continue
        if stripped.startswith("Coverage report"):
            section = "coverage"
            continue
        if stripped.startswith("Missing positions report"):
            section = "missing"
            continue
        if stripped.startswith("Analysis pipeline specifications"):
            section = "specs"
            continue

        if not stripped or stripped.startswith("---") or stripped.startswith("==="):
            continue

        if section == "summary":
            if stripped.startswith("Strain:"):
                strain = stripped.split(":", 1)[1].strip()
            elif stripped.startswith("Median Depth:"):
                median_depth = _opt_float(stripped.split(":", 1)[1].strip())
        elif section == "lineage":
            if stripped.startswith("Lineage\t"):
                continue
            parts = stripped.split("\t")
            lin = parts[0].strip()
            if lin and not main_lin:
                main_lin = lin
            if lin:
                sublin = lin
        elif section in ("dr_variants", "other_variants"):
            if stripped.startswith("Genome Position\t"):
                continue
            parsed = _parse_variant_row(line, is_dr_bucket=(section == "dr_variants"))
            if parsed is not None:
                variants.append(parsed)
        elif section == "coverage":
            if stripped.startswith("Target\t"):
                continue
            parts = stripped.split("\t")
            if len(parts) >= 2:
                pct = _opt_float(parts[1].strip())
                if pct is not None:
                    coverage_pcts.append(pct)

    mean_pass_pct = (
        round(sum(coverage_pcts) / len(coverage_pcts), 2) if coverage_pcts else None
    )
    qc = SampleQCInput(
        median_depth=median_depth,
        mean_depth=None,
        breadth_10x_pct=mean_pass_pct,
        kraken2_mtbc_pct=None,
    )
    metadata = SampleMetadata(
        accession_id=sample_id,
        lineage=main_lin,
        sublineage=sublin or strain,
    )
    return SampleAuditInput(sample_id=sample_id, qc=qc, variants=variants, metadata=metadata)
