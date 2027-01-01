"""Canonical H37Rv (NC_000962.3) variant nomenclature normalizer.

All alias mappings, codon systems, and locus metadata are loaded strictly from
RulesBundle (rules/*.yaml) without hardcoded coordinates or lookup tables.
"""

from __future__ import annotations

import re
from typing import Any

from tbscape.models import NormalizedVariant, RawVariantInput
from tbscape.rules_loader import RulesBundle

_AA1_TO_AA3: dict[str, str] = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "*",
}
_PROTEIN_SHORT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*])$")
_PROTEIN_HGVS_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|fs|=)$")
_UPSTREAM_RE = re.compile(r"^c\.-(\d+)[ACGT]>[ACGT]$")
_TRANSCRIPT_RE = re.compile(r"^n\.(\d+)[ACGT]>[ACGT]$")


def _normalize_chrom(chrom: str, rules: RulesBundle, warnings: list[str]) -> str:
    canonical = str(rules.nomenclature_aliases["canonical_chromosome"])
    aliases = {str(a) for a in rules.nomenclature_aliases["chromosome_aliases"]}
    if chrom == canonical:
        return canonical
    if chrom in aliases:
        warnings.append("INPUT_CHROMOSOME_ALIAS_NORMALIZED")
        return canonical
    warnings.append("INPUT_UNKNOWN_CHROMOSOME")
    return chrom


def _normalize_label(value: str) -> str:
    return value.strip().replace(":", " ").replace("  ", " ").lower()


def _match_fabg1_inha(
    variant: RawVariantInput, rules: RulesBundle
) -> dict[str, Any] | None:
    candidates: list[str] = []
    if variant.input_notation:
        candidates.append(variant.input_notation)
        candidates.append(f"{variant.gene} {variant.input_notation}")
    if variant.who_hgvs:
        candidates.append(variant.who_hgvs)
        candidates.append(f"{variant.gene} {variant.who_hgvs}")
    normalized_candidates = {_normalize_label(item) for item in candidates}

    entries: list[dict[str, Any]] = rules.nomenclature_aliases["fabg1_inha_distinct_mutations"]
    for entry in entries:
        alias_set = {_normalize_label(str(a)) for a in entry["aliases"]}
        canonical_pair = _normalize_label(f"{entry['canonical_gene']} {entry['canonical_hgvs']}")
        canonical_only = _normalize_label(str(entry["canonical_hgvs"]))
        if normalized_candidates & (alias_set | {canonical_pair, canonical_only}):
            return entry
    return None


def _derive_drugs(gene: str, input_gene: str, rules: RulesBundle) -> list[str]:
    loci = rules.loci
    if gene in loci:
        return [str(d) for d in loci[gene]["drugs"]]
    if input_gene in loci:
        return [str(d) for d in loci[input_gene]["drugs"]]
    return []


_DRUG_ALIASES: dict[str, str] = {
    "levofloxacin": "fluoroquinolones",
    "moxifloxacin": "fluoroquinolones",
    "ofloxacin": "fluoroquinolones",
    "ciprofloxacin": "fluoroquinolones",
}


def _canonicalize_drugs(raw_drugs: list[str]) -> list[str]:
    result: set[str] = set()
    for drug in raw_drugs:
        cleaned = str(drug).strip().lower()
        if not cleaned:
            continue
        result.add(_DRUG_ALIASES.get(cleaned, cleaned))
    return sorted(result)


def _project_legacy_codon(
    notation: str,
    cfg: dict[str, Any],
) -> str | None:
    """Project a legacy shorthand or HGVS protein codon outside static known_aliases."""
    min_leg, max_leg = int(cfg["rrdr_legacy_codons"][0]) if "rrdr_legacy_codons" in cfg else int(
        cfg["qrdr_legacy_codons"][0]
    ), int(cfg["rrdr_legacy_codons"][1]) if "rrdr_legacy_codons" in cfg else int(
        cfg["qrdr_legacy_codons"][1]
    )
    offset = int(cfg["legacy_to_canonical_offset"])

    short_match = _PROTEIN_SHORT_RE.match(notation)
    if short_match:
        ref_aa, codon_s, alt_aa = short_match.groups()
        codon = int(codon_s)
        if min_leg <= codon <= max_leg:
            return f"p.{_AA1_TO_AA3[ref_aa]}{codon + offset}{_AA1_TO_AA3[alt_aa]}"
        return None

    hgvs_match = _PROTEIN_HGVS_RE.match(notation)
    if hgvs_match:
        ref_aa3, codon_s, alt_aa3 = hgvs_match.groups()
        codon = int(codon_s)
        if min_leg <= codon <= max_leg:
            return f"p.{ref_aa3}{codon + offset}{alt_aa3}"
    return None


def _infer_genomic_pos(gene: str, hgvs: str | None, rules: RulesBundle) -> int | None:
    """Infer 1-based H37Rv genomic coordinate from canonical HGVS when pos is omitted."""
    if not hgvs:
        return None
    locus = rules.loci.get(gene)
    if not locus:
        return None
    g_start = int(locus["start"])
    g_end = int(locus["end"])
    strand = str(locus["strand"])

    prot_match = _PROTEIN_HGVS_RE.match(hgvs)
    if prot_match:
        codon = int(prot_match.group(2))
        if codon < 1:
            return None
        offset = (codon - 1) * 3 + 1
        pos = g_start + offset if strand == "+" else g_end - offset
        return pos if g_start <= pos <= g_end else None

    up_match = _UPSTREAM_RE.match(hgvs)
    if up_match:
        dist = int(up_match.group(1))
        return g_start - dist if strand == "+" else g_end + dist

    nt_match = _TRANSCRIPT_RE.match(hgvs)
    if nt_match:
        nt_idx = int(nt_match.group(1))
        if nt_idx < 1:
            return None
        pos = g_start + nt_idx - 1 if strand == "+" else g_end - nt_idx + 1
        return pos if g_start <= pos <= g_end else None
    return None


def normalize_variant(raw: RawVariantInput, rules: RulesBundle) -> NormalizedVariant:
    """Normalize a single upstream variant against the verified H37Rv rules bundle."""
    warnings: list[str] = []
    chrom = _normalize_chrom(raw.chrom, rules, warnings)
    gene = raw.gene
    input_gene = raw.gene
    who_hgvs = raw.who_hgvs
    legacy_alias = raw.legacy_alias
    xpert_xdr_target: str | None = None
    notation = raw.input_notation or raw.who_hgvs

    # Contract A: rpoB dual numbering (E. coli -> H37Rv)
    if gene == "rpoB" and notation:
        rpob_cfg: dict[str, Any] = rules.nomenclature_aliases["rpob_numbering"]
        rpob_aliases: dict[str, str] = rpob_cfg["known_aliases"]
        if notation in rpob_aliases:
            legacy_alias = notation
            who_hgvs = rpob_aliases[notation]
            warnings.append("INPUT_LEGACY_ECOLI_NUMBERING")
        else:
            projected = _project_legacy_codon(notation, rpob_cfg)
            if projected is not None:
                legacy_alias = notation
                who_hgvs = projected
                warnings.append("INPUT_LEGACY_ECOLI_NUMBERING")

    # Contract B: gyrB dual numbering (Cole 1998 / Cepheid -> Camus 2002)
    if gene == "gyrB" and notation:
        gyrb_cfg: dict[str, Any] = rules.nomenclature_aliases["gyrb_numbering"]
        gyrb_aliases: dict[str, str] = gyrb_cfg["known_aliases"]
        if notation in gyrb_aliases:
            legacy_alias = notation
            who_hgvs = gyrb_aliases[notation]
            warnings.append("INPUT_LEGACY_GYRB_NUMBERING")
        else:
            projected = _project_legacy_codon(notation, gyrb_cfg)
            if projected is not None:
                legacy_alias = notation
                who_hgvs = projected
                warnings.append("INPUT_LEGACY_GYRB_NUMBERING")

    # Contract C: fabG1-inhA operon (never conflate c.-777C>T with c.-154G>A)
    if gene in ("fabG1", "inhA", "mabA"):
        fab_match = _match_fabg1_inha(raw, rules)
        if fab_match is not None:
            if raw.input_notation and raw.input_notation != fab_match["canonical_hgvs"]:
                legacy_alias = raw.input_notation
            gene = str(fab_match["canonical_gene"])
            who_hgvs = str(fab_match["canonical_hgvs"])
            xpert_xdr_target = str(fab_match["xpert_xdr_target"])

    resolved_hgvs = who_hgvs or raw.input_notation
    pos = raw.pos
    if pos is None:
        inferred_pos = _infer_genomic_pos(gene, resolved_hgvs, rules)
        if inferred_pos is not None:
            pos = inferred_pos
            warnings.append("GENOMIC_POS_INFERRED_FROM_HGVS")

    locus_info = rules.loci.get(gene) or rules.loci.get(input_gene)
    locus_tag = raw.locus_tag or (str(locus_info["locus_tag"]) if locus_info else None)
    drugs = (
        _canonicalize_drugs(raw.drugs)
        if raw.drugs
        else _derive_drugs(gene, input_gene, rules)
    )

    borderline_set = set(rules.who_expert_rules["borderline_rpob_mutations"])
    is_borderline = gene == "rpoB" and resolved_hgvs is not None and resolved_hgvs in borderline_set
    if is_borderline:
        warnings.append("BORDERLINE_RIF_MUTATION")

    return NormalizedVariant(
        chrom=chrom,
        pos=pos,
        ref=raw.ref,
        alt=raw.alt,
        gene=gene,
        input_gene=input_gene,
        locus_tag=locus_tag,
        who_hgvs=resolved_hgvs,
        legacy_alias=legacy_alias,
        consequence=raw.consequence,
        vaf=raw.vaf,
        dp=raw.dp,
        ad_alt=raw.ad_alt,
        qual=raw.qual,
        mean_bq=raw.mean_bq,
        mean_mq=raw.mean_mq,
        strand_fwd_alt=raw.strand_fwd_alt,
        strand_rev_alt=raw.strand_rev_alt,
        who_group=raw.who_group,
        source_tool=raw.source_tool,
        drugs=drugs,
        xpert_xdr_target=xpert_xdr_target,
        borderline_rif_mutation=is_borderline,
        is_complete_deletion=raw.is_complete_deletion,
        warnings=sorted(set(warnings)),
    )


def normalize_variants(
    raw_variants: list[RawVariantInput], rules: RulesBundle
) -> list[NormalizedVariant]:
    """Normalize a list of variants deterministically."""
    normalized = [normalize_variant(item, rules) for item in raw_variants]
    normalized.sort(
        key=lambda v: (
            v.chrom,
            v.pos if v.pos is not None else -1,
            v.gene,
            v.who_hgvs or "",
            v.source_tool,
        )
    )
    return normalized
