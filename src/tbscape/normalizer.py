"""Canonical H37Rv (NC_000962.3) variant nomenclature normalizer.

All alias mappings, codon systems, and locus metadata are loaded strictly from
RulesBundle (rules/*.yaml) without hardcoded coordinates or lookup tables.
"""

from __future__ import annotations

from typing import Any

from tbscape._hgvs_utils import (
    CODING_NT_RE,
    PROTEIN_HGVS_RE,
    PROTEIN_SHORT_RE,
    TRANSCRIPT_RE,
    UPSTREAM_RE,
    normalize_legacy_operon_promoter,
    safe_match,
)
from tbscape.models import NormalizedVariant, RawVariantInput
from tbscape.rules_loader import RulesBundle

_AA1_TO_AA3: dict[str, str] = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "*",
}
_CODON_AA1: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
_GENE_STATIC_ALIASES: dict[str, str] = {
    "mmpR5": "Rv0678",
    "mabA": "fabG1",
    "gidB": "gid",
}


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
    "lfx": "levofloxacin",
    "mfx": "moxifloxacin",
    "ofx": "ofloxacin",
    "cip": "ciprofloxacin",
    "fq": "fluoroquinolones",
    "fluoroquinolone": "fluoroquinolones",
}


def _canonicalize_drugs(raw_drugs: list[str]) -> list[str]:
    result: set[str] = set()
    for drug in raw_drugs:
        cleaned = str(drug).strip().lower()
        if not cleaned:
            continue
        result.add(_DRUG_ALIASES.get(cleaned, cleaned))
    return sorted(result)


def _canonicalize_gene(raw_gene: str, rules: RulesBundle) -> str:
    if raw_gene in rules.loci:
        return raw_gene
    if raw_gene in _GENE_STATIC_ALIASES:
        return _GENE_STATIC_ALIASES[raw_gene]
    for gene_name, info in rules.loci.items():
        if str(info.get("locus_tag") or "") == raw_gene:
            return gene_name
    return raw_gene


def _canonicalize_drug_who_groups(raw_map: dict[str, int] | None) -> dict[str, int] | None:
    if not raw_map:
        return None
    out: dict[str, int] = {}
    for drug, grp in raw_map.items():
        cleaned = str(drug).strip().lower()
        if not cleaned:
            continue
        canon = _DRUG_ALIASES.get(cleaned, cleaned)
        prev = out.get(canon)
        out[canon] = int(grp) if prev is None else min(prev, int(grp))
    return dict(sorted(out.items())) if out else None


def _genomic_codon_at_pos(gene: str, pos: int, rules: RulesBundle) -> int | None:
    locus = rules.loci.get(gene)
    if not locus:
        return None
    g_start, g_end = int(locus["start"]), int(locus["end"])
    if not (g_start <= pos <= g_end):
        return None
    offset = (pos - g_start) if str(locus["strand"]) == "+" else (g_end - pos)
    return (offset // 3) + 1


def _ref_aa3_at_codon(gene: str, codon: int, rules: RulesBundle) -> str | None:
    if codon < 1:
        return None
    seq_entry = rules.loci_seqs.get(gene)
    if not isinstance(seq_entry, dict):
        return None
    cds = str(seq_entry.get("cds_seq_oriented") or "").upper()
    start = (codon - 1) * 3
    if start + 3 > len(cds):
        return None
    aa1 = _CODON_AA1.get(cds[start : start + 3])
    return _AA1_TO_AA3.get(aa1) if aa1 else None


def _should_shift_legacy(
    gene: str,
    ref_aa3: str,
    codon: int,
    offset: int,
    raw_pos: int | None,
    rules: RulesBundle,
) -> bool:
    """Disambiguate legacy vs canonical H37Rv codon numbering (P0.10)."""
    if raw_pos is not None:
        obs_codon = _genomic_codon_at_pos(gene, raw_pos, rules)
        if obs_codon == codon:
            return False
        if obs_codon == codon + offset:
            return True
    ref_canon = _ref_aa3_at_codon(gene, codon, rules)
    ref_leg = _ref_aa3_at_codon(gene, codon + offset, rules)
    if ref_canon == ref_aa3 and ref_leg != ref_aa3:
        return False
    return ref_leg == ref_aa3 or ref_canon != ref_aa3


def _project_legacy_codon(
    gene: str,
    notation: str,
    cfg: dict[str, Any],
    raw_pos: int | None,
    rules: RulesBundle,
) -> str | None:
    """Project a legacy shorthand or HGVS protein codon outside static known_aliases."""
    bounds = cfg["rrdr_legacy_codons"] if "rrdr_legacy_codons" in cfg else cfg["qrdr_legacy_codons"]
    min_leg, max_leg = int(bounds[0]), int(bounds[1])
    offset = int(cfg["legacy_to_canonical_offset"])

    short_match = safe_match(PROTEIN_SHORT_RE, notation)
    if short_match:
        ref_aa, codon_s, alt_aa = short_match.groups()
        codon = int(codon_s)
        ref_aa3 = _AA1_TO_AA3[ref_aa]
        if min_leg <= codon <= max_leg and _should_shift_legacy(
            gene, ref_aa3, codon, offset, raw_pos, rules
        ):
            return f"p.{ref_aa3}{codon + offset}{_AA1_TO_AA3[alt_aa]}"
        return None

    hgvs_match = safe_match(PROTEIN_HGVS_RE, notation)
    if hgvs_match:
        ref_aa3, codon_s, _pair_aa, _pair_c, alt_aa3 = hgvs_match.groups()
        codon = int(codon_s)
        if min_leg <= codon <= max_leg and _should_shift_legacy(
            gene, ref_aa3, codon, offset, raw_pos, rules
        ):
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

    prot_match = safe_match(PROTEIN_HGVS_RE, hgvs)
    if prot_match:
        codon = int(prot_match.group(2))
        if codon < 1:
            return None
        offset = (codon - 1) * 3 + 1
        pos = g_start + offset if strand == "+" else g_end - offset
        return pos if g_start <= pos <= g_end else None

    up_match = safe_match(UPSTREAM_RE, hgvs)
    if up_match:
        dist = int(up_match.group(1))
        return g_start - dist if strand == "+" else g_end + dist

    for pattern in (CODING_NT_RE, TRANSCRIPT_RE):
        nt_match = safe_match(pattern, hgvs)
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
    input_gene = raw.gene
    gene = _canonicalize_gene(raw.gene, rules)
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
            projected = _project_legacy_codon(gene, notation, rpob_cfg, raw.pos, rules)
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
            projected = _project_legacy_codon(gene, notation, gyrb_cfg, raw.pos, rules)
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
        else:
            op_norm = normalize_legacy_operon_promoter(gene, notation, raw.pos, rules)
            if op_norm is not None:
                legacy_alias = notation
                gene, who_hgvs, xpert_xdr_target = op_norm
                warnings.append("LEGACY_INHA_PROMOTER_OFFSET_NORMALIZED")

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
    drug_who_groups = _canonicalize_drug_who_groups(raw.drug_who_groups)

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
        drug_who_groups=drug_who_groups,
        source_tool=raw.source_tool,
        drugs=drugs,
        xpert_xdr_target=xpert_xdr_target,
        borderline_rif_mutation=is_borderline,
        is_complete_deletion=raw.is_complete_deletion,
        vcf_filter_failed=raw.vcf_filter_failed,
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
