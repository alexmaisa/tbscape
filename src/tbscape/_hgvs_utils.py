"""Anti-ReDoS HGVS regex helpers and dynamic fabG1-inhA operon offset logic."""

from __future__ import annotations

import re
from typing import Any

from tbscape.rules_loader import RulesBundle

MAX_HGVS_LEN = 256

# Linear, non-backtracking regexes guarded by len(hgvs) <= MAX_HGVS_LEN.
PROTEIN_SHORT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*])$")
PROTEIN_HGVS_RE = re.compile(
    r"^p\.([A-Z][a-z]{2})(\d+)(?:_([A-Z][a-z]{2})(\d+))?"
    r"([A-Z][a-z]{2}|\*|Ter|fs(?:\*(?:\d+)?)?|del|dup|=)$"
)
UPSTREAM_RE = re.compile(r"^c\.-(\d+)(?:_-\d+)?(?:([ACGT])>([ACGT])|del|ins|dup)")
CODING_NT_RE = re.compile(r"^c\.(\d+)(?:_\d+)?(?:([ACGT])>([ACGT])|del|ins|dup)")
TRANSCRIPT_RE = re.compile(r"^n\.(\d+)(?:_\d+)?(?:([ACGT])>([ACGT])|del|ins|dup)")

_AA1_TO_AA3: dict[str, str] = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "*",
}
_AA3_TO_AA1: dict[str, str] = {v: k for k, v in _AA1_TO_AA3.items()}
_AA3_TO_AA1["Ter"] = "*"
_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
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


def safe_match(pattern: re.Pattern[str], text: str | None) -> re.Match[str] | None:
    """Apply a regex only when text length is bounded to prevent ReDoS."""
    if not text or len(text) > MAX_HGVS_LEN:
        return None
    return pattern.match(text)


def fabg1_inha_offset_bp(rules: RulesBundle) -> int | None:
    """Compute the physical operon offset between inhA.start and fabG1.start."""
    inha = rules.loci.get("inhA")
    fabg1 = rules.loci.get("fabG1")
    if not inha or not fabg1:
        return None
    return int(inha["start"]) - int(fabg1["start"])


def normalize_legacy_operon_promoter(
    gene: str,
    notation: str | None,
    raw_pos: int | None,
    rules: RulesBundle,
) -> tuple[str, str, str | None] | None:
    """Convert legacy fabG1/inhA promoter notations (c.-k) to inhA c.-(k + offset).

    Never conflates c.-777C>T with c.-154G>A.
    """
    if not notation:
        return None
    up_match = safe_match(UPSTREAM_RE, notation)
    if up_match is None:
        return None
    offset = fabg1_inha_offset_bp(rules)
    fabg1 = rules.loci.get("fabG1")
    if offset is None or offset <= 0 or fabg1 is None:
        return None
    dist = int(up_match.group(1))
    fab_start = int(fabg1["start"])
    in_fab_promoter = raw_pos is not None and (fab_start - 120) <= raw_pos < fab_start
    suffix = notation[len(f"c.-{dist}") :]

    if gene in ("fabG1", "mabA") and 1 <= dist <= 100:
        return ("inhA", f"c.-{dist + offset}{suffix}", "inhA_promoter")
    if gene == "inhA" and 1 <= dist <= 50 and (raw_pos is None or in_fab_promoter):
        return ("inhA", f"c.-{dist + offset}{suffix}", "inhA_promoter")
    return None


def verify_vcf_allele_matches_hgvs(
    gene: str,
    hgvs: str | None,
    rec_pos: int,
    rec_ref: str,
    rec_alt: str,
    rules: RulesBundle,
) -> bool:
    """Verify a VCF (pos, ref, alt) tuple matches a gene+HGVS call using H37Rv sequences."""
    if not hgvs or len(hgvs) > MAX_HGVS_LEN or not rec_ref or not rec_alt:
        return False
    locus: dict[str, Any] | None = rules.loci.get(gene)
    if not locus:
        return False
    strand = str(locus["strand"])
    g_start = int(locus["start"])
    g_end = int(locus["end"])
    r_up = rec_ref.upper()
    a_up = rec_alt.upper()
    if strand == "-":
        o_ref = r_up.translate(_COMPLEMENT)[::-1]
        o_alt = a_up.translate(_COMPLEMENT)[::-1]
    else:
        o_ref, o_alt = r_up, a_up

    up_m = safe_match(UPSTREAM_RE, hgvs)
    if up_m is not None and up_m.group(2) and up_m.group(3):
        dist = int(up_m.group(1))
        exp_pos = g_start - dist if strand == "+" else g_end + dist
        return rec_pos == exp_pos and o_ref == up_m.group(2) and o_alt == up_m.group(3)

    nt_m = safe_match(CODING_NT_RE, hgvs) or safe_match(TRANSCRIPT_RE, hgvs)
    if nt_m is not None and nt_m.group(2) and nt_m.group(3):
        idx = int(nt_m.group(1))
        exp_pos = g_start + idx - 1 if strand == "+" else g_end - idx + 1
        return rec_pos == exp_pos and o_ref == nt_m.group(2) and o_alt == nt_m.group(3)

    prot_m = safe_match(PROTEIN_HGVS_RE, hgvs)
    if prot_m is not None and len(r_up) == 1 and len(a_up) == 1:
        seq_entry = rules.loci_seqs.get(gene)
        if not isinstance(seq_entry, dict):
            return False
        cds = str(seq_entry.get("cds_seq_oriented") or "").upper()
        codon = int(prot_m.group(2))
        ref_aa1 = _AA3_TO_AA1.get(prot_m.group(1))
        alt_token = prot_m.group(5)
        alt_aa1 = ref_aa1 if alt_token == "=" else _AA3_TO_AA1.get(alt_token)  # noqa: S105
        if not ref_aa1 or not alt_aa1 or codon < 1:
            return False
        nt_offset = (rec_pos - g_start) if strand == "+" else (g_end - rec_pos)
        if nt_offset < 0 or (nt_offset // 3) + 1 != codon:
            return False
        c_start = (codon - 1) * 3
        if c_start + 3 > len(cds):
            return False
        ref_codon = cds[c_start : c_start + 3]
        pos_in_codon = nt_offset % 3
        if ref_codon[pos_in_codon] != o_ref:
            return False
        alt_codon = ref_codon[:pos_in_codon] + o_alt + ref_codon[pos_in_codon + 1 :]
        return _CODON_AA1.get(ref_codon) == ref_aa1 and _CODON_AA1.get(alt_codon) == alt_aa1
    return False
