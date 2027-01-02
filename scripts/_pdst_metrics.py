"""Shared table I/O, drug normalization, CSV sanitization, and metric helpers for compare_pdst."""

from __future__ import annotations

import csv
import io
import math
import re
from pathlib import Path
from typing import Any

MAX_TABLE_BYTES = 50 * 1024 * 1024
POSITIVE_PDST = {"r", "resistant", "1", "true", "yes"}
NEGATIVE_PDST = {"s", "susceptible", "sensitive", "0", "false", "no"}
MINOR_RESISTANCE_TBSCAPE = {"RESISTANT_MINOR_HETERO", "RESISTANT_INTERIM_MINOR_HETERO"}
RESISTANT_TBSCAPE = {"RESISTANT", "RESISTANT_INTERIM"} | MINOR_RESISTANCE_TBSCAPE
AMBIGUOUS_TBSCAPE = "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
AMBIGUOUS_STATUSES = {
    AMBIGUOUS_TBSCAPE,
    "EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST",
}
SUSCEPTIBLE_TBSCAPE = {
    "SUSCEPTIBLE",
    "SUSCEPTIBLE_BENIGN",
    "SUSCEPTIBLE_INTERIM",
    "UNCERTAIN_MONITORED",
    "EPISTATICALLY_SUSCEPTIBLE",
    "WT",
    "0",
    "S",
}
WILSON_Z_95 = 1.959963984540054

_DRUG_ALIASES: dict[str, str] = {
    "amk": "amikacin", "amikacin": "amikacin",
    "bdq": "bedaquiline", "bedaquiline": "bedaquiline",
    "cap": "capreomycin", "capreomycin": "capreomycin",
    "cfz": "clofazimine", "clofazimine": "clofazimine",
    "cip": "ciprofloxacin", "ciprofloxacin": "ciprofloxacin",
    "cs": "cycloserine", "cycloserine": "cycloserine",
    "dlm": "delamanid", "delamanid": "delamanid",
    "emb": "ethambutol", "ethambutol": "ethambutol",
    "eth": "ethionamide", "eto": "ethionamide", "ethionamide": "ethionamide",
    "fq": "fluoroquinolones", "fluoroquinolone": "fluoroquinolones",
    "fluoroquinolones": "fluoroquinolones",
    "levofloxacin": "levofloxacin", "lfx": "levofloxacin",
    "mfx": "moxifloxacin", "moxifloxacin": "moxifloxacin",
    "ofloxacin": "ofloxacin", "ofx": "ofloxacin",
    "inh": "isoniazid", "isoniazid": "isoniazid",
    "kan": "kanamycin", "kanamycin": "kanamycin",
    "linezolid": "linezolid", "lzd": "linezolid",
    "pas": "para-aminosalicylic_acid", "para-aminosalicylic_acid": "para-aminosalicylic_acid",
    "pretomanid": "pretomanid", "ptm": "pretomanid",
    "pza": "pyrazinamide", "pyrazinamide": "pyrazinamide",
    "rif": "rifampicin", "rifampicin": "rifampicin", "rifampin": "rifampicin",
    "str": "streptomycin", "streptomycin": "streptomycin",
}

_FORMULA_PREFIXES = ("=", "+", "@", "\t", "\r")
_NUMERIC_LITERAL_RE = re.compile(r"^-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


def read_text_bounded_safe(path: Path, max_bytes: int = MAX_TABLE_BYTES) -> str:
    """Read UTF-8 text bounded by size, delegating to tbscape.security when available."""
    try:
        from tbscape.security import read_text_bounded

        return read_text_bounded(path, max_bytes=max_bytes)
    except ImportError:
        raw = path.read_bytes()
        if len(raw) > max_bytes:
            raise ValueError(f"File exceeds {max_bytes} byte limit: {path}") from None
        return raw.decode("utf-8")


def normalize_drug_name(name: str) -> str:
    """Normalize a drug column name or abbreviation to its canonical TBScape key."""
    cleaned = name.strip().lower().replace(" ", "_")
    return _DRUG_ALIASES.get(cleaned, cleaned)


def wilson_ci95(successes: int, total: int) -> list[float] | None:
    """Compute a Wilson score 95% confidence interval for a binomial proportion."""
    if total <= 0:
        return None
    z = WILSON_Z_95
    z2 = z * z
    p_hat = successes / total
    denom = 1.0 + z2 / total
    center = (p_hat + z2 / (2.0 * total)) / denom
    half = (z * math.sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * total)) / total)) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def parse_pdst_label(value: str) -> int | None:
    cleaned = value.strip().lower()
    if cleaned in POSITIVE_PDST:
        return 1
    if cleaned in NEGATIVE_PDST:
        return 0
    return None


def compute_diagnostic_metrics(pairs: list[tuple[int, int]]) -> dict[str, Any]:
    """Compute sensitivity, specificity (with Wilson 95% CIs), PPV, NPV, agreement, and kappa."""
    n = len(pairs)
    if n == 0:
        return {
            "cohens_kappa": None, "fn": 0, "fp": 0, "n_compared": 0, "npv": None,
            "percent_agreement": None, "ppv": None, "sensitivity": None,
            "sensitivity_ci95": None, "specificity": None, "specificity_ci95": None,
            "tn": 0, "tp": 0,
        }
    tp = sum(1 for pred, truth in pairs if pred == 1 and truth == 1)
    tn = sum(1 for pred, truth in pairs if pred == 0 and truth == 0)
    fp = sum(1 for pred, truth in pairs if pred == 1 and truth == 0)
    fn = sum(1 for pred, truth in pairs if pred == 0 and truth == 1)
    po = (tp + tn) / n
    pp = (tp + fp) / n
    pr = (tp + fn) / n
    pe = (pp * pr) + ((1 - pp) * (1 - pr))
    kappa = (po - pe) / (1 - pe) if pe < 1.0 else None
    pos_total = tp + fn
    neg_total = tn + fp
    return {
        "cohens_kappa": round(kappa, 4) if kappa is not None else None,
        "fn": fn, "fp": fp, "n_compared": n,
        "npv": round(tn / (tn + fn), 4) if (tn + fn) > 0 else None,
        "percent_agreement": round(po * 100.0, 2),
        "ppv": round(tp / (tp + fp), 4) if (tp + fp) > 0 else None,
        "sensitivity": round(tp / pos_total, 4) if pos_total > 0 else None,
        "sensitivity_ci95": wilson_ci95(tp, pos_total),
        "specificity": round(tn / neg_total, 4) if neg_total > 0 else None,
        "specificity_ci95": wilson_ci95(tn, neg_total),
        "tn": tn, "tp": tp,
    }


def read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    text = read_text_bounded_safe(path, max_bytes=MAX_TABLE_BYTES)
    return [
        {k.strip(): (v or "").strip() for k, v in row.items()}
        for row in csv.DictReader(io.StringIO(text), delimiter=delim)
    ]


def sanitize_csv_cell(value: str) -> str:
    if not value:
        return value
    if value.startswith(_FORMULA_PREFIXES):
        return "'" + value
    stripped = value.lstrip(" \t\r\n")
    if not stripped:
        return value
    if stripped.startswith(("=", "+", "@")):
        return "'" + value
    if stripped.startswith("-") and not _NUMERIC_LITERAL_RE.match(stripped):
        return "'" + value
    return value


def export_eval_rows_csv(rows: list[dict[str, str]], drugs: list[str], output_path: Path) -> None:
    fieldnames = ["accession_id", "qc_status", "qc_pass_flag", "bdq_epistasis_status"]
    fieldnames.extend(f"drug_{normalize_drug_name(d)}" for d in drugs)
    ordered = sorted(rows, key=lambda item: item.get("accession_id", ""))
    sanitized = [
        {k: sanitize_csv_cell(str(row.get(k, ""))) for k in fieldnames}
        for row in ordered
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, extrasaction="ignore", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(sanitized)
