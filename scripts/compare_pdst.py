#!/usr/bin/env python3
"""Compare TBScape drug-level predictions against phenotypic DST (pDST) truth tables.

Offline, stdlib-only utility (when given --tbscape-csv or --tbscape-json-dir) computing
TP/TN/FP/FN, sensitivity, specificity (with Wilson 95% CIs), PPV, NPV, percent agreement,
and Cohen's kappa per drug class. Can also audit a raw input directory via tbscape.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

POSITIVE_PDST = {"r", "resistant", "1", "true", "yes"}
NEGATIVE_PDST = {"s", "susceptible", "sensitive", "0", "false", "no"}
RESISTANT_TBSCAPE = {"RESISTANT", "RESISTANT_INTERIM"}
AMBIGUOUS_TBSCAPE = "EPISTASIS_AMBIGUOUS_HETEROGENEOUS"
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
    "cs": "cycloserine", "cycloserine": "cycloserine",
    "dlm": "delamanid", "delamanid": "delamanid",
    "emb": "ethambutol", "ethambutol": "ethambutol",
    "eth": "ethionamide", "eto": "ethionamide", "ethionamide": "ethionamide",
    "fq": "fluoroquinolones", "fluoroquinolone": "fluoroquinolones",
    "fluoroquinolones": "fluoroquinolones", "levofloxacin": "fluoroquinolones",
    "lfx": "fluoroquinolones", "mfx": "fluoroquinolones", "moxifloxacin": "fluoroquinolones",
    "ofloxacin": "fluoroquinolones", "ofx": "fluoroquinolones",
    "inh": "isoniazid", "isoniazid": "isoniazid",
    "kan": "kanamycin", "kanamycin": "kanamycin",
    "linezolid": "linezolid", "lzd": "linezolid",
    "pas": "para-aminosalicylic_acid", "para-aminosalicylic_acid": "para-aminosalicylic_acid",
    "pretomanid": "pretomanid", "ptm": "pretomanid",
    "pza": "pyrazinamide", "pyrazinamide": "pyrazinamide",
    "rif": "rifampicin", "rifampicin": "rifampicin", "rifampin": "rifampicin",
    "str": "streptomycin", "streptomycin": "streptomycin",
}


def normalize_drug_name(name: str) -> str:
    """Normalize a drug column name or abbreviation to its canonical TBScape key."""
    cleaned = name.strip().lower().replace(" ", "_")
    return _DRUG_ALIASES.get(cleaned, cleaned)


def _wilson_ci95(successes: int, total: int) -> list[float] | None:
    """Compute a Wilson score 95% confidence interval for a binomial proportion."""
    if total <= 0:
        return None
    z = WILSON_Z_95
    z2 = z * z
    p_hat = successes / total
    denom = 1.0 + z2 / total
    center = (p_hat + z2 / (2.0 * total)) / denom
    half = (z * math.sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * total)) / total)) / denom
    low = max(0.0, center - half)
    high = min(1.0, center + half)
    return [round(low, 4), round(high, 4)]


def _parse_pdst_label(value: str) -> int | None:
    cleaned = value.strip().lower()
    if cleaned in POSITIVE_PDST:
        return 1
    if cleaned in NEGATIVE_PDST:
        return 0
    return None


def _parse_tbscape_drug_call(row: dict[str, str], drug: str) -> int | str | None:
    """Derive binary resistance or AMBIGUOUS_TBSCAPE from an eval or master CSV row."""
    canonical = normalize_drug_name(drug)
    for col in (f"drug_{canonical}", f"drug_{drug}"):
        if col in row and row[col].strip():
            val = row[col].strip().upper()
            if val == AMBIGUOUS_TBSCAPE:
                return AMBIGUOUS_TBSCAPE
            if val in RESISTANT_TBSCAPE or val in ("1", "R"):
                return 1
            if val in SUSCEPTIBLE_TBSCAPE:
                return 0
    if canonical == "bedaquiline":
        epi = row.get("bdq_epistasis_status", "").strip().upper()
        if epi == AMBIGUOUS_TBSCAPE:
            return AMBIGUOUS_TBSCAPE
        if epi in RESISTANT_TBSCAPE:
            return 1
        if epi in ("NO_RV0678_RESISTANCE", "EPISTATICALLY_SUSCEPTIBLE"):
            return 0
    return None


def audit_dict_to_eval_row(audit: dict[str, Any], drugs: list[str]) -> dict[str, str]:
    """Convert a single TBScape audit dictionary into a flat drug-call evaluation row."""
    meta = audit.get("metadata") or {}
    accession_id = str(meta.get("accession_id") or audit["sample_id"])
    drug_calls = audit.get("drug_calls") or {}

    row: dict[str, str] = {
        "accession_id": accession_id,
        "bdq_epistasis_status": str(audit.get("bdq_epistasis_status", "")),
        "qc_pass_flag": str(audit.get("qc_pass_flag", "")),
        "qc_status": str(audit.get("qc_status", "")),
    }
    for drug in drugs:
        canonical = normalize_drug_name(drug)
        raw_call = drug_calls.get(canonical)
        if raw_call in RESISTANT_TBSCAPE:
            row[f"drug_{canonical}"] = str(raw_call)
        elif raw_call == AMBIGUOUS_TBSCAPE:
            row[f"drug_{canonical}"] = AMBIGUOUS_TBSCAPE
        elif raw_call is None:
            row[f"drug_{canonical}"] = "SUSCEPTIBLE"
        else:
            row[f"drug_{canonical}"] = str(raw_call)
    return row


def load_tbscape_json_dir(json_dir: Path, drugs: list[str]) -> list[dict[str, str]]:
    """Load pre-generated TBScape audit JSON files from a directory."""
    rows: list[dict[str, str]] = []
    for path in sorted(p for p in json_dir.glob("*.json") if p.is_file()):
        payload = json.loads(path.read_text(encoding="utf-8"))
        rows.append(audit_dict_to_eval_row(payload, drugs))
    rows.sort(key=lambda item: item["accession_id"])
    return rows


def run_tbscape_input_dir(
    input_dir: Path,
    input_format: str,
    drugs: list[str],
    mosdepth_dir: Path | None = None,
    rules_dir: Path | None = None,
) -> list[dict[str, str]]:
    """Run TBScape directly on a directory of raw input files and extract drug calls."""
    from tbscape.engine import audit_sample_model
    from tbscape.mosdepth_loader import attach_mosdepth_to_sample
    from tbscape.parsers import parse_tbprofiler_json, parse_tbscape_json, parse_vcf_file
    from tbscape.rules_loader import DEFAULT_RULES_DIR, load_rules_bundle
    from tbscape.tbprofiler_txt import parse_tbprofiler_txt

    bundle = load_rules_bundle(rules_dir or DEFAULT_RULES_DIR)
    del_cfg = bundle.thresholds["deletion_audit"]
    fmt = input_format.lower()
    if fmt == "vcf":
        pattern = "*.vcf"
        loader = parse_vcf_file
    elif fmt == "tbprofiler-txt":
        pattern = "*.txt"
        loader = parse_tbprofiler_txt
    elif fmt == "tbprofiler":
        pattern = "*.json"
        loader = parse_tbprofiler_json
    elif fmt == "json":
        pattern = "*.json"
        loader = parse_tbscape_json
    else:
        raise ValueError(f"Unsupported input format: {input_format!r}")

    rows: list[dict[str, str]] = []
    for path in sorted(p for p in input_dir.glob(pattern) if p.is_file()):
        sample = loader(path)
        if mosdepth_dir is not None:
            sample = attach_mosdepth_to_sample(
                sample,
                mosdepth_dir=mosdepth_dir,
                low_depth_ratio=float(del_cfg["low_depth_ratio"]),
                complete_cds_fraction=float(del_cfg["complete_deletion_cds_fraction"]),
                rules=bundle,
            )
        audit = audit_sample_model(sample, rules=bundle)
        rows.append(audit_dict_to_eval_row(audit, drugs))
    rows.sort(key=lambda item: item["accession_id"])
    return rows


def compute_diagnostic_metrics(pairs: list[tuple[int, int]]) -> dict[str, Any]:
    """Compute sensitivity, specificity (with Wilson 95% CIs), PPV, NPV, agreement, and kappa."""
    n = len(pairs)
    if n == 0:
        return {
            "cohens_kappa": None,
            "fn": 0,
            "fp": 0,
            "n_compared": 0,
            "npv": None,
            "percent_agreement": None,
            "ppv": None,
            "sensitivity": None,
            "sensitivity_ci95": None,
            "specificity": None,
            "specificity_ci95": None,
            "tn": 0,
            "tp": 0,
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
        "fn": fn,
        "fp": fp,
        "n_compared": n,
        "npv": round(tn / (tn + fn), 4) if (tn + fn) > 0 else None,
        "percent_agreement": round(po * 100.0, 2),
        "ppv": round(tp / (tp + fp), 4) if (tp + fp) > 0 else None,
        "sensitivity": round(tp / pos_total, 4) if pos_total > 0 else None,
        "sensitivity_ci95": _wilson_ci95(tp, pos_total),
        "specificity": round(tn / neg_total, 4) if neg_total > 0 else None,
        "specificity_ci95": _wilson_ci95(tn, neg_total),
        "tn": tn,
        "tp": tp,
    }


def _find_pdst_value(pdst_row: dict[str, str], canonical_drug: str) -> str:
    """Return the first matching pDST column value for a canonical drug name."""
    for col, val in pdst_row.items():
        if normalize_drug_name(col) == canonical_drug:
            return val
    return ""


def _is_excluded_qc(tb_row: dict[str, str]) -> bool:
    qc_status = tb_row.get("qc_status", "").strip().upper()
    if qc_status:
        return qc_status == "FAIL_QC"
    return tb_row.get("qc_pass_flag", "").strip() == "0"


def evaluate_pdst(
    tbscape_rows: list[dict[str, str]],
    pdst_rows: list[dict[str, str]],
    drugs: list[str],
    id_col: str = "accession_id",
    exclude_fail_qc: bool = True,
) -> dict[str, Any]:
    """Match TBScape predictions with phenotypic DST rows and score each drug."""
    tb_by_id = {row[id_col]: row for row in tbscape_rows if row.get(id_col)}
    pdst_by_id = {row[id_col]: row for row in pdst_rows if row.get(id_col)}
    shared_ids = sorted(set(tb_by_id) & set(pdst_by_id))

    canonical_drugs: list[str] = []
    for item in drugs:
        canon = normalize_drug_name(item)
        if canon not in canonical_drugs:
            canonical_drugs.append(canon)

    per_drug: dict[str, Any] = {}
    for drug in canonical_drugs:
        pairs: list[tuple[int, int]] = []
        discordant: list[dict[str, Any]] = []
        ambiguous_excluded: list[str] = []
        for sample_id in shared_ids:
            tb_row = tb_by_id[sample_id]
            if exclude_fail_qc and _is_excluded_qc(tb_row):
                continue
            truth = _parse_pdst_label(_find_pdst_value(pdst_by_id[sample_id], drug))
            pred = _parse_tbscape_drug_call(tb_row, drug)
            if truth is None or pred is None:
                continue
            if pred == AMBIGUOUS_TBSCAPE:
                ambiguous_excluded.append(sample_id)
                continue
            if not isinstance(pred, int):
                continue
            pairs.append((pred, truth))
            if pred != truth:
                discordant.append({"accession_id": sample_id, "pred": pred, "truth": truth})
        per_drug[drug] = {
            "ambiguous_excluded": sorted(ambiguous_excluded),
            "discordant": discordant,
            "metrics": compute_diagnostic_metrics(pairs),
            "n_ambiguous_excluded": len(ambiguous_excluded),
        }

    return {
        "exclude_fail_qc": exclude_fail_qc,
        "n_shared": len(shared_ids),
        "per_drug": per_drug,
    }


def _read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        return [
            {k.strip(): (v or "").strip() for k, v in row.items()}
            for row in csv.DictReader(handle, delimiter=delim)
        ]


_FORMULA_PREFIXES = ("=", "+", "@", "\t", "\r")
_NUMERIC_LITERAL_RE = re.compile(r"^-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


def _sanitize_csv_cell(value: str) -> str:
    if not value:
        return value
    if value.startswith(_FORMULA_PREFIXES):
        return "'" + value
    if value.startswith("-") and not _NUMERIC_LITERAL_RE.match(value):
        return "'" + value
    return value


def _export_eval_rows_csv(rows: list[dict[str, str]], drugs: list[str], output_path: Path) -> None:
    fieldnames = ["accession_id", "qc_status", "qc_pass_flag", "bdq_epistasis_status"]
    fieldnames.extend(f"drug_{normalize_drug_name(d)}" for d in drugs)
    ordered = sorted(rows, key=lambda item: item.get("accession_id", ""))
    sanitized = [
        {k: _sanitize_csv_cell(str(row.get(k, ""))) for k in fieldnames}
        for row in ordered
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, extrasaction="ignore", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(sanitized)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Evaluate TBScape predictions against phenotypic DST (pDST) metadata."
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--tbscape-csv", type=Path, help="TBScape master or drug-calls CSV.")
    source.add_argument(
        "--tbscape-json-dir",
        type=Path,
        help="Directory containing pre-generated TBScape audit JSON files.",
    )
    source.add_argument(
        "--tbscape-input-dir",
        type=Path,
        help="Directory containing raw TB-Profiler/VCF/TBScape input files to audit on the fly.",
    )
    parser.add_argument(
        "--format", default="tbprofiler", help="Input format for --tbscape-input-dir."
    )
    parser.add_argument("--mosdepth-dir", type=Path, default=None)
    parser.add_argument("--rules-dir", type=Path, default=None)
    parser.add_argument("--pdst-table", type=Path, required=True)
    parser.add_argument(
        "--drugs",
        default="rifampicin,isoniazid,fluoroquinolones,bedaquiline,ethionamide",
        help="Comma-separated drug names or abbreviations present in --pdst-table.",
    )
    parser.add_argument("--id-col", default="accession_id")
    parser.add_argument("--include-fail-qc", action="store_true")
    parser.add_argument("--export-drug-calls-csv", type=Path, default=None)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()

    drugs = []
    for item in args.drugs.split(","):
        if item.strip():
            canon = normalize_drug_name(item)
            if canon not in drugs:
                drugs.append(canon)

    if args.tbscape_csv is not None:
        tb_rows = _read_table(args.tbscape_csv)
    elif args.tbscape_json_dir is not None:
        tb_rows = load_tbscape_json_dir(args.tbscape_json_dir, drugs)
    else:
        tb_rows = run_tbscape_input_dir(
            input_dir=args.tbscape_input_dir,
            input_format=args.format,
            drugs=drugs,
            mosdepth_dir=args.mosdepth_dir,
            rules_dir=args.rules_dir,
        )

    if args.export_drug_calls_csv is not None:
        _export_eval_rows_csv(tb_rows, drugs, args.export_drug_calls_csv)

    report = evaluate_pdst(
        tbscape_rows=tb_rows,
        pdst_rows=_read_table(args.pdst_table),
        drugs=drugs,
        id_col=args.id_col,
        exclude_fail_qc=not args.include_fail_qc,
    )
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({"n_shared": report["n_shared"], "drugs": drugs}, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
