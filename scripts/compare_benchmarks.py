#!/usr/bin/env python3
"""Compare TBScape master CSV calls against TB-Profiler and/or MTBGT summary tables.

Designed for cohort concordance reporting (offline, stdlib-only).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any


def _read_tabular(path: Path) -> list[dict[str, str]]:
    delimiter = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return [{k.strip(): (v or "").strip() for k, v in row.items()} for row in reader]


def _normalize_binary(value: str, positive_tokens: set[str]) -> int | None:
    lowered = value.strip().lower()
    if lowered in ("", "na", "null", "none", "not_provided"):
        return None
    if lowered in positive_tokens:
        return 1
    return 0


def compute_binary_agreement(pairs: list[tuple[int, int]]) -> dict[str, Any]:
    """Compute 2x2 table, percent agreement, Cohen's kappa, sensitivity, and specificity."""
    n = len(pairs)
    if n == 0:
        return {
            "cohens_kappa": None,
            "fn": 0,
            "fp": 0,
            "n_compared": 0,
            "percent_agreement": None,
            "sensitivity": None,
            "specificity": None,
            "tn": 0,
            "tp": 0,
        }
    tp = sum(1 for pred, ref in pairs if pred == 1 and ref == 1)
    tn = sum(1 for pred, ref in pairs if pred == 0 and ref == 0)
    fp = sum(1 for pred, ref in pairs if pred == 1 and ref == 0)
    fn = sum(1 for pred, ref in pairs if pred == 0 and ref == 1)

    po = (tp + tn) / n
    p_pred_pos = (tp + fp) / n
    p_ref_pos = (tp + fn) / n
    pe = (p_pred_pos * p_ref_pos) + ((1 - p_pred_pos) * (1 - p_ref_pos))
    kappa = (po - pe) / (1 - pe) if pe < 1.0 else None
    sens = tp / (tp + fn) if (tp + fn) > 0 else None
    spec = tn / (tn + fp) if (tn + fp) > 0 else None

    return {
        "cohens_kappa": round(kappa, 4) if kappa is not None else None,
        "fn": fn,
        "fp": fp,
        "n_compared": n,
        "percent_agreement": round(po * 100.0, 2),
        "sensitivity": round(sens, 4) if sens is not None else None,
        "specificity": round(spec, 4) if spec is not None else None,
        "tn": tn,
        "tp": tp,
    }


def compare_tables(
    tbscape_rows: list[dict[str, str]],
    comparator_rows: list[dict[str, str]],
    id_col_tbscape: str,
    id_col_comp: str,
    flag_col_tbscape: str,
    flag_col_comp: str,
) -> dict[str, Any]:
    """Match rows by sample accession and summarize binary concordance + TBScape gains."""
    positive_tokens = {"1", "true", "yes", "r", "resistant", "escape", "mdr", "pre-xdr", "xdr"}
    tb_by_id = {row[id_col_tbscape]: row for row in tbscape_rows if row.get(id_col_tbscape)}
    comp_by_id = {row[id_col_comp]: row for row in comparator_rows if row.get(id_col_comp)}

    shared_ids = sorted(set(tb_by_id) & set(comp_by_id))
    pairs: list[tuple[int, int]] = []
    discordant_ids: list[dict[str, str]] = []
    category_counts: dict[str, int] = {}

    for sample_id in shared_ids:
        tb_row = tb_by_id[sample_id]
        comp_row = comp_by_id[sample_id]
        pred = _normalize_binary(tb_row.get(flag_col_tbscape, ""), positive_tokens)
        ref = _normalize_binary(comp_row.get(flag_col_comp, ""), positive_tokens)
        if pred is None or ref is None:
            continue
        pairs.append((pred, ref))
        if pred != ref:
            discordant_ids.append(
                {
                    "accession_id": sample_id,
                    "comparator_value": comp_row.get(flag_col_comp, ""),
                    "discordance_summary": tb_row.get("discordance_summary", ""),
                    "tbscape_value": tb_row.get(flag_col_tbscape, ""),
                }
            )
        summary = tb_row.get("discordance_summary", "")
        for token in summary.split(";"):
            if "=" in token:
                cat = token.split("=", 1)[1]
                category_counts[cat] = category_counts.get(cat, 0) + 1

    return {
        "agreement": compute_binary_agreement(pairs),
        "discordance_category_counts": dict(sorted(category_counts.items())),
        "discordant_samples": discordant_ids,
        "flag_col_comparator": flag_col_comp,
        "flag_col_tbscape": flag_col_tbscape,
        "n_comparator_only": len(set(comp_by_id) - set(tb_by_id)),
        "n_shared": len(shared_ids),
        "n_tbscape_only": len(set(tb_by_id) - set(comp_by_id)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Compare TBScape master CSV against TB-Profiler or MTBGT summary table."
    )
    parser.add_argument("--tbscape-csv", type=Path, required=True)
    parser.add_argument("--comparator", type=Path, required=True)
    parser.add_argument("--id-col-tbscape", default="accession_id")
    parser.add_argument("--id-col-comparator", default="accession_id")
    parser.add_argument("--flag-col-tbscape", default="xpert_escape_flag")
    parser.add_argument("--flag-col-comparator", required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()

    tb_rows = _read_tabular(args.tbscape_csv)
    comp_rows = _read_tabular(args.comparator)
    summary = compare_tables(
        tbscape_rows=tb_rows,
        comparator_rows=comp_rows,
        id_col_tbscape=args.id_col_tbscape,
        id_col_comp=args.id_col_comparator,
        flag_col_tbscape=args.flag_col_tbscape,
        flag_col_comp=args.flag_col_comparator,
    )
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary["agreement"], sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
