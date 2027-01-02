#!/usr/bin/env python3
"""Compare TBScape rpoB/Xpert calls side-by-side against MTBGT summary outputs.

Highlights rpoB Xpert MTB/RIF Classic/Ultra parity alongside TBScape additions
(Xpert MTB/XDR, ethA blind-spot, BPaLM loci, epistasis, and compensatory tracking).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any


def _read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    with path.open("r", encoding="utf-8", newline="") as handle:
        return [
            {k.strip(): (v or "").strip() for k, v in row.items()}
            for row in csv.DictReader(handle, delimiter=delim)
        ]


_ESCAPE_TOKENS = ("miss", "escape", "false_neg", "false negative", "false-neg", "undetected")


def compare_with_mtbgt(
    tbscape_rows: list[dict[str, str]],
    mtbgt_rows: list[dict[str, str]],
    id_col_tbscape: str = "accession_id",
    id_col_mtbgt: str = "sample_id",
    mtbgt_call_col: str = "xpert_ultra_call",
) -> dict[str, Any]:
    """Summarize TBScape vs MTBGT rifampicin parity and extra TBScape coverage."""
    tb_by_id = {row[id_col_tbscape]: row for row in tbscape_rows if row.get(id_col_tbscape)}
    mt_by_id = {row[id_col_mtbgt]: row for row in mtbgt_rows if row.get(id_col_mtbgt)}
    shared_ids = sorted(set(tb_by_id) & set(mt_by_id))

    parity_exact = 0
    discordant: list[dict[str, str]] = []
    tbscape_only_flags = {
        "bpalm_who_g12_lof_blind_spot": 0,
        "compensatory_t1_t2": 0,
        "xdr_non_rpob_escape": 0,
    }

    for sample_id in shared_ids:
        tb_row = tb_by_id[sample_id]
        mt_row = mt_by_id[sample_id]
        mt_raw = mt_row.get(mtbgt_call_col, "").strip().lower()
        mt_escape = 1 if any(tok in mt_raw for tok in _ESCAPE_TOKENS) else 0

        disc = tb_row.get("discordance_summary", "")
        tb_rpob_escape = (
            1
            if "xpert_mtb_rif_ultra:rifampicin=ESCAPE_" in disc
            else 0
        )
        if mt_escape == tb_rpob_escape:
            parity_exact += 1
        else:
            discordant.append(
                {
                    "accession_id": sample_id,
                    "mtbgt_raw": mt_row.get(mtbgt_call_col, ""),
                    "tbscape_discordance": disc,
                }
            )
        if tb_row.get("bpalm_xdr_blind_spot_flag") == "1":
            tbscape_only_flags["bpalm_who_g12_lof_blind_spot"] += 1
        if tb_row.get("comp_mut_rpoA_rpoC_ahpC", "none") != "none":
            tbscape_only_flags["compensatory_t1_t2"] += 1
        if "xpert_mtb_xdr:" in disc and "ESCAPE_" in disc:
            tbscape_only_flags["xdr_non_rpob_escape"] += 1

    n_shared = len(shared_ids)
    return {
        "n_shared": n_shared,
        "rpob_ultra_escape_parity_count": parity_exact,
        "rpob_ultra_escape_parity_pct": round(100.0 * parity_exact / n_shared, 2)
        if n_shared > 0
        else None,
        "rpob_discordant": discordant,
        "tbscape_additional_findings": tbscape_only_flags,
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Compare TBScape outputs side-by-side against MTBGT summary table."
    )
    parser.add_argument("--tbscape-csv", type=Path, required=True)
    parser.add_argument("--mtbgt-table", type=Path, required=True)
    parser.add_argument("--id-col-tbscape", default="accession_id")
    parser.add_argument("--id-col-mtbgt", default="sample_id")
    parser.add_argument("--mtbgt-call-col", default="xpert_ultra_call")
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args()

    summary = compare_with_mtbgt(
        tbscape_rows=_read_table(args.tbscape_csv),
        mtbgt_rows=_read_table(args.mtbgt_table),
        id_col_tbscape=args.id_col_tbscape,
        id_col_mtbgt=args.id_col_mtbgt,
        mtbgt_call_col=args.mtbgt_call_col,
    )
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps({"n_shared": summary["n_shared"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
