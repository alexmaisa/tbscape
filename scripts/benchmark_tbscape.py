#!/usr/bin/env python3
"""Benchmark TBScape wall-clock runtime, peak memory, and disk footprint.

Runs deterministically offline over synthetic cohorts replicated from the verified
golden biological edge-case fixtures (no fabricated SRA reads).
"""

from __future__ import annotations

import argparse
import json
import resource
import sys
import tempfile
import time
import tracemalloc
from pathlib import Path
from typing import Any

from tbscape.cohort_exporter import export_master_csv
from tbscape.engine import audit_sample_dict, dumps_deterministic
from tbscape.rules_loader import load_rules_bundle

REPO_ROOT = Path(__file__).resolve().parent.parent
FIXTURES_DIR = REPO_ROOT / "tests" / "fixtures"
FIXTURE_FILES = (
    "golden_cases_diagnostics.json",
    "golden_cases_epistasis_lof.json",
    "golden_cases_qc_compensatory.json",
)


def load_fixture_templates() -> list[dict[str, Any]]:
    """Load the 20 verified synthetic edge-case inputs in deterministic order."""
    templates: list[dict[str, Any]] = []
    for filename in FIXTURE_FILES:
        cases = json.loads((FIXTURES_DIR / filename).read_text(encoding="utf-8"))
        for case in cases:
            templates.append(dict(case["input"]))
    return templates


def build_synthetic_cohort(
    templates: list[dict[str, Any]], cohort_size: int
) -> list[dict[str, Any]]:
    """Deterministically cycle fixture templates to produce a synthetic cohort of size N."""
    cohort: list[dict[str, Any]] = []
    for idx in range(cohort_size):
        base = json.loads(json.dumps(templates[idx % len(templates)]))
        sample_id = f"SYNTH_{idx + 1:04d}"
        base["sample_id"] = sample_id
        meta = dict(base.get("metadata") or {})
        meta["accession_id"] = sample_id
        meta["collection_year"] = 2015 + (idx % 12)
        base["metadata"] = meta
        cohort.append(base)
    return cohort


def run_cohort_benchmark(cohort_size: int) -> dict[str, Any]:
    """Measure wall-clock time, peak Python allocation, RSS, and output bytes for N samples."""
    bundle = load_rules_bundle()
    templates = load_fixture_templates()
    cohort = build_synthetic_cohort(templates, cohort_size)

    tracemalloc.start()
    t0 = time.perf_counter()
    audits = [audit_sample_dict(sample, rules=bundle) for sample in cohort]
    elapsed_engine = time.perf_counter() - t0
    _, peak_py_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    with tempfile.TemporaryDirectory(prefix="tbscape_bench_") as tmp_dir_s:
        tmp_dir = Path(tmp_dir_s)
        json_dir = tmp_dir / "json"
        json_dir.mkdir()
        t_io0 = time.perf_counter()
        json_bytes = 0
        for audit in audits:
            rendered = dumps_deterministic(audit)
            out_file = json_dir / f"{audit['sample_id']}.json"
            out_file.write_text(rendered, encoding="utf-8")
            json_bytes += len(rendered.encode("utf-8"))
        csv_path = tmp_dir / "tbscape_master.csv"
        export_master_csv(audits, csv_path, rules=bundle)
        csv_bytes = csv_path.stat().st_size
        elapsed_io = time.perf_counter() - t_io0

    rss_raw = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports ru_maxrss in bytes; Linux reports kilobytes.
    peak_rss_mb = rss_raw / (1024 * 1024) if sys.platform == "darwin" else rss_raw / 1024
    total_elapsed = elapsed_engine + elapsed_io

    return {
        "cohort_size": cohort_size,
        "csv_bytes": csv_bytes,
        "engine_seconds": round(elapsed_engine, 4),
        "io_seconds": round(elapsed_io, 4),
        "json_total_bytes": json_bytes,
        "peak_python_mb": round(peak_py_bytes / (1024 * 1024), 2),
        "peak_rss_mb": round(peak_rss_mb, 2),
        "rules_bundle_sha256": bundle.short_sha256,
        "samples_per_sec_engine": round(cohort_size / elapsed_engine, 1)
        if elapsed_engine > 0
        else None,
        "total_seconds": round(total_elapsed, 4),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run deterministic offline scaling benchmark for TBScape."
    )
    parser.add_argument(
        "--sizes",
        default="20,100,500,1523",
        help="Comma-separated synthetic cohort sizes to benchmark.",
    )
    parser.add_argument(
        "--output-json",
        type=Path,
        default=None,
        help="Optional output path for deterministic benchmark JSON summary.",
    )
    parser.add_argument(
        "--output-md",
        type=Path,
        default=None,
        help="Optional output path for Markdown table summary.",
    )
    args = parser.parse_args()

    sizes = [int(item.strip()) for item in args.sizes.split(",") if item.strip()]
    results = [run_cohort_benchmark(size) for size in sizes]
    report = {
        "benchmark_type": "synthetic_scaling_offline",
        "note": (
            "Measures TBScape engine/exporter throughput on deterministic synthetic cohorts "
            "replicated from tests/fixtures/. Does not represent real SRA alignment or DST."
        ),
        "results": results,
    }
    rendered_json = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"

    if args.output_json is not None:
        args.output_json.parent.mkdir(parents=True, exist_ok=True)
        args.output_json.write_text(rendered_json, encoding="utf-8")

    lines = [
        "| Cohort Size (N) | Engine (s) | I/O (s) | Total (s) | Throughput (samples/s) "
        "| Peak Python (MiB) | Peak RSS (MiB) | JSON (MiB) | Master CSV (KiB) |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in results:
        lines.append(
            f"| {row['cohort_size']} | {row['engine_seconds']:.4f} | {row['io_seconds']:.4f} "
            f"| {row['total_seconds']:.4f} | {row['samples_per_sec_engine']} "
            f"| {row['peak_python_mb']:.2f} | {row['peak_rss_mb']:.2f} "
            f"| {row['json_total_bytes'] / (1024 * 1024):.2f} "
            f"| {row['csv_bytes'] / 1024:.1f} |"
        )
    table = "\n".join(lines) + "\n"
    if args.output_md is not None:
        args.output_md.parent.mkdir(parents=True, exist_ok=True)
        args.output_md.write_text(table, encoding="utf-8")
    else:
        print(table, end="")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
