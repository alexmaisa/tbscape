"""Typer CLI entrypoint for TBScape with deterministic exit codes."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from tbscape import OUTPUT_SCHEMA_VERSION, __version__
from tbscape.cohort_exporter import export_master_csv
from tbscape.compensatory_scorer import classify_transmission_cluster
from tbscape.engine import audit_sample_model, dumps_deterministic
from tbscape.models import SampleAuditInput
from tbscape.mosdepth_loader import attach_mosdepth_to_sample
from tbscape.parsers import (
    InputParseError,
    parse_snp_dists_matrix,
    parse_tbprofiler_json,
    parse_tbscape_json,
    parse_vcf_file,
)
from tbscape.rules_loader import (
    DEFAULT_RULES_DIR,
    RulesVerificationError,
    load_rules_bundle,
    verify_rules_manifest,
)
from tbscape.security import is_finite_float, safe_child_path
from tbscape.tbprofiler_txt import parse_tbprofiler_txt
from tbscape.vcf_enricher import attach_vcf_quality_to_sample, find_companion_vcf

app = typer.Typer(
    name="tbscape",
    help="Deterministic, offline MTBC WGS diagnostic-escape and epistasis auditor.",
    no_args_is_help=True,
)


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"tbscape {__version__} (schema {OUTPUT_SCHEMA_VERSION})")
        raise typer.Exit(code=0)


@app.callback()
def main(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            "-V",
            callback=_version_callback,
            is_eager=True,
            help="Show TBScape package and output schema versions and exit.",
        ),
    ] = False,
) -> None:
    """TBScape command-line interface."""


def _load_input_by_format(
    input_path: Path,
    input_format: str,
    include_filtered_vcf: bool = False,
) -> SampleAuditInput:
    fmt = input_format.lower()
    if fmt == "json":
        return parse_tbscape_json(input_path)
    if fmt == "tbprofiler":
        return parse_tbprofiler_json(input_path)
    if fmt == "tbprofiler-txt":
        return parse_tbprofiler_txt(input_path)
    if fmt == "vcf":
        return parse_vcf_file(input_path, include_filtered_vcf=include_filtered_vcf)
    raise typer.BadParameter(f"Unsupported input format: {input_format!r}")


@app.command("validate-rules")
def validate_rules(
    rules_dir: Annotated[
        Path,
        typer.Option("--rules-dir", help="Path to the TBScape rules directory."),
    ] = DEFAULT_RULES_DIR,
) -> None:
    """Verify SHA-256 checksums in rules/manifest.json."""
    try:
        manifest, manifest_sha = verify_rules_manifest(rules_dir)
    except RulesVerificationError as exc:
        typer.echo(f"Rules verification failed: {exc}", err=True)
        raise typer.Exit(code=3) from exc

    count = len(manifest["files_sha256"])
    typer.echo(
        f"OK: verified {count} rule files (bundle {manifest.get('bundle_version')}, "
        f"manifest sha256 {manifest_sha[:12]})."
    )


@app.command("audit")
def audit(
    input_path: Annotated[
        Path,
        typer.Option("--input", "-i", help="Input sample file (JSON, TB-Profiler JSON, or VCF)."),
    ],
    output_path: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Destination JSON file (prints to stdout if omitted)."),
    ] = None,
    input_format: Annotated[
        str,
        typer.Option(
            "--format",
            "-f",
            help="Input format: json | tbprofiler | tbprofiler-txt | vcf.",
        ),
    ] = "json",
    rules_dir: Annotated[
        Path,
        typer.Option("--rules-dir", help="Path to the checksum-locked rules directory."),
    ] = DEFAULT_RULES_DIR,
    ultra_lod: Annotated[
        float | None,
        typer.Option("--ultra-lod", help="Optional sensitivity override for Xpert Ultra VAF LoD."),
    ] = None,
    xdr_lod: Annotated[
        float | None,
        typer.Option("--xdr-lod", help="Optional sensitivity override for Xpert XDR VAF LoD."),
    ] = None,
    companion_vcf: Annotated[
        Path | None,
        typer.Option(
            "--vcf",
            help="Optional companion VCF(.gz) to enrich variants with QUAL/BQ/MQ/strand metrics.",
        ),
    ] = None,
    include_filtered_vcf: Annotated[
        bool,
        typer.Option(
            "--include-filtered-vcf",
            help="Bypass VCF FILTER rejection and include non-PASS records with a warning.",
        ),
    ] = False,
) -> None:
    """Run a deterministic single-sample TBScape audit."""
    if not input_path.is_file():
        typer.echo(f"Input file not found: {input_path}", err=True)
        raise typer.Exit(code=2)
    if companion_vcf is not None and not companion_vcf.is_file():
        typer.echo(f"Companion VCF not found: {companion_vcf}", err=True)
        raise typer.Exit(code=2)
    for flag_name, val in (("--ultra-lod", ultra_lod), ("--xdr-lod", xdr_lod)):
        if val is not None and (not is_finite_float(val) or not (0.0 <= val <= 1.0)):
            typer.echo(f"{flag_name} must be a finite value between 0.0 and 1.0.", err=True)
            raise typer.Exit(code=2)

    try:
        bundle = load_rules_bundle(rules_dir)
    except RulesVerificationError as exc:
        typer.echo(f"Rules verification failed: {exc}", err=True)
        raise typer.Exit(code=3) from exc

    try:
        sample = _load_input_by_format(
            input_path, input_format, include_filtered_vcf=include_filtered_vcf
        )
        if companion_vcf is not None:
            sample = attach_vcf_quality_to_sample(
                sample,
                companion_vcf,
                rules=bundle,
                include_filtered_vcf=include_filtered_vcf,
            )
    except (InputParseError, OSError, EOFError, ValueError) as exc:
        typer.echo(f"Failed to parse input: {exc}", err=True)
        raise typer.Exit(code=4) from exc

    lod_overrides: dict[str, float] = {}
    if ultra_lod is not None:
        lod_overrides["xpert_mtb_rif_ultra"] = ultra_lod
    if xdr_lod is not None:
        lod_overrides["xpert_mtb_xdr"] = xdr_lod
    result = audit_sample_model(
        sample, rules=bundle, lod_overrides=lod_overrides or None
    )
    rendered = dumps_deterministic(result)

    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(rendered, encoding="utf-8")
        typer.echo(f"Wrote audit JSON to {output_path}")
    else:
        typer.echo(rendered, nl=False)


@app.command("batch")
def batch(
    input_dir: Annotated[
        Path,
        typer.Option("--input-dir", help="Directory containing sample JSON/VCF files."),
    ],
    output_csv: Annotated[
        Path,
        typer.Option("--output-csv", help="Destination master CSV path."),
    ],
    input_format: Annotated[
        str,
        typer.Option(
            "--format",
            "-f",
            help="Input format: json | tbprofiler | tbprofiler-txt | vcf.",
        ),
    ] = "json",
    snp_dists: Annotated[
        Path | None,
        typer.Option("--snp-dists", help="Optional pairwise core-SNP distance matrix TSV."),
    ] = None,
    mosdepth_dir: Annotated[
        Path | None,
        typer.Option("--mosdepth-dir", help="Optional directory containing mosdepth outputs."),
    ] = None,
    vcf_dir: Annotated[
        Path | None,
        typer.Option(
            "--vcf-dir",
            help="Optional directory of companion VCF(.gz) files for QUAL/BQ/MQ/strand enrichment.",
        ),
    ] = None,
    rules_dir: Annotated[
        Path,
        typer.Option("--rules-dir", help="Path to the checksum-locked rules directory."),
    ] = DEFAULT_RULES_DIR,
    allow_degraded_region_bed: Annotated[
        bool,
        typer.Option(
            "--allow-degraded-region-bed",
            help=(
                "Allow mosdepth regions.bed without per-base.bed "
                "(marks partial deletions degraded)."
            ),
        ),
    ] = False,
    include_filtered_vcf: Annotated[
        bool,
        typer.Option(
            "--include-filtered-vcf",
            help="Bypass VCF FILTER rejection and include non-PASS records with a warning.",
        ),
    ] = False,
) -> None:
    """Audit a directory of samples and emit the deterministic master CSV cohort table."""
    if not input_dir.is_dir():
        typer.echo(f"Input directory not found: {input_dir}", err=True)
        raise typer.Exit(code=2)
    if snp_dists is not None and not snp_dists.is_file():
        typer.echo(f"snp-dists matrix not found: {snp_dists}", err=True)
        raise typer.Exit(code=2)
    if mosdepth_dir is not None and not mosdepth_dir.is_dir():
        typer.echo(f"mosdepth directory not found: {mosdepth_dir}", err=True)
        raise typer.Exit(code=2)
    if vcf_dir is not None and not vcf_dir.is_dir():
        typer.echo(f"VCF directory not found: {vcf_dir}", err=True)
        raise typer.Exit(code=2)

    try:
        bundle = load_rules_bundle(rules_dir)
    except RulesVerificationError as exc:
        typer.echo(f"Rules verification failed: {exc}", err=True)
        raise typer.Exit(code=3) from exc

    fmt_lower = input_format.lower()
    if fmt_lower == "vcf":
        files = sorted(
            path
            for path in list(input_dir.glob("*.vcf")) + list(input_dir.glob("*.vcf.gz"))
            if path.is_file()
        )
        pattern = "*.vcf / *.vcf.gz"
    else:
        pattern = "*.txt" if fmt_lower == "tbprofiler-txt" else "*.json"
        files = sorted(path for path in input_dir.glob(pattern) if path.is_file())
    if not files:
        typer.echo(f"No {pattern} files found in {input_dir}", err=True)
        raise typer.Exit(code=2)

    del_cfg = bundle.thresholds["deletion_audit"]
    try:
        min_dists = parse_snp_dists_matrix(snp_dists) if snp_dists is not None else {}
        audits = []
        seen_ids: set[str] = set()
        dup_ids: set[str] = set()
        for path in files:
            safe_path = safe_child_path(input_dir, path.name)
            if safe_path is None:
                raise InputParseError(
                    f"Batch input escapes input directory (symlink rejected): {path.name}"
                )
            sample = _load_input_by_format(
                safe_path, input_format, include_filtered_vcf=include_filtered_vcf
            )
            eff_id = sample.metadata.accession_id or sample.sample_id
            if eff_id in seen_ids:
                dup_ids.add(eff_id)
            else:
                seen_ids.add(eff_id)
            if vcf_dir is not None:
                comp_vcf = find_companion_vcf(sample.sample_id, vcf_dir)
                if comp_vcf is not None:
                    sample = attach_vcf_quality_to_sample(
                        sample,
                        comp_vcf,
                        rules=bundle,
                        include_filtered_vcf=include_filtered_vcf,
                    )
            if mosdepth_dir is not None:
                sample = attach_mosdepth_to_sample(
                    sample,
                    mosdepth_dir=mosdepth_dir,
                    low_depth_ratio=float(del_cfg["low_depth_ratio"]),
                    complete_cds_fraction=float(del_cfg["complete_deletion_cds_fraction"]),
                    rules=bundle,
                    allow_degraded_region_bed=allow_degraded_region_bed,
                )
            cluster_tier = classify_transmission_cluster(min_dists.get(sample.sample_id), bundle)
            audits.append(
                audit_sample_model(
                    sample,
                    rules=bundle,
                    transmission_cluster_tier=cluster_tier,
                )
            )
    except (InputParseError, OSError, EOFError, ValueError) as exc:
        typer.echo(f"Failed to parse batch input: {exc}", err=True)
        raise typer.Exit(code=4) from exc

    if dup_ids:
        typer.echo(
            f"Warning: duplicate sample/accession IDs detected: {', '.join(sorted(dup_ids))}",
            err=True,
        )
    export_master_csv(audits, output_csv, rules=bundle)
    typer.echo(f"Exported {len(audits)} samples to {output_csv}")
