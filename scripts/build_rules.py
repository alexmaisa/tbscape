#!/usr/bin/env python3
"""Build checksum-locked TBScape biological rule files from NCBI RefSeq NC_000962.3.

This script enforces coordinate integrity directly from NCBI RefSeq GFF3/FASTA:
no approximate gene coordinates or strand signs are hardcoded in runtime code.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import sys
from pathlib import Path
from typing import Any

import yaml

_SCRIPTS_DIR = str(Path(__file__).resolve().parent)
if _SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, _SCRIPTS_DIR)

from _refseq_specs import (  # noqa: E402
    CORE_LOCI_SPECS,
    REFSEQ_EXPECTED_SHA256,
    REFSEQ_FNA_URL,
    REFSEQ_GFF_URL,
    download_if_missing,
    sha256_file,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
RULES_DIR = REPO_ROOT / "rules"
DEFAULT_CACHE_DIR = REPO_ROOT / ".cache" / "refseq"
CANONICAL_CHROM = "NC_000962.3"

MASK_NAME_RE = re.compile(
    r"^(PE(\d+|_|-)|PPE(\d+|_|-)|IS\d+|ISRv\d*|REP(\d+|_|-)|MIRU\d*)", re.IGNORECASE
)
MASK_PRODUCT_RE = re.compile(
    r"(transposase|integrase|\bphage\b|PE-PGRS|PPE family|PE family)", re.IGNORECASE
)


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def parse_gff_attrs(raw: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in raw.strip().split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            attrs[key] = val
    return attrs


def parse_refseq_gff3(
    gff_path: Path,
) -> tuple[dict[str, dict[str, Any]], list[tuple[int, int, str]]]:
    wanted_tags = {spec["locus_tag"] for spec in CORE_LOCI_SPECS}
    gene_records: dict[str, dict[str, Any]] = {}
    mask_intervals: list[tuple[int, int, str]] = []

    with open_text(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _source, feat_type, start_s, end_s, _score, strand, _phase, attr_s = parts
            if chrom != CANONICAL_CHROM:
                continue
            start, end = int(start_s), int(end_s)
            attrs = parse_gff_attrs(attr_s)
            locus_tag = attrs.get("locus_tag", "")
            gene_name = attrs.get("gene", attrs.get("Name", ""))
            product = attrs.get("product", "")

            if feat_type in ("gene", "CDS", "rRNA") and locus_tag in wanted_tags:
                existing = gene_records.get(locus_tag)
                if existing is None or (
                    feat_type in ("CDS", "rRNA") and existing["feature"] == "gene"
                ):
                    gene_records[locus_tag] = {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "feature": feat_type,
                        "length_bp": end - start + 1,
                        "refseq_gene_name": gene_name,
                        "product": product,
                    }

            is_mask_feature = feat_type in ("mobile_genetic_element", "repeat_region") or (
                feat_type in ("gene", "CDS")
                and (MASK_NAME_RE.search(gene_name) or MASK_PRODUCT_RE.search(product))
            )
            if is_mask_feature:
                label = gene_name or locus_tag or feat_type
                mask_intervals.append((start, end, label))

    missing = sorted(wanted_tags - set(gene_records))
    if missing:
        raise RuntimeError(f"Missing locus tags in GFF3: {missing}")

    mask_intervals.sort(key=lambda item: (item[0], item[1]))
    merged_masks: list[tuple[int, int, str]] = []
    for start, end, label in mask_intervals:
        if merged_masks and start <= merged_masks[-1][1] + 1:
            prev_s, prev_e, prev_l = merged_masks[-1]
            merged_masks[-1] = (prev_s, max(prev_e, end), prev_l)
        else:
            merged_masks.append((start, end, label))

    return gene_records, merged_masks


def load_reference_fasta(fna_path: Path) -> str:
    chunks: list[str] = []
    in_target = False
    with open_text(fna_path) as fh:
        for line in fh:
            if line.startswith(">"):
                header = line[1:].strip().split()[0]
                in_target = header == CANONICAL_CHROM
                continue
            if in_target:
                chunks.append(line.strip().upper())
    seq = "".join(chunks)
    if not seq:
        raise RuntimeError(f"Chromosome {CANONICAL_CHROM} not found in FASTA: {fna_path}")
    return seq


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def project_window_to_genomic(
    locus: dict[str, Any], coord_type: str, start: int, end: int
) -> tuple[int, int]:
    """Convert gene-relative codon/promoter/transcript coordinates to 1-based NC_000962.3."""
    g_start = int(locus["start"])
    g_end = int(locus["end"])
    strand = str(locus["strand"])

    if coord_type == "codon":
        rel_s, rel_e = (start - 1) * 3 + 1, end * 3
    elif coord_type in ("upstream_nt", "transcript_nt"):
        rel_s, rel_e = start, end
    else:
        raise ValueError(f"Unsupported coord_type: {coord_type}")

    if strand == "+":
        if coord_type == "upstream_nt":
            return g_start + rel_s, g_start + rel_e
        return g_start + rel_s - 1, g_start + rel_e - 1
    if strand == "-":
        if coord_type == "upstream_nt":
            return g_end - rel_e, g_end - rel_s
        return g_end - rel_e + 1, g_end - rel_s + 1
    raise ValueError(f"Unexpected strand {strand!r} for {locus}")


def write_manifest(rules_dir: Path) -> None:
    files: dict[str, str] = {}
    for path in sorted(rules_dir.iterdir()):
        if path.is_file() and path.name != "manifest.json":
            files[path.name] = sha256_file(path)
    manifest = {
        "bundle_version": "2027.01.2",
        "reference_accession": CANONICAL_CHROM,
        "files_sha256": files,
    }
    (rules_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Build checksum-locked TBScape rules bundle.")
    parser.add_argument("--gff3", type=Path, help="Local NC_000962.3 GFF3 (.gff or .gff.gz)")
    parser.add_argument("--fasta", type=Path, help="Local NC_000962.3 FASTA (.fna or .fna.gz)")
    parser.add_argument("--who-catalogue", type=Path, help="Optional WHO Catalogue v3/v2 TSV/CSV")
    parser.add_argument(
        "--who-catalogue-version",
        choices=("v3", "v2"),
        default="v3",
        help="Target filename version for --who-catalogue (default: v3).",
    )
    parser.add_argument("--flank-bp", type=int, default=1000)
    args = parser.parse_args()

    RULES_DIR.mkdir(parents=True, exist_ok=True)
    gff_path = args.gff3 or download_if_missing(
        REFSEQ_GFF_URL,
        DEFAULT_CACHE_DIR / "NC_000962.3.gff.gz",
        expected_sha256=REFSEQ_EXPECTED_SHA256["NC_000962.3.gff.gz"],
    )
    fna_path = args.fasta or download_if_missing(
        REFSEQ_FNA_URL,
        DEFAULT_CACHE_DIR / "NC_000962.3.fna.gz",
        expected_sha256=REFSEQ_EXPECTED_SHA256["NC_000962.3.fna.gz"],
    )

    gene_records, merged_masks = parse_refseq_gff3(gff_path)
    genome_seq = load_reference_fasta(fna_path)
    genome_len = len(genome_seq)

    loci_out: dict[str, dict[str, Any]] = {}
    loci_seqs: dict[str, dict[str, Any]] = {}
    bed_rows: list[tuple[int, int, str]] = []
    cds_bed_rows: list[tuple[int, int, str]] = []

    for spec in CORE_LOCI_SPECS:
        tag, gene = spec["locus_tag"], spec["gene"]
        rec = gene_records[tag]
        loci_out[gene] = {
            "gene": gene,
            "locus_tag": tag,
            "chrom": rec["chrom"],
            "start": rec["start"],
            "end": rec["end"],
            "strand": rec["strand"],
            "length_bp": rec["length_bp"],
            "feature": rec["feature"],
            "role": spec["role"],
            "drugs": spec["drugs"],
        }

        up_start = max(1, rec["start"] - args.flank_bp)
        dn_end = min(genome_len, rec["end"] + args.flank_bp)
        bed_rows.append((up_start - 1, dn_end, f"{gene}|{tag}"))
        cds_bed_rows.append((rec["start"] - 1, rec["end"], f"{gene}|{tag}"))

        cds_forward = genome_seq[rec["start"] - 1 : rec["end"]]
        loci_seqs[gene] = {
            "chrom": rec["chrom"],
            "strand": rec["strand"],
            "cds_start_1based": rec["start"],
            "cds_end_1based": rec["end"],
            "window_start_1based": up_start,
            "window_end_1based": dn_end,
            "cds_seq_oriented": cds_forward if rec["strand"] == "+" else revcomp(cds_forward),
            "window_seq_plus": genome_seq[up_start - 1 : dn_end],
        }

    diag_path = RULES_DIR / "diagnostic_panels.yaml"
    diag_data = yaml.safe_load(diag_path.read_text(encoding="utf-8"))
    for assay in diag_data["assays"].values():
        for target in assay["targets"]:
            gs, ge = project_window_to_genomic(
                loci_out[target["gene"]],
                target["coord_type"],
                int(target["start"]),
                int(target["end"]),
            )
            target["genomic_chrom"] = CANONICAL_CHROM
            target["genomic_start_1based"] = gs
            target["genomic_end_1based"] = ge
    diag_path.write_text(yaml.safe_dump(diag_data, sort_keys=False), encoding="utf-8")

    loci_yaml = {
        "schema_version": "1.0.0",
        "reference_accession": CANONICAL_CHROM,
        "genome_length_bp": genome_len,
        "flank_bp": args.flank_bp,
        "loci": loci_out,
    }
    (RULES_DIR / "mtb_loci_h37rv.yaml").write_text(
        yaml.safe_dump(loci_yaml, sort_keys=False), encoding="utf-8"
    )

    bed_rows.sort(key=lambda item: (item[0], item[1], item[2]))
    (RULES_DIR / "mtb_loci_h37rv.bed").write_text(
        "".join(f"{CANONICAL_CHROM}\t{s}\t{e}\t{name}\n" for s, e, name in bed_rows),
        encoding="utf-8",
    )

    cds_bed_rows.sort(key=lambda item: (item[0], item[1], item[2]))
    (RULES_DIR / "mtb_loci_cds_h37rv.bed").write_text(
        "".join(f"{CANONICAL_CHROM}\t{s}\t{e}\t{name}\n" for s, e, name in cds_bed_rows),
        encoding="utf-8",
    )

    (RULES_DIR / "mask_regions_h37rv.bed").write_text(
        "".join(f"{CANONICAL_CHROM}\t{s - 1}\t{e}\t{label}\n" for s, e, label in merged_masks),
        encoding="utf-8",
    )

    (RULES_DIR / "mtb_loci_seqs.json").write_text(
        json.dumps(loci_seqs, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )

    if args.who_catalogue:
        dest_name = (
            "who_catalogue_v2.tsv.gz"
            if args.who_catalogue_version == "v2" or "v2" in args.who_catalogue.name.lower()
            else "who_catalogue_v3.tsv.gz"
        )
        dest = RULES_DIR / dest_name
        if args.who_catalogue.suffix == ".gz":
            shutil.copy2(args.who_catalogue, dest)
        else:
            with args.who_catalogue.open("rb") as src, gzip.open(dest, "wb") as out:
                shutil.copyfileobj(src, out)

    write_manifest(RULES_DIR)
    print(
        f"Built rules for {len(loci_out)} core loci and {len(merged_masks)} masked regions "
        f"(genome length {genome_len:,} bp). Manifest updated."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
