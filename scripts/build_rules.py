#!/usr/bin/env python3
"""Build checksum-locked TBScape biological rule files from NCBI RefSeq NC_000962.3.

This script enforces coordinate integrity directly from NCBI RefSeq GFF3/FASTA:
no approximate gene coordinates or strand signs are hardcoded in runtime code.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shutil
import sys
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
RULES_DIR = REPO_ROOT / "rules"
DEFAULT_CACHE_DIR = REPO_ROOT / ".cache" / "refseq"

REFSEQ_GFF_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/"
    "GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.gff.gz"
)
REFSEQ_FNA_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/"
    "GCF_000195955.2_ASM19595v2/GCF_000195955.2_ASM19595v2_genomic.fna.gz"
)
REFSEQ_EXPECTED_SHA256: dict[str, str] = {
    "NC_000962.3.gff.gz": "fbd1a13d212e1d042059de7e44dfe5d7dbd96bcc71a53f2e5040ea0e50a4a2ed",
    "NC_000962.3.fna.gz": "35911742cea55cd556d54948f56e3efa757e40d44e18ebc8742cacc59b2a976e",
}

CANONICAL_CHROM = "NC_000962.3"

# Curated core panel keyed by RefSeq locus_tag (exact coordinates parsed from GFF3).
CORE_LOCI_SPECS: list[dict[str, Any]] = [
    {"gene": "rpoB", "locus_tag": "Rv0667", "role": "essential_target", "drugs": ["rifampicin"]},
    {"gene": "rpoC", "locus_tag": "Rv0668", "role": "compensatory", "drugs": ["rifampicin"]},
    {"gene": "rpoA", "locus_tag": "Rv3457c", "role": "compensatory", "drugs": ["rifampicin"]},
    {"gene": "katG", "locus_tag": "Rv1908c", "role": "prodrug_activator", "drugs": ["isoniazid"]},
    {
        "gene": "fabG1",
        "locus_tag": "Rv1483",
        "role": "operon_promoter",
        "drugs": ["isoniazid", "ethionamide"],
    },
    {
        "gene": "inhA",
        "locus_tag": "Rv1484",
        "role": "essential_target",
        "drugs": ["isoniazid", "ethionamide"],
    },
    {"gene": "ahpC", "locus_tag": "Rv2428", "role": "compensatory", "drugs": ["isoniazid"]},
    {
        "gene": "pncA",
        "locus_tag": "Rv2043c",
        "role": "prodrug_activator",
        "drugs": ["pyrazinamide"],
    },
    {"gene": "ethA", "locus_tag": "Rv3854c", "role": "prodrug_activator", "drugs": ["ethionamide"]},
    {"gene": "gid", "locus_tag": "Rv3919c", "role": "prodrug_activator", "drugs": ["streptomycin"]},
    {
        "gene": "gyrA",
        "locus_tag": "Rv0006",
        "role": "essential_target",
        "drugs": ["fluoroquinolones"],
    },
    {
        "gene": "gyrB",
        "locus_tag": "Rv0005",
        "role": "essential_target",
        "drugs": ["fluoroquinolones"],
    },
    {
        "gene": "rrs",
        "locus_tag": "Rvnr01",
        "role": "rrna_target",
        "drugs": ["amikacin", "kanamycin", "capreomycin", "streptomycin"],
    },
    {
        "gene": "eis",
        "locus_tag": "Rv2416c",
        "role": "promoter_modifier",
        "drugs": ["kanamycin", "amikacin"],
    },
    {"gene": "tlyA", "locus_tag": "Rv1694", "role": "prodrug_activator", "drugs": ["capreomycin"]},
    {
        "gene": "Rv0678",
        "locus_tag": "Rv0678",
        "role": "efflux_repressor",
        "drugs": ["bedaquiline", "clofazimine"],
    },
    {
        "gene": "mmpS5",
        "locus_tag": "Rv0677c",
        "role": "efflux_pump",
        "drugs": ["bedaquiline", "clofazimine"],
    },
    {
        "gene": "mmpL5",
        "locus_tag": "Rv0676c",
        "role": "efflux_pump",
        "drugs": ["bedaquiline", "clofazimine"],
    },
    {"gene": "atpE", "locus_tag": "Rv1305", "role": "essential_target", "drugs": ["bedaquiline"]},
    {
        "gene": "pepQ",
        "locus_tag": "Rv2535c",
        "role": "modifier",
        "drugs": ["bedaquiline", "clofazimine"],
    },
    {
        "gene": "Rv1979c",
        "locus_tag": "Rv1979c",
        "role": "modifier",
        "drugs": ["clofazimine", "bedaquiline"],
    },
    {"gene": "rplC", "locus_tag": "Rv0701", "role": "essential_target", "drugs": ["linezolid"]},
    {"gene": "rrl", "locus_tag": "Rvnr02", "role": "rrna_target", "drugs": ["linezolid"]},
    {
        "gene": "ddn",
        "locus_tag": "Rv3547",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
    {
        "gene": "fbiA",
        "locus_tag": "Rv3261",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
    {
        "gene": "fbiB",
        "locus_tag": "Rv3262",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
    {
        "gene": "fbiC",
        "locus_tag": "Rv1173",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
    {
        "gene": "fbiD",
        "locus_tag": "Rv2983",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
    {
        "gene": "fgd1",
        "locus_tag": "Rv0407",
        "role": "prodrug_activator",
        "drugs": ["pretomanid", "delamanid"],
    },
]

MASK_NAME_RE = re.compile(
    r"^(PE(\d+|_|-)|PPE(\d+|_|-)|IS\d+|ISRv\d*|REP(\d+|_|-)|MIRU\d*)", re.IGNORECASE
)
MASK_PRODUCT_RE = re.compile(
    r"(transposase|integrase|\bphage\b|PE-PGRS|PPE family|PE family)", re.IGNORECASE
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def download_if_missing(
    url: str,
    dest: Path,
    expected_sha256: str | None = None,
    timeout: int = 60,
) -> Path:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme != "https":
        raise ValueError(f"Refusing non-HTTPS download URL: {url!r}")
    if dest.exists():
        if expected_sha256 is not None:
            actual = sha256_file(dest)
            if actual != expected_sha256:
                raise ValueError(
                    f"SHA-256 mismatch for cached {dest.name}: "
                    f"expected {expected_sha256}, got {actual}"
                )
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url} -> {dest}")
    tmp_path: Path | None = None
    try:
        with (
            urllib.request.urlopen(url, timeout=timeout) as response,  # noqa: S310
            tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as tmp,
        ):
            tmp_path = Path(tmp.name)
            shutil.copyfileobj(response, tmp)
        if expected_sha256 is not None:
            actual = sha256_file(tmp_path)
            if actual != expected_sha256:
                raise ValueError(
                    f"SHA-256 mismatch for downloaded {dest.name}: "
                    f"expected {expected_sha256}, got {actual}"
                )
        tmp_path.replace(dest)
        tmp_path = None
    finally:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
    return dest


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
                # Prefer CDS/rRNA boundaries over gene wrapper when available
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
        rel_s = (start - 1) * 3 + 1
        rel_e = end * 3
    elif coord_type in ("upstream_nt", "transcript_nt"):
        rel_s = start
        rel_e = end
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
        "bundle_version": "2027.01.1",
        "reference_accession": CANONICAL_CHROM,
        "files_sha256": files,
    }
    (rules_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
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
        tag = spec["locus_tag"]
        gene = spec["gene"]
        rec = gene_records[tag]
        entry = {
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
        loci_out[gene] = entry

        flank = args.flank_bp
        up_start = max(1, rec["start"] - flank)
        dn_end = min(genome_len, rec["end"] + flank)
        bed_rows.append((up_start - 1, dn_end, f"{gene}|{tag}"))
        cds_bed_rows.append((rec["start"] - 1, rec["end"], f"{gene}|{tag}"))

        genomic_seq = genome_seq[up_start - 1 : dn_end]
        cds_forward = genome_seq[rec["start"] - 1 : rec["end"]]
        cds_oriented = cds_forward if rec["strand"] == "+" else revcomp(cds_forward)
        loci_seqs[gene] = {
            "chrom": rec["chrom"],
            "strand": rec["strand"],
            "cds_start_1based": rec["start"],
            "cds_end_1based": rec["end"],
            "window_start_1based": up_start,
            "window_end_1based": dn_end,
            "cds_seq_oriented": cds_oriented,
            "window_seq_plus": genomic_seq,
        }

    # Resolve diagnostic panel genomic intervals and store alongside gene-relative specs.
    diag_path = RULES_DIR / "diagnostic_panels.yaml"
    diag_data = yaml.safe_load(diag_path.read_text(encoding="utf-8"))
    for assay in diag_data["assays"].values():
        for target in assay["targets"]:
            locus = loci_out[target["gene"]]
            gs, ge = project_window_to_genomic(
                locus, target["coord_type"], int(target["start"]), int(target["end"])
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
        json.dumps(loci_seqs, indent=2, sort_keys=True) + "\n", encoding="utf-8"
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
