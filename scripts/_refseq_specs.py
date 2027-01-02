"""Static H37Rv core locus specs and HTTPS-only bounded download helper."""

from __future__ import annotations

import hashlib
import tempfile
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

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
MAX_DOWNLOAD_BYTES = 100 * 1024 * 1024  # 100 MiB streaming download ceiling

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
        "drugs": ["levofloxacin", "moxifloxacin"],
    },
    {
        "gene": "gyrB",
        "locus_tag": "Rv0005",
        "role": "essential_target",
        "drugs": ["levofloxacin", "moxifloxacin"],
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


class _HttpsOnlyRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Reject HTTP redirects that downgrade away from HTTPS."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urllib.parse.urlparse(newurl).scheme != "https":
            raise ValueError(f"Refusing non-HTTPS redirect target: {newurl!r}")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_if_missing(
    url: str,
    dest: Path,
    expected_sha256: str | None = None,
    timeout: int = 60,
    max_bytes: int = MAX_DOWNLOAD_BYTES,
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
    opener = urllib.request.build_opener(_HttpsOnlyRedirectHandler())
    tmp_path: Path | None = None
    try:
        with (
            opener.open(url, timeout=timeout) as response,
            tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as tmp,
        ):
            tmp_path = Path(tmp.name)
            total = 0
            while chunk := response.read(65536):
                total += len(chunk)
                if total > max_bytes:
                    raise ValueError(
                        f"Download exceeded maximum allowed size ({max_bytes} bytes): {url!r}"
                    )
                tmp.write(chunk)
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
