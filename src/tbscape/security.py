"""Shared pure-stdlib security helpers for path, numeric, CSV, and bounded-read safety."""

from __future__ import annotations

import gzip
import math
import re
import zlib
from collections.abc import Iterator
from pathlib import Path
from typing import Any

MAX_TEXT_BYTES = 100 * 1024 * 1024  # 100 MiB for plain JSON/TXT/VCF/summary/region inputs
MAX_GZIP_DECOMPRESSED_BYTES = 512 * 1024 * 1024  # 512 MiB ceiling for streaming .gz inputs
MAX_SAMPLE_ID_LEN = 200

_FORMULA_PREFIXES = ("=", "+", "@", "\t", "\r")
_SAFE_STEM_RE = re.compile(r"[^A-Za-z0-9._-]+")
_NUMERIC_LITERAL_RE = re.compile(r"^-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


class InputParseError(ValueError):
    """Raised when an input file is corrupt or unparseable (CLI exit code 4)."""


def validate_sample_id(sample_id: str) -> str:
    """Reject empty, hidden, control-char, oversized, or path-traversal sample IDs."""
    cleaned = sample_id.strip()
    if not cleaned:
        raise ValueError("Sample identifier must not be empty.")
    if len(cleaned) > MAX_SAMPLE_ID_LEN:
        raise ValueError(
            f"Sample identifier exceeds maximum length ({MAX_SAMPLE_ID_LEN} chars)."
        )
    if any(ord(ch) < 32 or ord(ch) == 127 for ch in cleaned):
        raise ValueError(f"Sample identifier contains control character: {sample_id!r}")
    if "/" in cleaned or "\\" in cleaned or ".." in cleaned or cleaned.startswith("."):
        raise ValueError(f"Unsafe sample identifier rejected: {sample_id!r}")
    return cleaned


def sanitize_filename_stem(filename: str) -> str:
    """Produce a safe single-segment identifier from an uploaded filename."""
    raw_name = Path(filename).name
    stem = raw_name[:-7] if raw_name.lower().endswith(".vcf.gz") else Path(raw_name).stem
    sanitized = _SAFE_STEM_RE.sub("_", stem).strip("._-")
    return (sanitized[:MAX_SAMPLE_ID_LEN].strip("._-")) or "sample"


def safe_child_path(base_dir: Path, *rel_parts: str) -> Path | None:
    """Join relative path parts beneath base_dir and reject any traversal outside it."""
    if not rel_parts:
        return None
    for part in rel_parts:
        if not part or "\x00" in part or "/" in part or "\\" in part or part in (".", ".."):
            return None
        if ".." in part:
            return None
    try:
        resolved_base = base_dir.resolve()
        candidate = base_dir.joinpath(*rel_parts).resolve()
        if not candidate.is_relative_to(resolved_base):
            return None
        return candidate
    except OSError:
        return None


def is_finite_float(value: float) -> bool:
    """Return True when value is a finite IEEE-754 floating-point number."""
    return math.isfinite(value)


def sanitize_csv_cell(value: Any) -> Any:
    """Neutralize spreadsheet formula prefixes (CWE-1236) while keeping numbers intact."""
    if not isinstance(value, str) or not value:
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


def read_text_bounded(
    path: Path,
    max_bytes: int = MAX_TEXT_BYTES,
    errors: str = "strict",
) -> str:
    """Read a plain-text file directly with an upper byte bound (FIFO/TOCTOU safe)."""
    with path.open("rb") as handle:
        data = handle.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise ValueError(
            f"Input file {path.name} exceeds maximum allowed size ({max_bytes} bytes)."
        )
    return data.decode("utf-8", errors=errors)


def iter_lines_bounded(
    path: Path,
    max_bytes: int = MAX_GZIP_DECOMPRESSED_BYTES,
    errors: str = "replace",
) -> Iterator[str]:
    """Stream lines from a plain or .gz file while bounding total bytes read."""
    is_gz = path.suffix.lower() == ".gz"
    limit = max_bytes if is_gz else min(max_bytes, MAX_TEXT_BYTES)
    total_bytes = 0
    try:
        if is_gz:
            with gzip.open(path, "rb") as handle:
                for raw_line in handle:
                    total_bytes += len(raw_line)
                    if total_bytes > limit:
                        raise ValueError(
                            f"Decompressed input {path.name} exceeds maximum allowed size "
                            f"({limit} bytes)."
                        )
                    yield raw_line.decode("utf-8", errors=errors)
        else:
            with path.open("rb") as handle:
                for raw_line in handle:
                    total_bytes += len(raw_line)
                    if total_bytes > limit:
                        raise ValueError(
                            f"Input file {path.name} exceeds maximum allowed size ({limit} bytes)."
                        )
                    yield raw_line.decode("utf-8", errors=errors)
    except (gzip.BadGzipFile, zlib.error, EOFError) as exc:
        raise ValueError(f"Corrupt gzip stream in {path.name}: {exc}") from exc
