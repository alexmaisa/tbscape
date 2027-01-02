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

_FORMULA_PREFIXES = ("=", "+", "@", "\t", "\r")
_SAFE_STEM_RE = re.compile(r"[^A-Za-z0-9._-]+")
_NUMERIC_LITERAL_RE = re.compile(r"^-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?$")


def validate_sample_id(sample_id: str) -> str:
    """Reject empty, hidden, NUL-containing, or path-traversal sample identifiers."""
    cleaned = sample_id.strip()
    if not cleaned:
        raise ValueError("Sample identifier must not be empty.")
    if "\x00" in cleaned:
        raise ValueError(f"Sample identifier contains NUL byte: {sample_id!r}")
    if "/" in cleaned or "\\" in cleaned or ".." in cleaned or cleaned.startswith("."):
        raise ValueError(f"Unsafe sample identifier rejected: {sample_id!r}")
    return cleaned


def sanitize_filename_stem(filename: str) -> str:
    """Produce a safe single-segment identifier from an uploaded filename."""
    raw_stem = Path(filename).name
    stem = Path(raw_stem).stem
    sanitized = _SAFE_STEM_RE.sub("_", stem).strip("._-")
    return sanitized or "sample"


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
    if value.startswith("-") and not _NUMERIC_LITERAL_RE.match(value):
        return "'" + value
    return value


def read_text_bounded(
    path: Path,
    max_bytes: int = MAX_TEXT_BYTES,
    errors: str = "strict",
) -> str:
    """Read a plain-text file enforcing an upper byte limit before full load."""
    size = path.stat().st_size
    if size > max_bytes:
        raise ValueError(
            f"Input file {path.name} exceeds maximum allowed size ({max_bytes} bytes)."
        )
    data = path.read_bytes()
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
