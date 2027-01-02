"""Lightweight offline Streamlit interface for TBScape sample auditing.

Install optional UI dependencies with `uv sync --extra ui` and launch with:
    uv run streamlit run app/streamlit_app.py
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import streamlit as st

from tbscape.cohort_exporter import audit_to_master_row, render_master_csv
from tbscape.engine import audit_sample_model, dumps_deterministic
from tbscape.parsers import (
    InputParseError,
    parse_tbprofiler_json,
    parse_tbscape_json,
    parse_vcf_file,
)
from tbscape.rules_loader import load_rules_bundle
from tbscape.security import sanitize_filename_stem
from tbscape.tbprofiler_txt import parse_tbprofiler_txt

MAX_UPLOAD_BYTES = 50 * 1024 * 1024  # 50 MiB per uploaded file
MAX_TOTAL_UPLOAD_BYTES = 250 * 1024 * 1024  # 250 MiB aggregate batch ceiling
MAX_UPLOAD_FILES = 200
_ALLOWED_SUFFIXES = {".json", ".txt", ".vcf", ".vcf.gz"}


def _safe_suffix(filename: str) -> str:
    lower = Path(filename).name.lower()
    if lower.endswith(".vcf.gz"):
        return ".vcf.gz"
    suffix = Path(lower).suffix
    return suffix if suffix in _ALLOWED_SUFFIXES else ".tmp"


def _deduplicate_sample_id(base_id: str, seen: set[str]) -> str:
    if base_id not in seen:
        seen.add(base_id)
        return base_id
    idx = 2
    while f"{base_id}_{idx}" in seen:
        idx += 1
    unique = f"{base_id}_{idx}"
    seen.add(unique)
    return unique


def _parse_uploaded(filename: str, content: bytes, fmt: str):
    if len(content) > MAX_UPLOAD_BYTES:
        raise InputParseError(
            f"Uploaded file exceeds maximum allowed size ({MAX_UPLOAD_BYTES // (1024 * 1024)} MiB)."
        )
    suffix = _safe_suffix(filename)
    with tempfile.NamedTemporaryFile(delete=False, suffix=suffix) as tmp:
        tmp.write(content)
        tmp_path = Path(tmp.name)
    try:
        if fmt == "tbprofiler":
            return parse_tbprofiler_json(tmp_path)
        if fmt == "tbprofiler-txt":
            return parse_tbprofiler_txt(tmp_path)
        if fmt == "vcf":
            return parse_vcf_file(tmp_path)
        return parse_tbscape_json(tmp_path)
    except (InputParseError, OSError, ValueError) as exc:
        # Scrub temporary host filesystem path from UI-facing error messages.
        cleaned = str(exc).replace(str(tmp_path), Path(filename).name)
        raise InputParseError(cleaned) from exc
    finally:
        tmp_path.unlink(missing_ok=True)


def main() -> None:
    st.set_page_config(page_title="TBScape Auditor", layout="wide")
    st.title("TBScape: MTBC WGS Diagnostic-Escape and Epistasis Auditor")
    st.caption(
        "Research and surveillance audit tool only. Does not replace phenotypic DST or direct "
        "patient prescribing."
    )

    bundle = load_rules_bundle()
    st.sidebar.markdown(f"**Rules bundle:** `{bundle.bundle_version}`")
    st.sidebar.markdown(f"**Manifest SHA-256:** `{bundle.short_sha256}`")
    fmt = st.sidebar.selectbox(
        "Input format",
        options=["tbprofiler", "tbprofiler-txt", "json", "vcf"],
        index=0,
    )
    uploaded = st.file_uploader(
        "Upload one or more TB-Profiler JSON/TXT, TBScape JSON, or VCF files",
        accept_multiple_files=True,
    )

    if not uploaded:
        st.info("Upload sample files above to run an offline deterministic TBScape audit.")
        return

    if len(uploaded) > MAX_UPLOAD_FILES:
        st.error(f"Batch exceeds maximum allowed file count ({MAX_UPLOAD_FILES}).")
        return

    audits = []
    errors = []
    seen_ids: set[str] = set()
    total_bytes = 0
    for item in uploaded:
        safe_name = Path(item.name).name
        content = item.getvalue()
        total_bytes += len(content)
        if total_bytes > MAX_TOTAL_UPLOAD_BYTES:
            st.error(
                "Batch exceeds maximum aggregate upload size "
                f"({MAX_TOTAL_UPLOAD_BYTES // (1024 * 1024)} MiB)."
            )
            return
        safe_id = _deduplicate_sample_id(sanitize_filename_stem(safe_name), seen_ids)
        try:
            sample = _parse_uploaded(safe_name, content, fmt)
            sample = sample.model_copy(update={"sample_id": safe_id})
            sample.metadata.accession_id = safe_id
            audits.append(audit_sample_model(sample, rules=bundle))
        except (InputParseError, OSError, ValueError) as exc:
            errors.append(f"{safe_name}: {exc}")

    for msg in errors:
        st.error(msg)

    if not audits:
        return

    rows = [audit_to_master_row(audit, rules=bundle) for audit in audits]
    rows.sort(key=lambda r: str(r["accession_id"]))

    c1, c2, c3, c4, c5, c6 = st.columns(6)
    c1.metric("Samples audited", len(audits))
    c2.metric("QC PASS", sum(1 for a in audits if a["qc_status"] == "PASS"))
    c3.metric("Xpert escape flag", sum(1 for a in audits if a["xpert_escape_flag"] == 1))
    c4.metric(
        "Probe dropout flag",
        sum(1 for a in audits if a.get("xpert_probe_dropout_flag", 0) == 1),
    )
    c5.metric(
        "BPaLM blind-spot",
        sum(1 for a in audits if a["bpalm_xdr_blind_spot_flag"] == 1),
    )
    c6.metric(
        "DR profile ambiguous",
        sum(1 for a in audits if a.get("dr_profile_ambiguity_flags")),
    )
    degraded = sum(
        1
        for a in audits
        if a.get("deletion_audit_status") != "FULL_PER_BASE"
    )
    if degraded:
        st.warning(
            f"{degraded} sample(s) do not have FULL_PER_BASE deletion auditing "
            "(inspect deletion_audit_status in the table below)."
        )

    st.subheader("Cohort Audit Summary")
    st.dataframe(rows, use_container_width=True)

    csv_text = render_master_csv(audits, rules=bundle)
    st.download_button(
        label="Download Master CSV",
        data=csv_text.encode("utf-8"),
        file_name="tbscape_master.csv",
        mime="text/csv",
    )

    selected = st.selectbox("Inspect sample JSON", [a["sample_id"] for a in audits])
    chosen = next(a for a in audits if a["sample_id"] == selected)
    st.code(dumps_deterministic(chosen), language="json")


if __name__ == "__main__":
    main()
