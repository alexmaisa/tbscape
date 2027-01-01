"""Lightweight offline Streamlit interface for TBScape sample auditing.

Install optional UI dependencies with `uv sync --extra ui` and launch with:
    uv run streamlit run app/streamlit_app.py
"""

from __future__ import annotations

import csv
import io
import tempfile
from pathlib import Path

import streamlit as st

from tbscape.cohort_exporter import MASTER_CSV_COLUMNS, audit_to_master_row
from tbscape.engine import audit_sample_model, dumps_deterministic
from tbscape.parsers import (
    InputParseError,
    parse_tbprofiler_json,
    parse_tbscape_json,
    parse_vcf_file,
)
from tbscape.rules_loader import load_rules_bundle
from tbscape.tbprofiler_txt import parse_tbprofiler_txt


def _parse_uploaded(filename: str, content: bytes, fmt: str):
    suffix = Path(filename).suffix or ".tmp"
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

    audits = []
    errors = []
    for item in uploaded:
        try:
            sample = _parse_uploaded(item.name, item.getvalue(), fmt)
            sample = sample.model_copy(update={"sample_id": Path(item.name).stem})
            sample.metadata.accession_id = Path(item.name).stem
            audits.append(audit_sample_model(sample, rules=bundle))
        except InputParseError as exc:
            errors.append(f"{item.name}: {exc}")

    for msg in errors:
        st.error(msg)

    if not audits:
        return

    rows = [audit_to_master_row(audit, rules=bundle) for audit in audits]
    rows.sort(key=lambda r: str(r["accession_id"]))

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Samples audited", len(audits))
    c2.metric("QC PASS", sum(1 for a in audits if a["qc_status"] == "PASS"))
    c3.metric("Xpert escape flag", sum(1 for a in audits if a["xpert_escape_flag"] == 1))
    c4.metric(
        "BPaLM blind-spot (G1/2/LoF)",
        sum(1 for a in audits if a["bpalm_xdr_blind_spot_flag"] == 1),
    )

    st.subheader("Cohort Audit Summary")
    st.dataframe(rows, use_container_width=True)

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=MASTER_CSV_COLUMNS)
    writer.writeheader()
    writer.writerows(rows)
    st.download_button(
        label="Download Master CSV",
        data=buf.getvalue().encode("utf-8"),
        file_name="tbscape_master.csv",
        mime="text/csv",
    )

    selected = st.selectbox("Inspect sample JSON", [a["sample_id"] for a in audits])
    chosen = next(a for a in audits if a["sample_id"] == selected)
    st.code(dumps_deterministic(chosen), language="json")


if __name__ == "__main__":
    main()
