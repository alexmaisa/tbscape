"""Deterministic cohort exporter for tbscape_master.csv."""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any

from tbscape._clinical import is_active_deletion
from tbscape.epistasis_engine import NON_CALLABLE_TIERS, RESISTANCE_CALLS
from tbscape.models import DeletionCall
from tbscape.rules_loader import RulesBundle
from tbscape.security import sanitize_csv_cell

MASTER_CSV_COLUMNS: list[str] = [
    "accession_id",
    "bioproject_id",
    "collection_year",
    "era_group",
    "region",
    "province_city",
    "sequencing_platform",
    "qc_depth_mean",
    "qc_depth_median",
    "qc_status",
    "qc_pass_flag",
    "deletion_audit_status",
    "lineage",
    "sublineage",
    "dr_profile",
    "dr_profile_ambiguity_flags",
    "rpoB_variant",
    "katG_inhA_variant",
    "fq_variant",
    "bpalm_who_group",
    "bpalm_gene_variant",
    "bdq_epistasis_status",
    "large_del_lof_flag",
    "xpert_escape_flag",
    "xpert_probe_dropout_flag",
    "bpalm_group3_monitored_flag",
    "bpalm_xdr_blind_spot_flag",
    "discordance_summary",
    "comp_mut_rpoA_rpoC_ahpC",
    "transmission_cluster_tier",
    "rules_bundle_sha256",
]

_CONCORDANT_CATEGORIES = {"CONCORDANT_DETECTED", "CONCORDANT_SUSCEPTIBLE"}
_BENIGN_CALLS = {"SUSCEPTIBLE_BENIGN", "SUSCEPTIBLE_INTERIM"}


def _era_group(year: int | None) -> str:
    if year is None:
        return "NA"
    return "pre_2020" if year <= 2019 else "post_2020"


def _fmt_var_list(items: list[str]) -> str:
    return ";".join(sorted(set(items))) if items else "WT"


def _is_active_del_dict(del_info: dict[str, Any]) -> bool:
    classification = del_info.get("classification")
    confidence = del_info.get("confidence", "NOT_APPLICABLE")
    if classification == "COMPLETE_GENE_DELETION":
        return True
    if classification == "PARTIAL_LARGE_DELETION":
        return is_active_deletion(
            DeletionCall(
                gene=str(del_info.get("gene") or ""),
                classification="PARTIAL_LARGE_DELETION",
                confidence=confidence,
            )
        )
    return False


def _is_signal_variant(
    var: dict[str, Any],
    lineage_markers: dict[str, set[str]],
) -> bool:
    """Return True when variant is non-noise and not a cataloged neutral lineage marker."""
    if var.get("heteroresistance_tier") in NON_CALLABLE_TIERS:
        return False
    drug_calls = var.get("drug_base_calls") or {}
    has_drug_r = any(c in RESISTANCE_CALLS for c in drug_calls.values())
    if not has_drug_r and (var.get("who_group") in (4, 5) or var.get("base_call") in _BENIGN_CALLS):
        return False
    gene = str(var.get("gene") or "")
    hgvs = str(var.get("who_hgvs") or "")
    return not (hgvs and hgvs in lineage_markers.get(gene, set()))


def _highest_bpalm_who_group(
    audit: dict[str, Any],
    bpalm_genes: set[str],
    tier1_lof_genes: set[str],
) -> str:
    labels = {
        1: "Group_1_Assoc_w_R",
        2: "Group_2_Interim",
        3: "Group_3_Uncertain",
    }
    variants: list[dict[str, Any]] = audit.get("variants") or []
    rv_overridden = audit.get("bdq_epistasis_status") == "EPISTATICALLY_SUSCEPTIBLE"
    groups: list[int] = []
    for v in variants:
        gene = str(v.get("gene") or "")
        if gene not in bpalm_genes or v.get("heteroresistance_tier") in NON_CALLABLE_TIERS:
            continue
        if rv_overridden and gene == "Rv0678":
            continue
        wg = v.get("who_group")
        if wg in (1, 2, 3):
            groups.append(int(wg))
        if (
            gene in tier1_lof_genes
            and v.get("base_call") in RESISTANCE_CALLS
            and wg in (None, 3)
        ):
            groups.append(2)
    for gene, del_info in (audit.get("deletions") or {}).items():
        if gene in bpalm_genes and gene in tier1_lof_genes:
            if rv_overridden and gene == "Rv0678":
                continue
            if _is_active_del_dict(del_info):
                groups.append(2)
    if not groups:
        return "WT"
    return labels[min(groups)]


def _large_del_lof_flag(audit: dict[str, Any], tier1_lof_genes: set[str]) -> str:
    has_del = any(
        gene in tier1_lof_genes and _is_active_del_dict(d)
        for gene, d in audit.get("deletions", {}).items()
    )
    tier1_consequences = {
        str(v.get("consequence"))
        for v in audit.get("variants", [])
        if v.get("gene") in tier1_lof_genes
        and v.get("heteroresistance_tier") not in NON_CALLABLE_TIERS
    }
    if tier1_consequences & {"large_deletion", "feature_ablation"}:
        has_del = True
    has_fs = "frameshift" in tier1_consequences
    has_ns = bool(tier1_consequences & {"stop_gained", "start_lost"})
    present = sum((has_del, has_fs, has_ns))
    if present == 0:
        return "none"
    if present > 1:
        return "combined"
    if has_del:
        return "large_deletion"
    if has_fs:
        return "frameshift"
    return "nonsense"


def _discordance_summary(diagnostics: dict[str, dict[str, str]]) -> str:
    tokens: list[str] = []
    for assay_id in sorted(diagnostics):
        for drug in sorted(diagnostics[assay_id]):
            cat = diagnostics[assay_id][drug]
            if cat not in _CONCORDANT_CATEGORIES:
                tokens.append(f"{assay_id}:{drug}={cat}")
    return ";".join(tokens) if tokens else "CONCORDANT_ALL"


def _load_neutral_markers(rules: RulesBundle | None) -> dict[str, set[str]]:
    if rules is None:
        return {}
    raw: dict[str, list[dict[str, str]]] = rules.neutral_exclusions.get(
        "probe_neutral_lineage_markers", {}
    )
    return {gene: {str(item["variant"]) for item in items} for gene, items in raw.items()}


def audit_to_master_row(
    audit: dict[str, Any],
    bpalm_genes: set[str] | None = None,
    rules: RulesBundle | None = None,
) -> dict[str, Any]:
    """Convert a single TBScape audit result dict into one master CSV row."""
    meta = audit.get("metadata") or {}
    qc = audit.get("qc") or {}
    variants: list[dict[str, Any]] = audit.get("variants") or []

    if rules is not None:
        bpalm_set = bpalm_genes or set(
            rules.diagnostic_panels["structural_blind_spots"]["bpalm_genes_absent_from_xpert_xdr"]
        )
        tier1_lof_genes = set(rules.who_expert_rules["tier1_lof_genes"])
    else:
        bpalm_set = bpalm_genes or set()
        tier1_lof_genes = set()

    lineage_markers = _load_neutral_markers(rules)
    signal_vars = [v for v in variants if _is_signal_variant(v, lineage_markers)]

    rpob_vars = [
        str(v.get("who_hgvs")) for v in signal_vars if v.get("gene") == "rpoB" and v.get("who_hgvs")
    ]
    inh_vars = [
        f"{v.get('gene')}:{v.get('who_hgvs')}"
        for v in signal_vars
        if v.get("gene") in ("katG", "inhA", "fabG1") and v.get("who_hgvs")
    ]
    fq_vars = [
        f"{v.get('gene')}:{v.get('who_hgvs')}"
        for v in signal_vars
        if v.get("gene") in ("gyrA", "gyrB") and v.get("who_hgvs")
    ]
    bpalm_vars = [
        f"{v.get('gene')}:{v.get('who_hgvs')}"
        for v in signal_vars
        if v.get("gene") in bpalm_set and v.get("who_hgvs")
    ]

    year = meta.get("collection_year")
    depth_mean = qc.get("mean_depth")
    depth_median = qc.get("median_depth")

    ambiguity_flags = audit.get("dr_profile_ambiguity_flags") or []
    return {
        "accession_id": meta.get("accession_id") or audit["sample_id"],
        "bioproject_id": meta.get("bioproject_id") or "",
        "collection_year": year if year is not None else "NA",
        "era_group": _era_group(year),
        "region": meta.get("region") or "Unrecorded",
        "province_city": meta.get("province_city") or "",
        "sequencing_platform": meta.get("sequencing_platform") or "",
        "qc_depth_mean": depth_mean if depth_mean is not None else "",
        "qc_depth_median": depth_median if depth_median is not None else "",
        "qc_status": audit.get("qc_status", ""),
        "qc_pass_flag": audit["qc_pass_flag"],
        "deletion_audit_status": audit.get("deletion_audit_status", ""),
        "lineage": meta.get("lineage") or "",
        "sublineage": meta.get("sublineage") or "",
        "dr_profile": audit["dr_profile"],
        "dr_profile_ambiguity_flags": (
            ";".join(sorted(str(f) for f in ambiguity_flags)) if ambiguity_flags else "none"
        ),
        "rpoB_variant": _fmt_var_list(rpob_vars),
        "katG_inhA_variant": _fmt_var_list(inh_vars),
        "fq_variant": _fmt_var_list(fq_vars),
        "bpalm_who_group": _highest_bpalm_who_group(audit, bpalm_set, tier1_lof_genes),
        "bpalm_gene_variant": _fmt_var_list(bpalm_vars),
        "bdq_epistasis_status": audit["bdq_epistasis_status"],
        "large_del_lof_flag": _large_del_lof_flag(audit, tier1_lof_genes),
        "xpert_escape_flag": audit["xpert_escape_flag"],
        "xpert_probe_dropout_flag": audit.get("xpert_probe_dropout_flag", 0),
        "bpalm_group3_monitored_flag": audit.get("bpalm_group3_monitored_flag", 0),
        "bpalm_xdr_blind_spot_flag": audit["bpalm_xdr_blind_spot_flag"],
        "discordance_summary": _discordance_summary(audit["diagnostics"]),
        "comp_mut_rpoA_rpoC_ahpC": audit["comp_mut_rpoA_rpoC_ahpC"],
        "transmission_cluster_tier": audit["transmission_cluster_tier"],
        "rules_bundle_sha256": audit["rules_bundle_sha256"],
    }


def render_master_csv(
    audits: list[dict[str, Any]],
    bpalm_genes: set[str] | None = None,
    rules: RulesBundle | None = None,
) -> str:
    """Render deterministic, formula-safe, accession-sorted master CSV text."""
    rows = [
        audit_to_master_row(audit, bpalm_genes=bpalm_genes, rules=rules) for audit in audits
    ]
    rows.sort(key=lambda row: str(row["accession_id"]))
    sanitized_rows = [
        {col: sanitize_csv_cell(row.get(col, "")) for col in MASTER_CSV_COLUMNS}
        for row in rows
    ]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=MASTER_CSV_COLUMNS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(sanitized_rows)
    return buf.getvalue()


def export_master_csv(
    audits: list[dict[str, Any]],
    output_path: Path,
    bpalm_genes: set[str] | None = None,
    rules: RulesBundle | None = None,
) -> Path:
    """Write deterministic, formula-safe, accession-sorted master CSV cohort export."""
    rendered = render_master_csv(audits, bpalm_genes=bpalm_genes, rules=rules)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(rendered, encoding="utf-8", newline="")
    return output_path
