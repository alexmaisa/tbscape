"""Typed Pydantic v2 data contracts for the TBScape rule-based auditing tool."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

QCStatus = Literal["PASS", "LOW_DEPTH_CAUTION", "FAIL_QC"]
HeteroresistanceTier = Literal[
    "FIXED_VARIANT",
    "MAJOR_HETERORESISTANCE",
    "MINOR_HETERORESISTANCE_WARNING",
    "UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED",
    "FILTERED_NOISE",
]
DeletionAuditStatus = Literal[
    "FULL_PER_BASE",
    "DEGRADED_REGION_BED_PARTIAL_NOT_EVALUATED",
    "DISABLED_FAIL_QC",
    "NOT_EVALUATED_MISSING_COVERAGE_INPUT",
]
DeletionClassification = Literal[
    "COMPLETE_GENE_DELETION",
    "PARTIAL_LARGE_DELETION",
    "SUBCLONAL_DELETION_CANDIDATE",
    "NONE",
]
DeletionConfidence = Literal[
    "HIGH_CONFIDENCE",
    "MODERATE_CONFIDENCE",
    "CHECK_LOW_MAPPABILITY",
    "MANUAL_IGV_REVIEW_REQUIRED",
    "NOT_APPLICABLE",
]
DiscordanceCategory = Literal[
    "ASSAY_BLIND_SPOT_BPALM",
    "ESCAPE_LARGE_DELETION",
    "ESCAPE_LARGE_DELETION_WILDTYPE_FN",
    "PROBE_DROPOUT_INDETERMINATE_DELETION",
    "LARGE_DELETION_PROBE_OVERLAP_UNKNOWN",
    "ESCAPE_OFF_TARGET_VARIANT",
    "ESCAPE_LOW_VAF_HETERORESISTANCE",
    "FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT",
    "CONCORDANT_DETECTED",
    "CONCORDANT_SUSCEPTIBLE",
]
CompensatoryTier = Literal[
    "TIER_1_CONFIRMED_COMPENSATORY",
    "TIER_2_PUTATIVE_COMPENSATORY",
    "EXCLUDED_NEUTRAL_LINEAGE_MARKER",
    "UNPAIRED_NON_RESISTANT_CONTEXT",
]
TransmissionTier = Literal[
    "DIRECT_RECENT_CLUSTER",
    "PLAUSIBLE_TRANSMISSION_CLUSTER",
    "UNCLUSTERED",
    "NOT_PROVIDED",
]


class SampleQCInput(BaseModel):
    """Sample-level quality metrics (missing values stay None, never 0)."""

    model_config = ConfigDict(extra="allow", allow_inf_nan=False)

    median_depth: float | None = None
    mean_depth: float | None = None
    breadth_10x_pct: float | None = None
    kraken2_mtbc_pct: float | None = None


class RawVariantInput(BaseModel):
    """Upstream variant record accepted by TBScape before normalization."""

    model_config = ConfigDict(extra="allow", allow_inf_nan=False)

    chrom: str
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    gene: str
    locus_tag: str | None = None
    input_notation: str | None = None
    who_hgvs: str | None = None
    legacy_alias: str | None = None
    consequence: str = "missense"
    vaf: float | None = Field(default=None, ge=0.0, le=1.0)
    dp: int | None = Field(default=None, ge=0)
    ad_alt: int | None = Field(default=None, ge=0)
    qual: float | None = Field(default=None, ge=0.0)
    mean_bq: float | None = Field(default=None, ge=0.0)
    mean_mq: float | None = Field(default=None, ge=0.0)
    strand_fwd_alt: int | None = Field(default=None, ge=0)
    strand_rev_alt: int | None = Field(default=None, ge=0)
    who_group: int | None = Field(default=None, ge=1, le=5)
    drug_who_groups: dict[str, int] | None = None
    drugs: list[str] | None = None
    source_tool: str = "unknown"
    is_complete_deletion: bool = False
    vcf_filter_failed: bool = False


class CoverageProfileInput(BaseModel):
    """Pre-summarized locus depth profile for targeted large-deletion auditing."""

    model_config = ConfigDict(extra="allow", allow_inf_nan=False)

    gene: str
    cds_start_1based: int | None = None
    cds_end_1based: int | None = None
    locus_mean_depth: float | None = None
    cds_bases_below_0_15_ratio_pct: float | None = Field(default=None, ge=0.0, le=100.0)
    cds_bases_subclonal_ratio_pct: float | None = Field(default=None, ge=0.0, le=100.0)
    longest_low_depth_block_bp: int | None = Field(default=None, ge=0)
    longest_low_depth_start_1based: int | None = Field(default=None, ge=1)
    longest_low_depth_end_1based: int | None = Field(default=None, ge=1)
    longest_subclonal_block_bp: int | None = Field(default=None, ge=0)
    flank_upstream_ratio: float | None = Field(default=None, ge=0.0)
    flank_downstream_ratio: float | None = Field(default=None, ge=0.0)
    overlaps_probe_window: bool | None = None
    overlaps_codons_311_319: bool | None = None
    sv_corroborated: bool = False
    region_note: str = ""


class SampleMetadata(BaseModel):
    """Optional epidemiological metadata carried through to cohort CSV exports."""

    model_config = ConfigDict(extra="allow", allow_inf_nan=False)

    accession_id: str | None = None
    bioproject_id: str | None = None
    collection_year: int | None = None
    region: str = "Unrecorded"
    province_city: str = ""
    sequencing_platform: str = ""
    lineage: str = ""
    sublineage: str = ""


class NormalizedVariant(BaseModel):
    """Canonicalized variant record with heteroresistance tier and WHO call."""

    chrom: str
    pos: int | None
    ref: str | None
    alt: str | None
    gene: str
    input_gene: str
    locus_tag: str | None
    who_hgvs: str | None
    legacy_alias: str | None
    consequence: str
    vaf: float | None
    dp: int | None
    ad_alt: int | None
    qual: float | None = None
    mean_bq: float | None
    mean_mq: float | None = None
    strand_fwd_alt: int | None
    strand_rev_alt: int | None
    who_group: int | None
    drug_who_groups: dict[str, int] | None = None
    source_tool: str
    drugs: list[str] = Field(default_factory=list)
    xpert_xdr_target: str | None = None
    heteroresistance_tier: HeteroresistanceTier | None = None
    base_call: str | None = None
    drug_base_calls: dict[str, str] = Field(default_factory=dict)
    borderline_rif_mutation: bool = False
    is_complete_deletion: bool = False
    vcf_filter_failed: bool = False
    warnings: list[str] = Field(default_factory=list)

    def call_for_drug(self, drug: str) -> str | None:
        """Return drug-specific WHO call when available, otherwise global base_call."""
        return self.drug_base_calls.get(drug, self.base_call)


class DeletionCall(BaseModel):
    """Result of targeted coverage-drop evaluation for a single locus."""

    gene: str
    classification: DeletionClassification
    confidence: DeletionConfidence
    overlaps_probe_window: bool | None = None
    note: str = ""


class CompensatoryCall(BaseModel):
    """Compensatory stratification record kept strictly separate from direct resistance."""

    gene: str
    who_hgvs: str
    paired_primary_gene: str
    tier: CompensatoryTier
    note: str = ""


class EpistasisOutcome(BaseModel):
    """Outcome of allele-frequency-aware Rv0678-mmpL5/mmpS5 epistasis resolution."""

    status: str
    audit_note: str
    raw_rv0678_preserved: bool
    overridden_drugs: list[str] = Field(default_factory=list)
    ambiguous_drugs: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)


class SampleAuditInput(BaseModel):
    """Complete input payload for single-sample TBScape auditing."""

    model_config = ConfigDict(extra="allow", allow_inf_nan=False)

    sample_id: str
    qc: SampleQCInput = Field(default_factory=SampleQCInput)
    variants: list[RawVariantInput] = Field(default_factory=list)
    coverage_profile: CoverageProfileInput | None = None
    coverage_profiles: list[CoverageProfileInput] = Field(default_factory=list)
    metadata: SampleMetadata = Field(default_factory=SampleMetadata)
    sample_warnings: list[str] = Field(default_factory=list)
    degraded_region_bed: bool = False
    execution_flags: dict[str, bool] = Field(default_factory=dict)
