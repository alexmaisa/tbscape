# TBScape Methodology and Data Contract

This document defines the scientific rules, algorithmic precedence, quality gates, and output
schema (`OUTPUT_SCHEMA_VERSION = "1.3.0"`) implemented by TBScape `v1.2.1` (rule bundle
`2027.01.2`, manifest SHA-256 `f2e5df4b372c`) against *Mycobacterium tuberculosis* H37Rv
(`NC_000962.3` / `AL123456.3`, `4,411,532 bp`) and the WHO *Catalogue of mutations in
M. tuberculosis complex and their association with drug resistance* (3rd edition, 2026;
single-catalog legacy compatibility with 2nd edition, 2023).

## Reference Coordinates and Nomenclature

All 29 core loci, strand orientations, probe intervals, neutral markers, and thresholds live in
`rules/` and are validated against SHA-256 checksums in `rules/manifest.json` (`11` files)
before execution:

- Chromosome aliases: `AL123456.3`, `Chromosome`, `MT_H37RV_BSD_V1`, `chr1`, and RefSeq
  GI strings normalize to `NC_000962.3` with warning `INPUT_CHROMOSOME_ALIAS_NORMALIZED`.
- `rpoB` and `gyrB` numbering: Known *E. coli* / Cole (1998) aliases and codons in `rpoB`
  `507-533` (offset `-81`) or `gyrB` `531-544` (offset `-39`, canonical QRDR `492-505`) map
  to H37Rv numbering from `rules/nomenclature_aliases.yaml`. Legacy codon projection
  disambiguates against `pos` and translated H37Rv reference amino acids so canonical H37Rv
  mutations in those codon ranges are never shifted erroneously.
- RefSeq locus tags and aliases: Reverse lookups from `rules/mtb_loci_h37rv.yaml` map
  `Rv0676c` to `mmpL5`, `Rv0677c` to `mmpS5`, `Rv2983` to `fbiD`, `Rv3854c` to `ethA`, and
  static aliases (`mmpR5`, `mabA`, `gidB`) to canonical gene symbols.
- `fabG1-inhA` operon separation: `inhA c.-777C>T` (`fabG1 c.-15C>T`, position `1,673,425`,
  target `inhA_promoter`) and `inhA c.-154G>A` (`fabG1 p.Leu203Leu`, position `1,674,048`,
  target `fabG1_cds`) remain physically distinct. Dynamic promoter offset normalization
  (`inhA.start - fabG1.start = 762 bp`) translates uncataloged legacy `fabG1`/`inhA c.-k`
  promoter notations with `LEGACY_INHA_PROMOTER_OFFSET_NORMALIZED` without conflating the two
  loci.
- Separate fluoroquinolone drug keys: `levofloxacin`, `moxifloxacin`, `ofloxacin`, and
  `ciprofloxacin` remain distinct drug keys rather than collapsing silently into
  `fluoroquinolones` (only abbreviations such as `lfx`, `mfx`, `ofx`, `cip`, and `fq`
  canonicalize).
- Coordinate inference: When an upstream record omits `pos`, canonical protein, coding `c.`
  SNVs/indels, upstream `c.-` SNVs/indels, and rRNA `n.` SNVs/indels infer 1-based H37Rv
  positions from `rules/mtb_loci_h37rv.yaml` and emit `GENOMIC_POS_INFERRED_FROM_HGVS`.
- Mask regions: `rules/mask_regions_h37rv.bed` stores `307` repetitive, PE/PPE, IS, and
  mobile genetic element intervals (`8.63%` of H37Rv). The exclusion regex excludes `pepA-pepR`
  so `pepQ` (`Rv2535c`) remains unmasked.

## WHO Grading, Tier 1 LoF, and Standalone VCF Lookup

- WHO Groups 1 to 5 and per-drug isolation: Group 1 maps to `RESISTANT`, Group 2 to
  `RESISTANT_INTERIM`, Group 3 to `UNCERTAIN_MONITORED`, Group 4 to `SUSCEPTIBLE_INTERIM`, and
  Group 5 to `SUSCEPTIBLE_BENIGN`. Multi-drug variants preserve per-drug grades in
  `drug_who_groups` and `drug_base_calls` across `TB-Profiler` JSON/TXT (including
  `other_variants`) and local WHO catalog loaders so Group 1/2 calls never leak onto co-listed
  Group 3/4/5 drugs (e.g., `eis c.-10G>A` kanamycin Group 1 vs amikacin Group 5).
- Tier 1 LoF rule: Frameshift, stop-gained, start-lost, initiator-codon, and large-deletion or
  ablation events upgrade only ungraded or Group 3 variants in validated non-essential prodrug
  activators and efflux repressors (`tier1_lof_genes` in `rules/who_expert_rules.yaml`) to
  `RESISTANT_INTERIM`. Essential targets (`rpoB`, `inhA`, `gyrA`, `gyrB`, `rrs`, `rrl`, `atpE`,
  `rplC`) and explicit WHO Group 4/5 benign calls are never overwritten.
- Optional local catalog and clinical stratification: `scripts/build_rules.py --who-catalogue`
  defaults to `rules/who_catalogue_v3.tsv.gz`. When listed in `rules/manifest.json`,
  `rules_loader` loads strictly one catalog in priority order (`who_catalogue_v3.tsv.gz`,
  `who_catalogue.tsv.gz`, or legacy `who_catalogue_v2.tsv.gz`; editions are never merged).
  When omitted, standalone raw VCFs receive native Tier 1 LoF and borderline `rpoB` grading
  (emits `BORDERLINE_RIF_NATIVE_GRADED`). Outputs also include `clinical_stratification`
  (`inh_resistance_level`, `mfx_resistance_level`, `borderline_rif_pdst_caveat`),
  `drug_npv_caveats` for low-genotypic-sensitivity BPaLM drugs, and
  `FBID_DLM_CROSS_RESISTANCE_UNCERTAIN` when active `fbiD` LoF/deletions occur.

## Rv0678-mmpL5-mmpS5 and eis Epistasis

1. Direct target and independent resistance precedence: Validated `atpE` resistance retains
   bedaquiline resistance regardless of `mmpL5`/`mmpS5` LoF status. When `Rv0678` and
   `mmpL5`/`mmpS5` LoF co-occur alongside `atpE`, clofazimine resolves independently to
   `EPISTATICALLY_SUSCEPTIBLE` on clonal override or `EPISTASIS_AMBIGUOUS_HETEROGENEOUS` on
   ambiguous/subclonal suppressor LoF (propagated only to drugs with resistance calls).
   Independent non-`Rv0678` resistance calls (such as `Rv1979c` for clofazimine) are never
   overwritten.
2. Clonal suppression and binomial guard: Both SNV/indel variants and large deletions of
   `Rv0678` are evaluated. Complete `mmpL5` deletions override `Rv0678` resistance; complete
   `mmpS5`-only deletions or clonal `mmpS5`-only LoF emit
   `EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST` without overriding to susceptible. Unphased
   SNV/indel `mmpL5` LoF overrides require `VAF >= 0.90`, one-sided 95% Wilson lower bound
   `>= 0.85`, consistent `ad_alt <= dp` and `|VAF - ad_alt/dp| <= 0.15`, and VAF concordance
   relative to `Rv0678`. Short-read unphased data cannot mathematically exclude 1–10%
   intact-pump subclones without long-read phasing or pDST.
3. Ambiguity preservation: Subclonal, Wilson-failing, VAF-discordant, missing-VAF, or
   `ad_alt > dp` / VAF-drift (`VAF_AD_DP_INCONSISTENT`) `mmpL5`/`mmpS5` LoF, or
   `PARTIAL_LARGE_DELETION` of `mmpL5`/`mmpS5` paired with `Rv0678` resistance emits
   `EPISTASIS_AMBIGUOUS_HETEROGENEOUS`. Minor-only `Rv0678` or `atpE` resistance preserves
   `RESISTANT_MINOR_HETERO` / `RESISTANT_INTERIM_MINOR_HETERO` across `bdq_epistasis_status`
   and `drug_calls["bedaquiline"]` (`v1.2.1`). Fully overridden isolates return
   `primary_call = "EPISTATICALLY_SUSCEPTIBLE"` when no other resistance exists.
4. Conservative `eis` epistasis flag: When non-noise `eis` promoter resistance co-occurs with
   `eis` CDS LoF or complete deletion, TBScape emits `EIS_PROMOTER_LOF_EPISTASIS_CANDIDATE`
   without overriding kanamycin or amikacin resistance.
5. Raw record retention: Every JSON output retains unmodified upstream variants in
   `raw_variants` even after epistasis overrides or QC gating.

## Data Handling and Companion VCF Enrichment

Missing numeric metadata (`dp`, `ad_alt`, `vaf`, `mean_bq`, `mean_mq`, `qual`,
`kraken2_mtbc_pct`) remains Python `None` / JSON `null` and is never coerced to zero.

When `--vcf` (`audit`) or `--vcf-dir` (`batch`) is supplied, `vcf_enricher` attaches exact
read-level metrics across `freeBayes` (`AO`, `QA/AO`, `MQM`, `SAF`/`SAR`), `bcftools`
(`ADF`/`ADR` `Number=R`, `INFO/MQ`, `DP4` when `n_alts == 1`), `GATK/Mutect2` (`AD`,
`F1R2`/`F2R1`, `MBQ`, `MMQ`, `SB` when `n_alts == 1`), and `LoFreq` (`DP4`, `AF`, `DP`)
using index-based `canonical_trim_allele()` matching. Non-`PASS` VCF `FILTER` records set
`vcf_filter_failed = true` and downgrade to `FILTERED_NOISE` (`VCF_FILTER_FAILED`) unless
`--include-filtered-vcf` is passed (recording `execution_flags["include_filtered_vcf"] = true`
and `VCF_FILTER_BYPASSED`). Multi-allelic records enforce `MAX_ALTS_PER_RECORD = 64` and
`MAX_ALLELE_LEN = 50,000` and flag unsplit INFO tags via
`VCF_MULTIALLELIC_UNSPLIT_ANNOTATION`. Position-only inputs (`tbprofiler-txt`) enrich only
when a single VCF allele matches H37Rv sequences and HGVS (otherwise
`VCF_ENRICHMENT_SKIPPED_MISSING_REF_ALT`). Diploid `QUAL < 20` remains informational.
Sample-level `8-oxoG` detection ignores failed-`FILTER` records and uses `F1R2`/`F2R1`
orientation tags to emit `OXIDATIVE_DAMAGE_SAMPLE_CAUTION` when orientation bias is
confirmed or `OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION` when orientation tags
are absent. `TB-Profiler` parsers no longer fall back to `pct_reads_mapped` as a proxy for
`breadth_10x_pct`, and emit `BREADTH_PROXY_TARGET_GENES_ONLY` when `breadth_10x_pct` comes
from `target_qc`.

## Heteroresistance Tiering

- `FIXED_VARIANT`: `VAF >= 0.75` (`AD >= 5`, `DP >= 10`, `mean_bq >= 15.0`, `mean_mq >= 15.0`
  when present; extreme strand-bias check when `AD >= 10`).
- `MAJOR_HETERORESISTANCE`: `0.20 <= VAF < 0.75` (`AD >= 5`, `DP >= 10`, `mean_bq >= 15.0`,
  `mean_mq >= 15.0`, bidirectional strand check when `AD >= 5` and strand counts are present).
- `MINOR_HETERORESISTANCE_WARNING`: `0.03 <= VAF < 0.20`, suppressed to `FILTERED_NOISE` on
  `LOW_DEPTH_CAUTION` or `FAIL_QC` samples. All 5 read-level metrics (`ad_alt`, `dp`,
  `mean_bq`, `mean_mq`, and `strand_fwd_alt`/`strand_rev_alt`) are mandatory; if any is
  missing, TBScape fails closed with `UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED` (non-callable).
  Verified minor-only resistance calls emit `RESISTANT_MINOR_HETERO` or
  `RESISTANT_INTERIM_MINOR_HETERO` in `drug_calls` (and `bdq_epistasis_status` for minor-only
  `Rv0678`/`atpE`).
- `FILTERED_NOISE`: variants below minor thresholds, failing `FILTER` (`VCF_FILTER_FAILED`),
  or failing any enforced read gate. Any resistance variant downgraded to `FILTERED_NOISE`
  emits `RESISTANCE_VARIANT_FILTERED_AS_NOISE`; noise-filtered `rpoB` markers do not set
  sample-level `borderline_rif_mutation` or `BORDERLINE_RIF_MUTATION`.
- Sample-level `heteroresistance_tier` aggregates only non-noise, non-overridden resistance
  variants outside `rpoA`/`rpoC` (`FIXED_VARIANT`, `MAJOR_HETERORESISTANCE`,
  `MINOR_HETERORESISTANCE_WARNING`, or `MIXED`).

## In Silico Rapid Assay Taxonomy

Evaluated assays: `xpert_mtb_rif_classic` (LoD `0.50`), `xpert_mtb_rif_ultra` (LoD `0.20`;
overridable via `--ultra-lod`), and `xpert_mtb_xdr` (LoD `0.20`; overridable via `--xdr-lod`
for `20%-35%` sensitivity analyses). This *in silico* simulator models genomic probe-window
interval overlap (`[pos, pos + len(ref) - 1]`) and VAF-based detectability thresholds rather
than physical probe-hybridization thermodynamics (`Tm`) or clinical sputum LoDs. Non-probe
compensatory genes (`rpoA`, `rpoC`) are excluded from direct resistance evaluations. Drug-assay
evaluations follow strict precedence (6 active categories plus `CONCORDANT_SUSCEPTIBLE`):

1. `ASSAY_BLIND_SPOT_BPALM`: non-noise WHO Group 1/2, Tier 1 LoF variant, variant-level SV
   deletion, or active `mosdepth` large deletion (excluding low-mappability partial calls)
   affecting that specific BPaL/BPaLM drug, excluding `Rv0678` when overridden by epistasis.
   When a drug is in `epistasis.ambiguous_drugs` with no independent non-`Rv0678` resistance,
   TBScape also emits `BPALM_BLIND_SPOT_EPISTASIS_AMBIGUOUS`.
2. Three-way deletion classification (when no detectable on-target or surrogate signal exists):
   - `ESCAPE_LARGE_DELETION_WILDTYPE_FN` (`overlaps_probe_window = false`, `xpert_escape_flag = 1`):
     probe-sparing deletion yielding a wild-type false-negative melt curve.
   - `PROBE_DROPOUT_INDETERMINATE_DELETION` (`overlaps_probe_window = true`,
     `xpert_probe_dropout_flag = 1`, `xpert_escape_flag = 0`): probe-spanning deletion causing
     probe dropout or indeterminate output (`XPERT_PROBE_DROPOUT_INDETERMINATE`).
   - `LARGE_DELETION_PROBE_OVERLAP_UNKNOWN` (`overlaps_probe_window = null`,
     `xpert_escape_flag = 1`): unknown probe overlap from degraded `regions.bed`
     (`DELETION_PROBE_OVERLAP_UNKNOWN_REGION_BED`).
3. `ESCAPE_OFF_TARGET_VARIANT`: resistance exists for the drug, no resistance variant yields a
   detectable on-target probe or surrogate signal (for `xpert_mtb_xdr` `fluoroquinolones`,
   aggregates `fluoroquinolones`, `levofloxacin`, and `moxifloxacin` only; `eis_promoter`
   applies `allele_specific_drugs` restricting `amikacin` to `c.-14C>T`), and at least one
   resistance variant falls outside assay probe windows.
4. `ESCAPE_LOW_VAF_HETERORESISTANCE`: all resistance variants fall inside target windows, yet
   neither individual nor cumulative per-probe VAF reaches the assay LoD.
5. `FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT`: globally neutral variant (or per-drug Group 4/5
   neutral `rrs` variant on `xpert_mtb_xdr`) inside a probe window reaching assay LoD,
   excluding cataloged lineage markers (`gyrA p.Ser95Thr`, tracked via
   `NEUTRAL_LINEAGE_POLYMORPHISM_IN_PROBE`) and Ultra Tm-excluded silent variants (`rpoB
   p.Phe433Phe`, `p.Gln432Gln`, flagged via `ULTRA_TM_SILENT_VARIANT_EXCLUDED`). Non-excluded
   variants in the `oxyR_ahpC_igr` surrogate window (`-54..-5`) emit
   `CONCORDANT_DETECTED` + `DETECTED_VIA_AHPC_SURROGATE` when INH resistance exists, or
   `FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT` + `UNPAIRED_AHPC_SURROGATE_PROBE_SHIFT` when unpaired.
6. `CONCORDANT_DETECTED`: at least one detectable resistance or surrogate signal exists inside
   assay probes. Co-occurring secondary off-target or sub-LoD variants emit
   `CO_OCCURRING_SECONDARY_ESCAPE_VARIANT`. Detectability relying solely on cumulative sub-LoD
   alleles emits `CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION`; detectability relying solely on
   in-target variants with missing VAF emits `ASSAY_LOD_UNVERIFIED_MISSING_VAF`.
7. `CONCORDANT_SUSCEPTIBLE`: no resistance variant or probe-shifting neutral variant exists.

`xpert_escape_flag = 1` when `xpert_mtb_rif_ultra` or `xpert_mtb_xdr` returns
`ESCAPE_OFF_TARGET_VARIANT`, `ESCAPE_LOW_VAF_HETERORESISTANCE`, `ESCAPE_LARGE_DELETION`,
`ESCAPE_LARGE_DELETION_WILDTYPE_FN`, or `LARGE_DELETION_PROBE_OVERLAP_UNKNOWN`.
`xpert_probe_dropout_flag = 1` strictly for `PROBE_DROPOUT_INDETERMINATE_DELETION`.
`bpalm_xdr_blind_spot_flag = 1` strictly when at least one non-overridden
`ASSAY_BLIND_SPOT_BPALM` record occurs; Group 3 BPaLM variants are tracked separately via
`bpalm_group3_monitored_flag`.

## QC Gates and Deletion Auditing

- `PASS`: `median_depth >= 30.0x`, `breadth_10x_pct >= 95.0%`, and `kraken2_mtbc_pct >= 90.0%`
  (when supplied).
- `LOW_DEPTH_CAUTION`: `15.0x <= median_depth < 30.0x` or `85.0% <= breadth_10x_pct < 95.0%`.
  Minor heteroresistance is suppressed to `FILTERED_NOISE`.
- `FAIL_QC`: `median_depth < 15.0x`, `breadth_10x_pct < 85.0%`, missing required QC metrics, or
  `kraken2_mtbc_pct < 90.0%`. Large deletion calling is disabled (`deletion_calling_disabled`).

`mosdepth_loader` filters non-MTBC contigs using `rules/nomenclature_aliases.yaml`, rejects
negative depths, out-of-bounds intervals (`[0, 4,411,532]`), and overlapping/duplicate BED
intervals, and enforces a fail-closed policy: `*.regions.bed(.gz)` without `*.per-base.bed(.gz)`
raises exit code `4` unless `--allow-degraded-region-bed` is explicitly passed (recorded in
`execution_flags`). Each audit records `deletion_audit_status` as `FULL_PER_BASE`,
`DEGRADED_REGION_BED_PARTIAL_NOT_EVALUATED`, `DISABLED_FAIL_QC`, or
`NOT_EVALUATED_MISSING_COVERAGE_INPUT`. From `per-base.bed(.gz)`, TBScape computes weighted
masked median depth and breadth (`INCOMPLETE_PER_BASE_BED` when unmasked coverage `< 95%`),
scopes `overlaps_probe_window` strictly to low-depth CDS bases, trims sliding-window block
endpoints (`longest_low_depth_start_1based`/`end_1based`), checks fraction-based mask overlap
(`>= 0.20`) on both complete and partial deletions (excluding `CHECK_LOW_MAPPABILITY` partial
deletions from resistance/escape calls), and applies `max(50 bp, 10% CDS)` for partial
deletions (e.g., `223 bp` in `katG`, `258 bp` in `fbiC`, `290 bp` in `mmpL5`). The raw-depth
fallback (`< 5.0x` on `>= 30.0x` samples) activates only when `cds_bases_below_0_15_ratio_pct`
is absent or the locus-to-median ratio is `< 0.15`. Degraded region-mean BED files emit
`PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED`, and flanked intervals (`interval_len > cds_len +
500`) also emit `FLANKED_REGION_BED`. `rules/mtb_loci_cds_h37rv.bed` provides exact `0 bp`-flank
CDS intervals for `mosdepth --by`.

## Compensatory Stratification

`rpoA`, `rpoC`, and `ahpC` variants never contribute to direct rifampicin or isoniazid calls.
They are classified separately into `TIER_1_CONFIRMED_COMPENSATORY`,
`TIER_2_PUTATIVE_COMPENSATORY` (excluding promoter, synonymous, non-coding, and intergenic
variants on `rpoA`/`rpoC`; single-isolate WGS cannot confirm phylogenetic homoplasy or exclude
lineage-specific neutral non-synonymous polymorphisms), `EXCLUDED_NEUTRAL_LINEAGE_MARKER`, or
`UNPAIRED_NON_RESISTANT_CONTEXT`.

## Master CSV Schema (`tbscape_master.csv`)

Columns emitted deterministically sorted by `accession_id`:

| Column | Description |
| :--- | :--- |
| `accession_id`, `bioproject_id` | Sample and BioProject identifiers |
| `collection_year`, `era_group` | Year (`NA` if absent) and `pre_2020` / `post_2020` / `NA` |
| `region`, `province_city`, `sequencing_platform` | Optional metadata (`region` defaults to `Unrecorded`) |
| `qc_depth_mean`, `qc_depth_median`, `qc_status`, `qc_pass_flag` | Sequencing depth, QC status (`PASS`/`LOW_DEPTH_CAUTION`/`FAIL_QC`), and binary indicator (`1` = `PASS`) |
| `deletion_audit_status` | `FULL_PER_BASE`, `DEGRADED_REGION_BED_PARTIAL_NOT_EVALUATED`, `DISABLED_FAIL_QC`, or `NOT_EVALUATED_MISSING_COVERAGE_INPUT` |
| `lineage`, `sublineage` | MTBC lineage strings |
| `dr_profile` | WHO 2021–2025 profile (`Sensitive`, `Hr-TB`, `RR-TB`, `MDR`, `Pre-XDR`, `XDR`, `Mono-R`, `Poly-R`) |
| `dr_profile_ambiguity_flags` | Semicolon-delimited ambiguity flags (`BDQ_EPISTASIS_AMBIGUOUS`, `HR_TB_FQ_RESISTANT`, `MINOR_HETERORESISTANCE_DRIVEN`) or `none` |
| `rpoB_variant`, `katG_inhA_variant`, `fq_variant`, `bpalm_gene_variant` | Non-noise, non-neutral variant summaries (`WT` if none) |
| `bpalm_who_group` | Highest WHO group (`Group_1_Assoc_w_R`, `Group_2_Interim`, `Group_3_Uncertain`, `WT`) |
| `bdq_epistasis_status` | `NO_RV0678_RESISTANCE`, `RESISTANT`, `RESISTANT_INTERIM`, `RESISTANT_MINOR_HETERO`, `RESISTANT_INTERIM_MINOR_HETERO`, `EPISTATICALLY_SUSCEPTIBLE`, `EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST`, or `EPISTASIS_AMBIGUOUS_HETEROGENEOUS` |
| `large_del_lof_flag` | Tier 1 LoF status (including SV deletions and `start_lost`): `none`, `large_deletion`, `frameshift`, `nonsense`, or `combined` |
| `xpert_escape_flag`, `xpert_probe_dropout_flag` | Binary indicators (`1`/`0`) separating Xpert Ultra/XDR escapes from probe-spanning deletion dropouts |
| `bpalm_group3_monitored_flag`, `bpalm_xdr_blind_spot_flag` | Separate Group 3 monitored vs Group 1/2/LoF blind-spot indicators |
| `discordance_summary` | Semicolon-delimited non-concordant assay calls or `CONCORDANT_ALL` |
| `comp_mut_rpoA_rpoC_ahpC` | Tier 1/2 compensatory summary or `none` |
| `transmission_cluster_tier` | Walker (2013) SNP tier or `NOT_PROVIDED` |
| `rules_bundle_sha256` | Short SHA-256 digest of `rules/manifest.json` |
