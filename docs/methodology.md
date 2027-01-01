# TBScape Methodology and Data Contract

This document defines the scientific rules, algorithmic precedence, quality gates, and output
schema (`OUTPUT_SCHEMA_VERSION = "1.1.0"`) implemented by TBScape `v1.0.0` (rule bundle
`2027.01.0`, manifest SHA-256 `b3185ad727f6`) against *Mycobacterium tuberculosis* H37Rv
(`NC_000962.3` / `AL123456.3`, `4,411,532 bp`) and the WHO *Catalogue of mutations in
M. tuberculosis complex and their association with drug resistance* (2nd edition, 2023).

## Reference Coordinates and Nomenclature

All 29 core loci, strand orientations, probe intervals, neutral markers, and thresholds live in
`rules/` and are validated against SHA-256 checksums in `rules/manifest.json` (`11` files)
before execution:

- Chromosome aliases: `AL123456.3`, `Chromosome`, `MT_H37RV_BSD_V1`, `chr1`, and RefSeq
  GI strings normalize to `NC_000962.3` with warning `INPUT_CHROMOSOME_ALIAS_NORMALIZED`.
- `rpoB` numbering: Known *E. coli* aliases and arbitrary RRDR codons (`507-533`) map to
  H37Rv numbering using offset `-81` from `rules/nomenclature_aliases.yaml`.
- `gyrB` numbering: Known Cole (1998) / Cepheid insert aliases and QRDR codons (`531-544`)
  map to Camus (2002) H37Rv numbering using offset `-39`.
- `fabG1-inhA` operon separation: `inhA c.-777C>T` (`fabG1 c.-15C>T`, position `1,673,425`,
  target `inhA_promoter`) and `inhA c.-154G>A` (`fabG1 p.Leu203Leu`, position `1,674,048`,
  target `fabG1_cds`) remain physically distinct.
- Coordinate inference: When an upstream record omits `pos`, canonical protein, upstream
  promoter, and rRNA notations infer 1-based H37Rv positions from `rules/mtb_loci_h37rv.yaml`
  and emit `GENOMIC_POS_INFERRED_FROM_HGVS`.
- Mask regions: `rules/mask_regions_h37rv.bed` stores `307` repetitive, PE/PPE, IS, and
  mobile genetic element intervals (`8.63%` of H37Rv). The exclusion regex excludes `pepA-pepR`
  so `pepQ` (`Rv2535c`) remains unmasked.

## WHO Grading, Tier 1 LoF, and Standalone VCF Lookup

- WHO Groups 1 to 5: Group 1 maps to `RESISTANT`, Group 2 to `RESISTANT_INTERIM`, Group 3
  to `UNCERTAIN_MONITORED`, Group 4 to `SUSCEPTIBLE_INTERIM`, and Group 5 to
  `SUSCEPTIBLE_BENIGN`.
- Tier 1 LoF rule: Frameshift, stop-gained, start-lost, and large-deletion events upgrade
  only validated non-essential prodrug activators and efflux repressors (`tier1_lof_genes` in
  `rules/who_expert_rules.yaml`, such as `katG`, `pncA`, `ethA`, `gid`, `tlyA`, `Rv0678`,
  `ddn`, `fbiA-D`, `fgd1`) to `RESISTANT_INTERIM`. Essential targets (`rpoB`, `inhA`, `gyrA`,
  `gyrB`, `rrs`, `rrl`, `atpE`, `rplC`) are excluded.
- Optional local catalog: When `rules/who_catalogue_v2.tsv.gz` is generated locally via
  `scripts/build_rules.py --who-catalogue` and listed in `rules/manifest.json`, `rules_loader`
  loads `(gene, variant) -> (min_who_group, drugs)` offline so raw VCF records without
  `INFO/WHO_GROUP` tags receive full WHO grading. When omitted, standalone raw VCFs receive
  native Tier 1 LoF and borderline `rpoB` evaluation only.

## Rv0678-mmpL5-mmpS5 Epistasis

1. Direct target precedence: Validated `atpE` resistance retains bedaquiline resistance
   regardless of `mmpL5`/`mmpS5` LoF status. When `Rv0678` and a clonally fixed `mmpL5`/`mmpS5`
   LoF co-occur alongside `atpE`, bedaquiline remains `RESISTANT`/`RESISTANT_INTERIM` while
   clofazimine alone is overridden to `EPISTATICALLY_SUSCEPTIBLE`.
2. Clonal suppression: Without direct `atpE` resistance, `Rv0678` resistance paired with a
   complete `mmpL5`/`mmpS5` deletion or LoF at `VAF >= 0.75` and within `0.10` of the `Rv0678`
   VAF resolves to `EPISTATICALLY_SUSCEPTIBLE` for both bedaquiline and clofazimine.
3. Ambiguity preservation: Subclonal, VAF-discordant, or missing-VAF `mmpL5`/`mmpS5` LoF
   emits `EPISTASIS_AMBIGUOUS_HETEROGENEOUS` for both bedaquiline and clofazimine.
4. Raw record retention: Every JSON output retains unmodified upstream variants in
   `raw_variants` even after epistasis overrides or QC gating.

## Data Handling and Companion VCF Enrichment

Missing numeric metadata (`dp`, `ad_alt`, `vaf`, `mean_bq`, `mean_mq`, `qual`,
`kraken2_mtbc_pct`) remains Python `None` / JSON `null` and is never coerced to zero.

When `--vcf` (`audit`) or `--vcf-dir` (`batch`) is supplied, `vcf_enricher` attaches exact
read-level metrics from companion VCF files (`freeBayes`-style `QA/AO` for `mean_bq`, `MQM`
for `mean_mq`, `SAF`/`SAR` for strand alt counts, and informational `qual`) onto pre-annotated
variant records. VCF files from other callers lacking those tags safely leave unavailable
fields as `null` rather than failing or coercing missing values to zero. Diploid `QUAL < 20` is
intentionally kept informational rather than applied as a hard filter, because low-VAF minor
variants in haploid MTBC often receive depressed diploid `QUAL` scores. Sample-level warnings
(`sample_warnings`) record `OXIDATIVE_DAMAGE_SAMPLE_CAUTION` when a sample carries `>= 10`
minor G>T/C>A substitutions representing `>= 0.70` of minor SNVs, and
`VCF_COMPLEX_RECORD_UNMATCHED` when complex or multi-allelic VCF records cannot be
unambiguously matched to an annotated call.

## Heteroresistance Tiering

- `FIXED_VARIANT`: `VAF >= 0.75` (`AD >= 5`, `DP >= 10` when present).
- `MAJOR_HETERORESISTANCE`: `0.20 <= VAF < 0.75` (`AD >= 5`, `DP >= 20` when present).
- `MINOR_HETERORESISTANCE_WARNING`: `0.03 <= VAF < 0.20`, suppressed to `FILTERED_NOISE` on
  `LOW_DEPTH_CAUTION` or `FAIL_QC` samples. Every present read-level gate (`AD >= 5`,
  `DP >= 50`, `mean_bq >= 20.0`, `mean_mq >= 20.0`, and bidirectional alt reads when both
  strands are present) is enforced independently even when `mean_bq` is absent. Missing
  `mean_bq` or depth appends `QUALITY_UNVERIFIED_EXTERNAL_CALL`.
- `FILTERED_NOISE`: variants below minor thresholds or failing any present read gate.
- Sample-level `heteroresistance_tier` aggregates only non-noise WHO Group 1/2 or Tier 1 LoF
  resistance variants (`FIXED_VARIANT`, `MAJOR_HETERORESISTANCE`,
  `MINOR_HETERORESISTANCE_WARNING`, or `MIXED`).

## In Silico Rapid Assay Taxonomy

Evaluated assays: `xpert_mtb_rif_classic` (LoD `0.50`), `xpert_mtb_rif_ultra` (LoD `0.20`),
and `xpert_mtb_xdr` (LoD `0.20`). This *in silico* simulator models genomic probe-window
coverage and VAF-based detectability thresholds rather than physical probe-hybridization
thermodynamics (`Tm`) or direct clinical sputum limits of detection. Drug-assay evaluations
follow strict precedence (6 active categories plus `CONCORDANT_SUSCEPTIBLE`):

1. `ASSAY_BLIND_SPOT_BPALM`: non-noise WHO Group 1/2 or Tier 1 LoF variant affecting that
   specific BPaL/BPaLM drug (`drug in var.drugs`), excluding `Rv0678` when overridden by
   epistasis.
2. `ESCAPE_LARGE_DELETION`: complete or partial large deletion in a `tier1_lof_genes` locus
   associated with that drug when no co-occurring detectable on-target resistance signal is
   present in assay probe windows.
3. `ESCAPE_OFF_TARGET_VARIANT`: resistance exists for the drug, no resistance variant yields a
   detectable on-target probe signal (individually `>= LoD` or capped cumulative same-probe
   `min(1.0, sum(VAF)) >= LoD`), and at least one resistance variant falls outside assay probe
   windows.
4. `ESCAPE_LOW_VAF_HETERORESISTANCE`: all resistance variants fall inside target windows, yet
   neither individual nor cumulative per-probe VAF reaches the assay LoD.
5. `FALSE_POSITIVE_NEUTRAL_PROBE_SHIFT`: Group 4/5 or neutral variant inside a probe window
   (excluding cataloged natural lineage markers such as `gyrA p.Ser95Thr`, tracked via
   `NEUTRAL_LINEAGE_POLYMORPHISM_IN_PROBE`).
6. `CONCORDANT_DETECTED`: at least one detectable resistance signal exists inside assay probes.
   Co-occurring secondary off-target or sub-LoD variants emit
   `CO_OCCURRING_SECONDARY_ESCAPE_VARIANT`.
7. `CONCORDANT_SUSCEPTIBLE`: no resistance variant or probe-shifting neutral variant exists.

`xpert_escape_flag = 1` when `xpert_mtb_rif_ultra` or `xpert_mtb_xdr` returns any `ESCAPE_*`
category. `bpalm_xdr_blind_spot_flag = 1` strictly when at least one non-overridden
`ASSAY_BLIND_SPOT_BPALM` record occurs; Group 3 BPaLM variants are tracked separately via
`bpalm_group3_monitored_flag`.

## QC Gates and Deletion Auditing

- `PASS`: `median_depth >= 30.0x`, `breadth_10x_pct >= 95.0%`, and `kraken2_mtbc_pct >= 90.0%`
  (when supplied).
- `LOW_DEPTH_CAUTION`: `15.0x <= median_depth < 30.0x` or `85.0% <= breadth_10x_pct < 95.0%`.
  Minor heteroresistance is suppressed to `FILTERED_NOISE`.
- `FAIL_QC`: `median_depth < 15.0x`, `breadth_10x_pct < 85.0%`, missing required QC metrics, or
  `kraken2_mtbc_pct < 90.0%`. Large deletion calling is disabled (`deletion_calling_disabled`).

`mosdepth_loader` filters non-MTBC contigs, prefers `*.per-base.bed(.gz)` when present,
computes exact weighted masked median depth excluding `rules/mask_regions_h37rv.bed`, records
`overlaps_probe_window`, and runs 50-bp sliding windows (`step = 10 bp`, low-depth ratio
`< 0.15x` median) with 1 kb flank integrity checks. Deletion confidence labels distinguish
`HIGH_CONFIDENCE` (intact flanks or SV-corroborated), `MODERATE_CONFIDENCE` (with
`MULTI_KB_DELETION_SPANNING_FLANKS` when `per-base` flanks also drop or
`REGION_MEAN_NO_FLANK_DATA` when only region means exist), and `CHECK_LOW_MAPPABILITY` (masked
or irregular flanks). When only region BED files are provided, flanked intervals
(`interval_len > cds_len + 500`) emit a `FLANKED_REGION_BED` note indicating reduced
sensitivity on short genes (`Rv0678`, `ddn`, `mmpS5`, `pncA`, `gid`).
`rules/mtb_loci_cds_h37rv.bed` provides exact `0 bp`-flank CDS intervals for `mosdepth --by`.

## Compensatory Stratification

`rpoA`, `rpoC`, and `ahpC` variants never contribute to direct rifampicin or isoniazid calls.
They are classified separately into `TIER_1_CONFIRMED_COMPENSATORY`,
`TIER_2_PUTATIVE_COMPENSATORY` (excluding promoter, synonymous, and intergenic variants on
`rpoA`/`rpoC`), `EXCLUDED_NEUTRAL_LINEAGE_MARKER`, or `UNPAIRED_NON_RESISTANT_CONTEXT`.

## Master CSV Schema (`tbscape_master.csv`)

Columns emitted deterministically sorted by `accession_id`:

| Column | Description |
| :--- | :--- |
| `accession_id`, `bioproject_id` | Sample and BioProject identifiers |
| `collection_year`, `era_group` | Year (`NA` if absent) and `pre_2020` / `post_2020` / `NA` |
| `region`, `province_city`, `sequencing_platform` | Optional metadata (`region` defaults to `Unrecorded`) |
| `qc_depth_mean`, `qc_depth_median`, `qc_pass_flag` | Sequencing depth and QC gate indicator (`1` = `PASS`) |
| `lineage`, `sublineage` | MTBC lineage strings |
| `dr_profile` | WHO 2021 profile (`Sensitive`, `Mono-R`, `Poly-R`, `MDR`, `Pre-XDR`, `XDR`) |
| `rpoB_variant`, `katG_inhA_variant`, `fq_variant`, `bpalm_gene_variant` | Non-noise, non-neutral variant summaries (`WT` if none) |
| `bpalm_who_group` | Highest WHO group (`Group_1_Assoc_w_R`, `Group_2_Interim`, `Group_3_Uncertain`, `WT`) |
| `bdq_epistasis_status` | `Rv0678`-`mmpL5`/`mmpS5` outcome |
| `large_del_lof_flag` | Tier 1 LoF status: `none`, `large_deletion`, `frameshift`, `nonsense`, or `combined` |
| `xpert_escape_flag` | `1` when Ultra or XDR returns an `ESCAPE_*` category |
| `bpalm_group3_monitored_flag`, `bpalm_xdr_blind_spot_flag` | Separate Group 3 monitored vs Group 1/2/LoF blind-spot indicators |
| `discordance_summary` | Semicolon-delimited non-concordant assay calls or `CONCORDANT_ALL` |
| `comp_mut_rpoA_rpoC_ahpC` | Tier 1/2 compensatory summary or `none` |
| `transmission_cluster_tier` | Walker (2013) SNP tier or `NOT_PROVIDED` |
| `rules_bundle_sha256` | Short SHA-256 digest of `rules/manifest.json` |
