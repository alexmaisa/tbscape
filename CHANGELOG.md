# Changelog

All notable changes to TBScape appear in this file.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1.0] - 2027-01-02

Minor release updating the primary mutation standard to WHO Mutation Catalogue 3rd edition
(November 2026), advancing `OUTPUT_SCHEMA_VERSION` to `"1.2.0"` (additive JSON fields), and
upgrading the rules bundle to `2027.01.1` (manifest SHA-256 `c9e87afdf072`).

### Added
- Primary WHO Mutation Catalogue 3rd edition (2026) reference in `rules/who_expert_rules.yaml`
  and single-file loader priority (`who_catalogue_v3.tsv.gz`, `who_catalogue.tsv.gz`, legacy
  `who_catalogue_v2.tsv.gz`) with per-drug WHO group parsing in `rules_loader.py` and
  `--who-catalogue-version` in `scripts/build_rules.py`.
- Additive JSON fields `drug_who_groups`, `drug_base_calls`, and `EpistasisOutcome.ambiguous_drugs`
  (`OUTPUT_SCHEMA_VERSION = "1.2.0"`).
- Optional `--xdr-lod` sensitivity override in `tbscape audit` (validated finite in `[0.0, 1.0]`).
- Support for gzipped `*.vcf.gz` and `*.regions.bed.gz` inputs, multi-allelic VCF splitting,
  `INFO/AD_ALT` fallback, and companion VCF enrichment (`--vcf-dir`) in `scripts/compare_pdst.py`.
- Audit transparency warnings: `RESISTANCE_VARIANT_FILTERED_AS_NOISE`,
  `CUMULATIVE_SUBLOD_UNPHASED_ASSUMPTION`, `ASSAY_LOD_UNVERIFIED_MISSING_VAF`,
  `PARTIAL_DELETION_AUDIT_LIMITED_REGION_BED`, and `EIS_PROMOTER_LOF_EPISTASIS_CANDIDATE`.
- Focused regression suites `tests/unit/test_v1_1_0_biology_regressions.py` and
  `tests/unit/test_v1_1_0_io_and_security.py`.

### Fixed
- BPaLM Tier 1 large deletions and variant-level SV deletions now emit
  `ASSAY_BLIND_SPOT_BPALM` while respecting `Rv0678` epistasis overrides.
- `Rv0678` deletion and partial `mmpL5`/`mmpS5` deletion handling now enforce pigeonhole
  non-disjointness with clonal double-mutant specificity preservation, `atpE` plus ambiguous
  `mmpL5` clofazimine propagation, independent non-`Rv0678` resistance preservation,
  `mmpS5`-only clinical evidence caveats, and `primary_call = "EPISTATICALLY_SUSCEPTIBLE"`.
- Per-drug WHO grades remain isolated on multi-drug variants across `TB-Profiler` JSON/TXT
  and local WHO catalogue loaders; Tier 1 LoF upgrades touch only `who_group in (None, 3)` so
  explicit Group 4/5 benign calls stay intact.
- Consequence normalization covers `ablation`/`exon_loss`, `initiator_codon`, `downstream`,
  `intergenic`, and `non_coding`, alongside boundary-spanning indel probe overlap, sub-LoD
  neutral probe-shift gating, globally neutral checks, `rpoA`/`rpoC` exclusion from diagnostics
  and `primary_call`, noise-filtered `borderline_rif_mutation` gating, and coding/indel HGVS
  position inference.
- `major_min_dp` dropped from `20` to `10` (`2027.01.1`) to remove the non-monotonic
  `10-19x` major-variant discontinuity.
- Canonical H37Rv codon disambiguation protects `rpoB` `507-533` and `gyrB` `531-544`;
  RefSeq locus-tag normalization, `other_variants` drug scoping, `bpalm_who_group` consistency,
  and SV/`start_lost` coverage in `large_del_lof_flag` round out normalization and export.
- `mosdepth` processing filters non-MTBC contigs, rejects negative depths, scans the 3'-tail
  sliding window, scopes `overlaps_probe_window` to low-depth CDS bases, guards the raw-depth
  fallback, and deduplicates per-gene profiles.
- `scripts/compare_pdst.py` no longer assumes bedaquiline susceptibility on non-`Rv0678`
  candidates, `scripts/compare_mtbgt.py` replaces the ambiguous `"neg"` substring match, and
  all script JSON writers enforce `allow_nan=False`.

### Changed
- Extracted shared helpers across `coverage_auditor.py`, `mosdepth_loader.py`,
  `vcf_enricher.py`, `parsers.py`, `scripts/_refseq_specs.py`, and `scripts/_pdst_metrics.py`
  so every source module and script remains under 400 lines without breaking existing imports.
- `TIER_2_PUTATIVE_COMPENSATORY` notes now state single-isolate homoplasy limitations.
- Dropped unused `bam` (`pysam`) optional dependency from `pyproject.toml`, switched
  `Dockerfile` to direct `/app/.venv/bin/tbscape` execution, broadened WHO catalogue exclusions
  to `who_catalogue*.tsv.gz`, and enabled a post-core UI security test step in CI.

### Security
- Control-character (`CWE-117`) and 200-char length checks now guard `validate_sample_id()`.
- `read_text_bounded()` reads directly up to `max_bytes + 1` (FIFO/TOCTOU safe),
  `sanitize_csv_cell()` strips leading whitespace before checking formula prefixes, JSON
  loaders reject `NaN`/`Inf` constants, and CLI rejects invalid `--ultra-lod`/`--xdr-lod`.
- `rules_loader.py` blocks escaping symlinks and wraps YAML/JSON/CSV failures as exit code `3`.
- Rule downloads enforce HTTPS-only redirects under a `100 MiB` ceiling, while Streamlit caps
  aggregate batch uploads at `250 MiB`, allows `.vcf.gz`, and deduplicates colliding sample IDs.

## [1.0.1] - 2027-01-02

### Security
- Added `tbscape.security` helpers to reject path-traversal `sample_id` values (`CWE-22`) in
  `parsers.py`, `vcf_enricher.py`, and `mosdepth_loader.py`.
- Rejected non-finite floats (`NaN`, `Inf`) across Pydantic input models, parsers, and
  `mosdepth_loader.py`, and enforced `allow_nan=False` in `engine.dumps_deterministic()`.
- Neutralized spreadsheet formula prefixes (`CWE-1236`) across `export_master_csv()`,
  `render_master_csv()` (used by `app/streamlit_app.py`), and `scripts/compare_pdst.py`.
- Added plain-text (`100 MiB`) and streaming gzip (`512 MiB`) size bounds across all parsers
  and `rules_loader.py`, upload size/count limits and temp-path scrubbing in
  `app/streamlit_app.py`, and deterministic exit code `4` error handling in `cli.py`.
- Hardened `Dockerfile` with pinned `uv==0.13.15` and read-only `/app` permissions for the
  non-root runtime user.
- Replaced `urllib.request.urlretrieve` in `scripts/build_rules.py` with an HTTPS-only
  streaming downloader verifying pinned SHA-256 digests for RefSeq `NC_000962.3`.
- Migrated GitHub Actions workflows to Node.js 24 native SHA-pinned actions and header-based
  fetch authentication without persisting `GITHUB_TOKEN` in `.git/config`.
- Enabled Ruff flake8-bandit (`S`) checks in `pyproject.toml`, replaced runtime `assert`
  statements in `epistasis_engine.py` and `scripts/compare_pdst.py`, and added `SECURITY.md`
  plus `.github/dependabot.yml`.

## [1.0.0] - 2027-01-02

Initial public release of TBScape (`rules/` bundle `2027.01.0`, manifest SHA-256
`b3185ad727f6`, `OUTPUT_SCHEMA_VERSION = "1.1.0"`).

### Added
- Checksum-locked H37Rv (`NC_000962.3`) rule bundle (`rules/`, 11 manifest-verified files):
  29 core loci, 307 masked repetitive intervals (`8.63%` of H37Rv), flanked (`±1 kb`) and
  strict `0 bp`-flank CDS BED files, nomenclature aliases (`rpoB`, `gyrB`, `fabG1-inhA`),
  neutral lineage exclusions, WHO expert rules, and thresholds generated by
  `scripts/build_rules.py`.
- Variant normalization (`normalizer.py`), WHO v2 Groups 1 to 5 and Tier 1 LoF grading
  (`epistasis_engine.py`), allele-frequency-aware `Rv0678`-`mmpL5`/`mmpS5` epistasis (with
  direct `atpE` precedence and selective clofazimine override), and independent read-level
  heteroresistance tiering (`FIXED_VARIANT`, `MAJOR_HETERORESISTANCE`,
  `MINOR_HETERORESISTANCE_WARNING`, `FILTERED_NOISE`).
- Rapid assay probe-window simulator (`diagnostic_sim.py`) for `Xpert MTB/RIF Classic`
  (LoD `0.50`), `Xpert MTB/RIF Ultra` (LoD `0.20`), and `Xpert MTB/XDR` (LoD `0.20`) with
  6 active categories plus `CONCORDANT_SUSCEPTIBLE`, co-occurring detectable on-target signal
  precedence over `ESCAPE_LARGE_DELETION`, and separate `bpalm_xdr_blind_spot_flag` vs
  `bpalm_group3_monitored_flag` indicators.
- Companion VCF read-level enrichment (`vcf_enricher.py`, `--vcf` / `--vcf-dir`): attaches
  `freeBayes`-style `mean_bq = QA/AO`, `mean_mq = MQM`, informational `qual` (no hard diploid
  `QUAL < 20` filter), and `SAF`/`SAR` strand counts, plus `OXIDATIVE_DAMAGE_SAMPLE_CAUTION`
  and `VCF_COMPLEX_RECORD_UNMATCHED` sample warnings.
- QC gating (`PASS`, `LOW_DEPTH_CAUTION`, `FAIL_QC`), masked median-depth calculation, and
  50-bp sliding-window or region-mean deletion auditing (`mosdepth_loader.py`,
  `coverage_auditor.py`) with `HIGH_CONFIDENCE`, `MODERATE_CONFIDENCE`
  (`MULTI_KB_DELETION_SPANNING_FLANKS` / `REGION_MEAN_NO_FLANK_DATA`), and
  `CHECK_LOW_MAPPABILITY` labels plus `overlaps_probe_window` tracking.
- Compensatory mutation stratification (`rpoA`, `rpoC`, `oxyR-ahpC`) and Walker (2013) SNP
  clustering (`compensatory_scorer.py`).
- Parsers for native JSON, `TB-Profiler` v4 to v6 JSON, `TB-Profiler` v6 `.txt`, annotated
  VCF, `snp-dists` TSV, and `mosdepth` summary/region/per-base inputs, preserving missing
  numeric values as `null`.
- Optional local `who_catalogue_v2.tsv.gz` loader (not redistributed in this MIT package;
  users obtain it directly from WHO under CC BY-NC-SA 3.0 IGO).
- Deterministic JSON and accession-sorted cohort CSV exporter (`cohort_exporter.py`), Typer
  CLI (`validate-rules`, `audit`, `batch`, `--version` / `-V`; exit codes `0`, `2`, `3`, `4`),
  and optional local Streamlit interface (`app/streamlit_app.py`).
- Wheel rules bundling (`tbscape/_rules/`) excluding `who_catalogue_v2.tsv.gz`, hardened
  non-root `Dockerfile` with `.dockerignore` (Docker/Podman/Apptainer compatible), GitHub
  Actions CI, and PyPI Trusted Publishing workflow (`.github/workflows/publish-pypi.yml`).
- Benchmark and comparator scripts (`scripts/benchmark_tbscape.py`,
  `scripts/compare_benchmarks.py`, `scripts/compare_pdst.py`, `scripts/compare_mtbgt.py`),
  20 H37Rv-verified synthetic edge cases (`tests/fixtures/`), and 67 automated unit tests
  (90% line coverage).
- Technical documentation (`README.md`, `docs/methodology.md`, `docs/validation_report.md`,
  `docs/benchmarks/README.md`, `docs/benchmarks/synthetic_scaling.{json,md}`).
