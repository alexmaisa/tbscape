# Verification and Benchmarking Summary (TBScape v1.2.1)

Technical summary of automated verification, offline synthetic scaling, and external evaluation
scope for TBScape `v1.2.1` (`rules/` bundle `2027.01.2`, manifest SHA-256 `f2e5df4b372c`,
`OUTPUT_SCHEMA_VERSION = "1.3.0"`). Empirical multi-cohort pDST tables, per-sample audit
outputs, statistical JSON summaries, and manuscript reproduction scripts are archived
separately with the accompanying preprint and Zenodo companion package rather than bundled
inside this MIT software repository.

## 1. Software Verification and Test Coverage

- Automated test suite (`uv run pytest -v --cov=tbscape --cov-report=term-missing`): `91` tests
  and `89%` line coverage across `23` source modules.
- Rule bundle and reference checks (`tests/unit/test_rules_integrity.py`,
  `uv run tbscape validate-rules`): verifies SHA-256 checksums and schema validity across all
  `11` manifest-locked files in `rules/`, programmatic RefSeq `NC_000962.3` coordinates across
  `29` core loci and `19` canonical codons, and YAML reference alleles against H37Rv.
- Biological edge-case fixtures (`tests/fixtures/`): `20` deterministic synthetic clinical cases
  (`GC01`-`GC20`) verifying `rpoB` RRDR, legacy, off-target, Ultra Tm-silent, and
  minor-heteroresistance handling, `fabG1-inhA` operon separation, `gyrB` Camus vs legacy
  numbering, `katG` probe-dropout vs wild-type false-negative deletions, `ethA` frameshift LoF,
  `Rv0678`-`mmpL5`/`mmpS5` epistasis and `atpE` precedence, neutral lineage exclusions, and
  `FAIL_QC` deletion suppression.
- Regression and security coverage (`tests/unit/test_v1_1_0_*.py`,
  `tests/unit/test_v1_2_0_p0_p1_regressions.py`): verifies binomial Wilson one-sided 95%
  clonality (`VAF >= 0.90`, lower bound `>= 0.85`), fail-closed `regions.bed` rejection without
  `--allow-degraded-region-bed`, fail-closed minor heteroresistance
  (`UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED`), multi-caller VCF `FILTER` and metric extraction
  (`freeBayes`, `bcftools`, `GATK/Mutect2`, `LoFreq`), per-drug WHO isolation, deterministic
  JSON and CSV output ordering, and security controls `S-01` to `S-07` (`CWE-22`, `CWE-117`,
  `CWE-1236`, BED bounds and overlaps, VCF caps, linear HGVS parsing, and bounded reads).

## 2. Offline Synthetic Scaling Benchmark

Synthetic scaling is reproducible offline via
`uv run python scripts/benchmark_tbscape.py --sizes 20 100 500 1523` using in-memory inputs
without companion VCF or `mosdepth` I/O. Full cohort-size rows and machine-readable output are
recorded in [benchmarks/synthetic_scaling.md](benchmarks/synthetic_scaling.md) and
`docs/benchmarks/synthetic_scaling.json`.

At `N = 1,523` (`v1.2.1`, manifest `f2e5df4b372c`), TBScape completed in `2.15 s` engine time
(`708.8` samples/s) and `0.22 s` JSON and CSV export (`2.37 s` total), with `8.33 MiB` peak
Python memory allocation, `58.55 MiB` peak RSS, `6.56 MiB` JSON output, and `439.9 KiB` master
CSV.

## 3. External Cohort Evaluation Scope

- Public MTBC WGS cohort: `N = 1,020` ENA/NCBI SRA runs (`465` clinical isolates with matched
  pDST across `14` drugs, `15` *in vitro* bedaquiline-selected isolates, and `540` surveillance
  or control runs) sourced from The CRyPTIC Consortium (2022), Beckert et al. (2020), and Guo
  et al. (2022). Public data citations and comparator scripts appear in
  [benchmarks/README.md](benchmarks/README.md).
- Inputs and comparators: upstream `TB-Profiler v6.6.4` JSONs, companion `freeBayes` VCFs,
  `mosdepth` `0 bp`-flank CDS region BEDs (`1,009` runs with explicit
  `--allow-degraded-region-bed`), and `per-base.bed.gz` profiles (`11` runs). Downstream calls
  are benchmarked against `TB-Profiler v6.6.4`, `piezo 0.10.2` (WHO v2.1 GARC1 catalog),
  `gnomonicus 3.2.2` (which requires Clockwork `FORMAT/COV` tags absent from `freeBayes`
  VCFs), and `MTBGT` for Xpert MTB/RIF Ultra `rpoB` calls.
- Archival boundary: to avoid version drift during manuscript peer review and respect
  third-party data licensing, complete 14-drug pDST contingency tables, exact McNemar
  statistics, sensitivity analyses, per-sample audit tables, and manuscript plotting scripts
  are released in the Zenodo companion archive linked to the accompanying preprint rather than
  duplicated in this MIT software repository.

## 4. Key Methodological Limitations

1. Paired comparisons against `TB-Profiler` and `piezo` evaluate identical upstream variant
   calls rather than independent FASTQ-to-variant pipelines.
2. Degraded `regions.bed` inputs cannot detect partial intra-gene deletions (`>= 50 bp`);
   partial-deletion auditing and separation of probe-dropout from wild-type escape require
   `per-base.bed.gz`.
3. Short-read unphased WGS cannot exclude 1-10% intact-pump subclones in `Rv0678` plus `mmpL5`
   LoF isolates without long-read phasing or pDST; `mmpS5`-only LoF remains flagged as putative
   (`EPISTASIS_PUTATIVE_MMPS5_CONFIRM_PDST`) pending phenotypic confirmation.
4. Genotypic sensitivity for BPaLM drugs (bedaquiline, clofazimine, linezolid, delamanid, and
   pretomanid) remains limited by current WHO Mutation Catalogue evidence and uncharacterized
   resistance mechanisms; outputs attach explicit `drug_npv_caveats`.
5. `transmission_cluster_tier` requires a whole-genome core-SNP distance matrix (`snp-dists`)
   and remains `NOT_PROVIDED` in targeted drug-gene workflows.
6. WHO Mutation Catalogues (`CC BY-NC-SA 3.0 IGO`) are not redistributed inside this MIT
   package; standalone unannotated VCF workflows must supply a local catalog
   (`who_catalogue_v3.tsv.gz` or legacy `who_catalogue_v2.tsv.gz`) via
   `scripts/build_rules.py --who-catalogue`.
