# TBScape

TBScape is an offline Python CLI and library that audits *Mycobacterium tuberculosis* complex (MTBC) whole-genome sequencing (WGS) outputs from `TB-Profiler`, VCF files, and `mosdepth`. The package evaluates rapid molecular assay probe coverage (`Xpert MTB/RIF Classic`, `Xpert MTB/RIF Ultra`, `Xpert MTB/XDR`, and BPaL/BPaLM loci), targeted large deletions and loss-of-function (LoF) variants, allele-frequency-aware `Rv0678` to `mmpL5`/`mmpS5` epistasis, tiered heteroresistance, and compensatory mutations (`rpoA`, `rpoC`, `oxyR-ahpC`).

- Author: Benny Alexander Maisa, Department of Medicine, Faculty of Medicine, Universitas Negeri Padang
- License: MIT ([LICENSE](LICENSE))
- Reference genome: *M. tuberculosis* H37Rv (`NC_000962.3` / `AL123456.3`, 4,411,532 bp)
- Mutation standard: WHO *Catalogue of mutations in M. tuberculosis complex and their association with drug resistance* (3rd edition, 2026; single-catalog legacy compatibility with 2nd edition, 2023)

## Scope and Limitations

TBScape serves research and surveillance auditing. The software does not replace phenotypic drug susceptibility testing (pDST), guide individual patient prescribing, or process nontuberculous mycobacteria (NTM) or plasmid-bearing non-MTBC organisms. It performs no read alignment, de novo assembly, core-genome alignment, or phylogenetic inference.

For standalone VCF inputs without `INFO/WHO_GROUP` tags, native grading covers Tier 1 LoF rules and borderline `rpoB` markers (flagged with `BORDERLINE_RIF_NATIVE_GRADED`). Full offline SNP and missense WHO grading on raw VCFs requires supplying a single local catalog (`who_catalogue_v3.tsv.gz` primary, or legacy `who_catalogue_v2.tsv.gz`) externally via `scripts/build_rules.py --who-catalogue`. WHO Mutation Catalogues are licensed under **CC BY-NC-SA 3.0 IGO** and are **not** redistributed inside this MIT-licensed repository.

Key analytical caveats reported explicitly in outputs:

- Short-read unphased epistasis uses binomial Wilson one-sided 95% clonality (`VAF >= 0.90`, lower bound `>= 0.85`) and cannot exclude 1–10% intact-pump subclones without long-read phasing or pDST.
- `8-oxoG` detection uses `F1R2`/`F2R1` orientation tags when present; otherwise it emits `OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION`.
- *In silico* probe windows approximate linear 1D genomic overlap and do not model molecular beacon probe melting thermodynamics (except explicit Ultra Tm-excluded silent variants).
- BPaLM drugs with low genotypic sensitivity or unvalidated clinical pDST carry explicit `drug_npv_caveats`.

Companion `--vcf` (`audit`) and `--vcf-dir` (`batch`) options enrich pre-annotated inputs (such as `TB-Profiler` JSONs) with exact read-level VCF metrics across `freeBayes`, `bcftools`, `GATK/Mutect2`, and `LoFreq` (`mean_bq`, `mean_mq`, `qual`, strand alt counts, and orientation tags) while enforcing `FILTER` status unless `--include-filtered-vcf` is passed. Standalone `-f vcf` mode expects VCFs pre-annotated with `INFO/GENE` and `HGVS`; TBScape does not perform full variant-effect annotation.

## Architecture

Genomic coordinates, probe intervals, WHO grading rules, neutral lineage exclusions, and QC thresholds are stored in versioned data files under `rules/` and checked against SHA-256 digests in `rules/manifest.json` before execution. The core package in `src/tbscape/` loads these 11 manifest-locked files at runtime rather than hardcoding coordinates or catalog tables, writing the manifest digest into JSON and CSV outputs (and `bundle_version` into JSON outputs).

Key design properties:

- Programmatic RefSeq `NC_000962.3` rule extraction across 29 core loci and 19 canonical codons, preventing `pepQ` false masking and isolating streptomycin-only `rrs` mutations (`n.517C>T`, `n.878G>A`) from aminoglycoside/capreomycin probes.
- Dual `TB-Profiler` v6 support (JSON and tabular `.txt`) that preserves missing numeric fields (`dp`, `ad_alt`, `vaf`, `mean_bq`, `mean_mq`, `qual`) as `null` rather than coercing missing values to zero.
- Offline deterministic execution with sorted JSON keys and accession-sorted CSV rows.

## Installation

Requires Python 3.12+.

### From PyPI

```bash
pip install tbscape
# or isolated CLI install via uv:
uv tool install tbscape
```

### From source (`uv`)

```bash
git clone https://github.com/alexmaisa/tbscape.git
cd tbscape
uv sync
```

For the optional Streamlit interface:

```bash
uv sync --extra ui
```

### Container (Docker, Podman, or Apptainer)

```bash
docker build -t tbscape:1.2.1 .
docker run --rm tbscape:1.2.1 --version

# Drop-in rootless alternative:
podman build -t tbscape:1.2.1 .
podman run --rm tbscape:1.2.1 --version
```

The OCI image also runs on HPC clusters via Apptainer/Singularity once built or pulled from a container registry.

## Usage

Check installed package and output schema versions:

```bash
uv run tbscape --version
```

Verify checksum integrity of the rules bundle:

```bash
uv run tbscape validate-rules
```

Audit a single `TB-Profiler` JSON, `TB-Profiler` v6 `.txt`, native JSON, or VCF file (optionally enriched with a companion VCF; add `--include-filtered-vcf` only when explicitly bypassing `FILTER` rejection):

```bash
uv run tbscape audit --input sample.json --format tbprofiler --vcf sample.vcf --output sample_audit.json
```

Audit a directory of samples and export a cohort CSV table (with optional companion VCF directory, `mosdepth` per-base or summary outputs, and an optional `snp-dists` pairwise matrix). `mosdepth` `regions.bed(.gz)` inputs without `per-base.bed.gz` are rejected fail-closed (exit code `4`) unless `--allow-degraded-region-bed` is explicitly passed:

```bash
uv run tbscape batch \
  --input-dir runs \
  --format tbprofiler \
  --vcf-dir runs/vcf \
  --mosdepth-dir runs/mosdepth \
  --allow-degraded-region-bed \
  --snp-dists runs/snp_dists.tsv \
  --output-csv runs/tbscape_master.csv
```

Launch the local Streamlit interface:

```bash
uv run streamlit run app/streamlit_app.py
```

Exit codes: `0` completed (including samples flagged `FAIL_QC`), `2` CLI or missing file error, `3` `rules/manifest.json` checksum mismatch, `4` unparseable input file.

## Validation Summary

- Automated test suite: `uv run pytest -v --cov=tbscape --cov-report=term-missing` (`91` tests, `89%` line coverage across `23` source modules, covering rule integrity and H37Rv allele verification, `20` golden edge cases in `tests/fixtures/`, parser/CLI contracts, multi-caller VCF enrichment, deletion confidence and fail-closed `regions.bed` gating, binomial Wilson 95% epistasis clonality, per-drug WHO isolation, fail-closed minor heteroresistance, and security controls `S-01`–`S-07`).
- Multi-cohort re-evaluation (`v1.2.1`, schema `1.3.0`, rule bundle `2027.01.2`, manifest SHA-256 `f2e5df4b372c`, `N = 1,020` public MTBC WGS runs; `N = 1,019` excluding technical replica `ERR13290877`; `--allow-degraded-region-bed` applied to `996` non-`FAIL_QC` region-only runs):
  - Clinical pDST (`n = 465` max across `14` drugs): sensitivity ranged from `90.68%–97.62%` on first-line drugs (rifampicin `94.64%` / `95.52%`, `κ = 0.9016`), `51.02%` amikacin and `71.05%` kanamycin (improving from `48.98%` / `68.42%` in `v1.0.0` after lowering `major_min_dp` from `20` to `10`), and `10.00%–37.21%` on BPaLM drugs (bedaquiline `35.00%` / `94.30%`, clofazimine `18.33%` / `92.20%`, linezolid `37.21%` / `100.00%`, delamanid `10.00%` / `98.62%`; pretomanid pDST unavailable; capreomycin `n = 3` resistant).
  - `Rv0678`–`mmpL5` epistasis: all `8 / 8` isolates from one clonal sublineage `4.11` cluster passed binomial Wilson one-sided 95% clonality (`min lower bound = 0.8808`; `3 / 3` CRyPTIC isolates tested BDQ/CFZ-susceptible). Both minor-only `Rv0678` isolates (`ERR2510260`, `ERR553357`) preserved `RESISTANT_MINOR_HETERO` across `bdq_epistasis_status`, bedaquiline, and clofazimine.
  - Compensatory filtering: excluding neutral lineage markers `rpoC p.Gly594Glu` (`53` samples) and `p.Glu1092Asp` (`2` samples) reduced compensatory calls from `195` (`v1.0.0`) to `158` (`-19%`) while upgrading `rpoC p.Ala172Val` (`20`) and `p.Pro1040Arg` (`7`) to Tier 1.
  - Companion VCF enrichment and deletions: populated `mean_bq` and `mean_mq` for `60,192 / 62,348` variants (`96.54%`; up from `96.45%` via canonical trimming), reduced `VCF_COMPLEX_RECORD_UNMATCHED` from `42` to `39` samples, flagged `1` failed-`FILTER` variant, marked `7` oxidative-damage bursts as `OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION` (no `F1R2`/`F2R1` tags), and kept `100` minor candidates lacking read metrics as `UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED`. Identified `11` Tier 1 gene-level deletions across `9` unique strains (`2` complete `fbiD` deletions tested `DLM=S`, flagged `FBID_DLM_CROSS_RESISTANCE_UNCERTAIN`).
  - Diagnostic auditing: `121` Xpert Ultra/XDR escapes (`121` at `N = 1,019`; `0` probe dropouts), `91` BPaLM blind spots, `450` Group 3 monitored isolates, and `994 / 1,020` (`97.45%`) Xpert Ultra `rpoB` parity with `MTBGT`.
  - Performance: real-world batch (`N = 1,020` with companion VCFs, `mosdepth` loading, and CSV export) ran in `140.56 s`; separate synthetic in-memory scaling (`N = 1,523`, no VCF/`mosdepth` I/O) ran in `2.15 s` engine time (`2.37 s` with export, `8.33 MiB` peak Python memory, `58.55 MiB` peak RSS).
- Full 14-drug table, `v1.0.0` → `v1.2.1` deltas, and limitations: [docs/validation_report.md](docs/validation_report.md) and [docs/benchmarks/synthetic_scaling.md](docs/benchmarks/synthetic_scaling.md).

## Documentation

| File | Contents |
| :--- | :--- |
| [docs/methodology.md](docs/methodology.md) | H37Rv coordinate contract, WHO 3rd Ed. (2026) / legacy 2nd Ed. (2023) rules, epistasis, probe-escape/dropout taxonomy, deletion audit, and CSV schema |
| [docs/validation_report.md](docs/validation_report.md) | `N = 1,020` multi-cohort validation summary (`v1.2.1` with `v1.0.0` deltas), 14-drug pDST table, comparator notes, and limitations |
| [docs/benchmarks/README.md](docs/benchmarks/README.md) | Synthetic scaling artifacts, public pDST sources, and external comparison commands |

## Repository Layout

```text
tbscape/
├── AGENTS.md                 # Development rules and scientific invariants
├── CHANGELOG.md              # Release history
├── CITATION.cff              # Citation metadata
├── CONTRIBUTING.md           # Contribution guidelines and quality checks
├── Dockerfile                # Python 3.12 container image
├── LICENSE                   # MIT License
├── README.md                 # Project overview and usage
├── SECURITY.md               # Supported versions and security controls
├── pyproject.toml            # Package configuration (uv + Python 3.12+)
├── app/streamlit_app.py      # Optional local Streamlit interface
├── docs/                     # Methodology, validation report, and benchmarks
├── rules/                    # Checksum-locked H37Rv YAML/BED/JSON rule bundle
├── scripts/                  # Rule builder and benchmark/comparison scripts
├── src/tbscape/              # Core Python package and CLI
└── tests/                    # Golden fixtures and pytest suites
```
