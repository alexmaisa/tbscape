# TBScape

TBScape is an offline Python CLI and library that audits *Mycobacterium tuberculosis* complex (MTBC) whole-genome sequencing (WGS) outputs from `TB-Profiler`, VCF files, and `mosdepth`. The package evaluates rapid molecular assay probe coverage (`Xpert MTB/RIF Classic`, `Xpert MTB/RIF Ultra`, `Xpert MTB/XDR`, and BPaL/BPaLM loci), targeted large deletions and loss-of-function (LoF) variants, allele-frequency-aware `Rv0678` to `mmpL5`/`mmpS5` epistasis, tiered heteroresistance, and compensatory mutations (`rpoA`, `rpoC`, `oxyR-ahpC`).

- Author: Benny Alexander Maisa, Department of Medicine, Faculty of Medicine, Universitas Negeri Padang
- License: MIT ([LICENSE](LICENSE))
- Reference genome: *M. tuberculosis* H37Rv (`NC_000962.3` / `AL123456.3`, 4,411,532 bp)
- Mutation standard: WHO *Catalogue of mutations in M. tuberculosis complex and their association with drug resistance* (3rd edition, 2026; single-catalog legacy compatibility with 2nd edition, 2023)

## Scope and Limitations

TBScape is intended for research and surveillance auditing. The software does not replace phenotypic drug susceptibility testing (pDST), guide individual patient prescribing, or process nontuberculous mycobacteria (NTM) or plasmid-bearing non-MTBC organisms. It performs no read alignment, de novo assembly, core-genome alignment, or phylogenetic inference.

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

- Automated test suite: `uv run pytest -v --cov=tbscape --cov-report=term-missing` (`91` tests, `89%` line coverage across `23` source modules). The suite covers H37Rv rule and allele integrity, `20` golden biological edge cases in `tests/fixtures/`, parser and CLI contracts, multi-caller VCF enrichment, deletion confidence and fail-closed `regions.bed` gating, binomial Wilson 95% epistasis clonality, per-drug WHO isolation, fail-closed minor heteroresistance, and security controls `S-01`–`S-07`.
- Offline synthetic scaling (`v1.2.1`, schema `1.3.0`, rule bundle `2027.01.2`, manifest SHA-256 `f2e5df4b372c`, `N = 1,523` in-memory samples without VCF or `mosdepth` I/O): `2.15 s` engine time (`2.37 s` with JSON and CSV export), `8.33 MiB` peak Python memory, and `58.55 MiB` peak RSS. Reproducible offline via `scripts/benchmark_tbscape.py`.
- External cohort evaluation: multi-cohort benchmarking on public MTBC WGS datasets (`N = 1,020` runs across CRyPTIC, Beckert et al., and Guo et al., compared against `TB-Profiler`, `piezo`, `gnomonicus`, and `MTBGT`) is archived with the accompanying manuscript and Zenodo reproducibility package.
- Verification details and scaling tables: [docs/validation_report.md](docs/validation_report.md) and [docs/benchmarks/synthetic_scaling.md](docs/benchmarks/synthetic_scaling.md).

## Documentation

| File | Contents |
| :--- | :--- |
| [docs/methodology.md](docs/methodology.md) | H37Rv coordinate contract, WHO 3rd Ed. (2026) / legacy 2nd Ed. (2023) rules, epistasis, probe-escape/dropout taxonomy, deletion audit, and CSV schema |
| [docs/validation_report.md](docs/validation_report.md) | Software verification summary, offline synthetic scaling results, external evaluation protocol, and methodological limitations |
| [docs/benchmarks/README.md](docs/benchmarks/README.md) | Synthetic scaling artifacts, public pDST sources, and external comparison commands |

## Repository Layout

```text
tbscape/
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
