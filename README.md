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

Companion `--vcf` (`audit`) and `--vcf-dir` (`batch`) options enrich pre-annotated inputs (such as `TB-Profiler` JSONs) with exact read-level VCF metrics (`mean_bq = QA/AO`, `mean_mq = MQM`, `qual`, `SAF`/`SAR`). Standalone `-f vcf` mode expects VCFs pre-annotated with `INFO/GENE` and `HGVS`; TBScape does not perform full variant-effect annotation.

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
docker build -t tbscape:1.2.0 .
docker run --rm tbscape:1.2.0 --version

# Drop-in rootless alternative:
podman build -t tbscape:1.2.0 .
podman run --rm tbscape:1.2.0 --version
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

Audit a single `TB-Profiler` JSON, `TB-Profiler` v6 `.txt`, native JSON, or VCF file (optionally enriched with a companion VCF):

```bash
uv run tbscape audit --input sample.json --format tbprofiler --vcf sample.vcf --output sample_audit.json
```

Audit a directory of samples and export a cohort CSV table (with optional companion VCF directory, `mosdepth` per-base, region, or summary outputs, and an optional `snp-dists` pairwise matrix):

```bash
uv run tbscape batch \
  --input-dir runs \
  --format tbprofiler \
  --vcf-dir runs/vcf \
  --mosdepth-dir runs/mosdepth \
  --snp-dists runs/snp_dists.tsv \
  --output-csv runs/tbscape_master.csv
```

Launch the local Streamlit interface:

```bash
uv run streamlit run app/streamlit_app.py
```

Exit codes: `0` completed (including samples flagged `FAIL_QC`), `2` CLI or missing file error, `3` `rules/manifest.json` checksum mismatch, `4` unparseable input file.

## Validation Summary

- Automated test suite: `uv run pytest -v --cov=tbscape --cov-report=term-missing` (`83` tests, `90%` line coverage across `16` source modules, covering rule integrity, `20` H37Rv-verified synthetic edge cases in `tests/fixtures/`, parser/CLI contracts, VCF enrichment, deletion confidence, epistasis pigeonhole rules, per-drug WHO isolation, security controls, and regression checks).
- Historical multi-cohort evaluation (`v1.0.0`, rule bundle `2027.01.0`, manifest SHA-256 `b3185ad727f6`, WHO 2nd edition, `N = 1,020` public MTBC WGS runs; `N = 1,019` excluding technical replica `ERR13290877`):
  - Clinical pDST (`n = 465` max across `14` drugs): statistically equivalent to `TB-Profiler v6.6.4` on identical upstream variants across all `14` drugs (exact McNemar `p >= 0.50`). Sensitivity ranged from `90.7%–97.6%` on first-line drugs (rifampicin `94.6%` / `95.5%`, `κ = 0.9016`) down to `10.0%–37.2%` on newer BPaLM drugs (bedaquiline `35.0%`, linezolid `37.2%`, clofazimine `16.7%`, delamanid `10.0%`; pretomanid pDST unavailable; capreomycin `n = 3` resistant).
  - `Rv0678`–`mmpL5` epistasis: reclassified `8 / 8` isolates from one clonal sublineage `4.11` cluster (`3 / 3` CRyPTIC isolates with pDST tested BDQ/CFZ-susceptible; `piezo 0.10.2` without epistasis override produced `3` extra false positives per drug). Ambiguous/heterogeneous and natural `lineage 1.1.1.1` double-mutant branches were not observed clinically and remain verified on synthetic edge cases.
  - Companion VCF enrichment and deletions: populated `mean_bq` (`QA/AO`) for `60,132 / 62,348` variants (`96.45%`); identified `11` Tier 1 gene-level deletions across `9` unique strains (`2` complete `fbiD` deletions tested `DLM=S`), while `11 / 17` (`64.7%`) partial deletions `>= 50 bp` were missed by region-mean BED files alone (`1,009 / 1,020` runs). Per-base partial deletion calling applies `max(50 bp, 10% CDS)` (e.g., `223 bp` in `katG`, `258 bp` in `fbiC`, `290 bp` in `mmpL5`).
  - Diagnostic auditing: `125` Xpert Ultra/XDR escapes (`124` at `N = 1,019`), `88` BPaLM blind spots, `195` compensatory variants, and `994 / 1,020` (`97.45%`) Xpert Ultra `rpoB` agreement with `MTBGT` plus `8` VCF-verified RRDR mutations absent from the `MTBGT` probe table (`2 / 3` with pDST were `RIF=R`; `1` `p.Asp435Ala` was `RIF=S`).
  - Performance: real-world batch (`N = 1,020` with companion VCFs, `mosdepth` loading, JSON, and CSV export) finished in `120.6 s` (`243.66 MiB` peak RSS); separate synthetic in-memory scaling (`N = 1,523`, no VCF/`mosdepth` I/O) ran in `0.57 s` engine time (`0.79 s` with export, `6.80 MiB` peak Python memory).
- Full 14-drug table and limitations: [docs/validation_report.md](docs/validation_report.md) and [docs/benchmarks/synthetic_scaling.md](docs/benchmarks/synthetic_scaling.md).

## Documentation

| File | Contents |
| :--- | :--- |
| [docs/methodology.md](docs/methodology.md) | H37Rv coordinate contract, WHO v2 rules, epistasis, probe-escape taxonomy, deletion audit, and CSV schema |
| [docs/validation_report.md](docs/validation_report.md) | `N = 1,020` multi-cohort validation summary, 14-drug pDST table, comparator notes, and limitations |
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
├── pyproject.toml            # Package configuration (uv + Python 3.12+)
├── app/streamlit_app.py      # Optional local Streamlit interface
├── docs/                     # Methodology, validation report, and benchmarks
├── rules/                    # Checksum-locked H37Rv YAML/BED/JSON rule bundle
├── scripts/                  # Rule builder and benchmark/comparison scripts
├── src/tbscape/              # Core Python package and CLI
└── tests/                    # Golden fixtures and pytest suites
```
