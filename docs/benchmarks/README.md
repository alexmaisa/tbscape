# Benchmark Artifacts and External Comparator Commands

| File | Description |
| :--- | :--- |
| `synthetic_scaling.json` / `.md` | In-memory offline scaling benchmark (`N = 20, 100, 500, 1523`). |

For software verification details, synthetic scaling notes, and the external cohort evaluation
protocol (`N = 1,020` public MTBC WGS runs evaluated alongside `TB-Profiler v6.6.4`,
`piezo 0.10.2`, `gnomonicus 3.2.2`, and `MTBGT`), see
[../validation_report.md](../validation_report.md). Full empirical pDST tables, per-sample
audit outputs, and statistical reproduction scripts are archived separately with the
accompanying manuscript on Zenodo.

## Public pDST Data Sources

Matched phenotypic DST and quantitative MIC data used in external validation originate from
three open-access publications (not redistributed raw inside this MIT repository):

- **The CRyPTIC Consortium (2022):** *PLoS Biology*, `20(8)`, e3001721.
  DOI `10.1371/journal.pbio.3001721`.
- **Beckert et al. (2020) (`PRJEB37777`):** *Genome Medicine*, `12`, 104 (Additional file 1,
  Tables S1 to S3).
- **Guo et al. (2022) (`PRJNA766993`, *in vitro* bedaquiline):** *Frontiers in Cellular and
  Infection Microbiology*, `12`, 807095. DOI `10.3389/fcimb.2022.807095`.

## External pDST Comparison (`scripts/compare_pdst.py`)

After formatting matched rows into `runs/pdst_truth.csv`
(`accession_id,rifampicin,bedaquiline,...`), evaluate drug calls from audit JSON files
(`--tbscape-json-dir`) or raw inputs (`--tbscape-input-dir`, supporting optional `--vcf-dir`,
`--mosdepth-dir`, and `--allow-degraded-region-bed`) because `tbscape_master.csv` does not carry
per-drug `drug_*` columns. `compare_pdst.py` keeps `levofloxacin`, `moxifloxacin`,
`ofloxacin`, and `ciprofloxacin` separate (while supporting aggregate `fluoroquinolones`) and
emits three sensitivity analyses per drug:
`sensitivity_analysis_ambiguous_as_resistant`, `sensitivity_analysis_ambiguous_as_susceptible`,
and `sensitivity_analysis_excluding_minor_hetero`:

```bash
uv run python scripts/compare_pdst.py \
  --tbscape-json-dir runs/audits_json \
  --pdst-table runs/pdst_truth.csv \
  --output-json runs/tbscape_vs_pdst.json
```

## External `MTBGT` Comparison (`scripts/compare_mtbgt.py`)

After generating `MTBGT` outputs (`sample_id,xpert_ultra_call`) for identical sample IDs:

```bash
uv run python scripts/compare_mtbgt.py \
  --tbscape-csv runs/tbscape_master.csv \
  --mtbgt-table runs/mtbgt_summary.tsv \
  --output-json runs/tbscape_vs_mtbgt.json
```
