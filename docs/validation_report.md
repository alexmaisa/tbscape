# Validation Summary (`v1.0.0`, `N = 1,020`)

Technical summary of deterministic execution and comparator benchmarking for TBScape
`v1.0.0` (`rules/` bundle `2027.01.0`, manifest SHA-256 `b3185ad727f6`,
`OUTPUT_SCHEMA_VERSION = "1.1.0"`). Full per-sample audit tables, statistical JSON outputs,
and reproduction scripts are archived separately with the accompanying manuscript rather than
bundled in this MIT software repository.

## 1. Cohort Composition and QC Gates

- Total public MTBC WGS runs (ENA/NCBI SRA): `1,020` (`465` clinical isolates with pDST,
  `15` *in vitro* bedaquiline-selected isolates, `540` additional surveillance or control runs).
- Inputs: `1,020` `TB-Profiler v6.6.4` JSONs, `1,020` companion `freeBayes` VCFs, `1,009`
  `mosdepth` `0 bp`-flank CDS region BEDs, and `11` gzipped `per-base.bed.gz` profiles.
- QC status: `977` `PASS` (`95.8%`), `30` `LOW_DEPTH_CAUTION` (`2.9%`), `13` `FAIL_QC`
  (`1.3%`; deletion calling disabled).
- Technical replica sensitivity (`N = 1,019`): `ERR13290877` is a technical replica of
  `ERR4813382`; excluding it yields `124` Xpert Ultra/XDR escapes and `9` unique biological
  strains with Tier 1 deletions.

## 2. Paired Clinical pDST Comparison (`n = 465` max, 14 Drugs)

Evaluated on identical QC-eligible (`non-FAIL_QC`) clinical isolates across `TBScape v1.0.0`,
`TB-Profiler v6.6.4`, and `piezo 0.10.2` (loaded with WHO v2.1 GARC1 catalog). All three
tools evaluated the same upstream variant set, so this table measures downstream rule and
catalog differences rather than independent FASTQ variant calling.

| Drug | `n` | R (%) | TBScape Sens (95% CI) | TBScape Spec (95% CI) | Kappa | TB-Profiler Sens/Spec | McNemar TBS:TBP (`p`) | piezo Sens/Spec* | McNemar TBS:piezo (`p`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Rifampicin | 447 | 224 (50.1) | 94.6 (90.9-96.9) | 95.5 (91.9-97.5) | 0.9016 | 94.6 / 95.5 | 0:0 (1.0000) | 94.2 / 95.5 | 1:0 (1.0000) |
| Isoniazid | 453 | 249 (55.0) | 90.8 (86.5-93.8) | 95.6 (91.8-97.7) | 0.8582 | 90.4 / 95.6 | 1:0 (1.0000) | 85.1 / 99.0 | 14:7 (0.1892) |
| Ethambutol | 413 | 161 (39.0) | 90.7 (85.2-94.3) | 93.2 (89.5-95.8) | 0.8375 | 90.7 / 93.2 | 0:0 (1.0000) | 90.7 / 93.2 | 0:0 (1.0000) |
| Streptomycin | 253 | 104 (41.1) | 97.1 (91.9-99.0) | 98.7 (95.2-99.6) | 0.9591 | 97.1 / 98.7 | 0:0 (1.0000) | 97.1 / 98.7 | 0:0 (1.0000) |
| Pyrazinamide | 105 | 84 (80.0) | 97.6 (91.7-99.3) | 90.5 (71.1-97.4) | 0.8810 | 97.6 / 90.5 | 0:0 (1.0000) | 89.3 / 90.5 | 7:0 (0.0156) |
| Ethionamide | 310 | 105 (33.9) | 73.3 (64.2-80.9) | 89.3 (84.3-92.8) | 0.6349 | 72.4 / 89.3 | 1:0 (1.0000) | 58.1 / 91.7 | 16:5 (0.0266) |
| Fluoroquinolones | 326 | 118 (36.2) | 80.5 (72.5-86.7) | 99.5 (97.3-99.9) | 0.8339 | 80.5 / 99.5 | 0:0 (1.0000) | 80.5 / 99.5 | 0:0 (1.0000) |
| Amikacin | 323 | 49 (15.2) | 49.0 (35.6-62.5) | 98.9 (96.8-99.6) | 0.5871 | 51.0 / 98.9 | 0:1 (1.0000) | 51.0 / 99.6 | 0:3 (0.2500) |
| Kanamycin | 199 | 38 (19.1) | 68.4 (52.5-80.9) | 99.4 (96.6-99.9) | 0.7623 | 71.0 / 99.4 | 0:1 (1.0000) | 60.5 / 99.4 | 4:1 (0.3750) |
| Capreomycin | 123 | 3 (2.4) | 66.7 (20.8-93.8) | 100.0 (96.9-100.0) | 0.7960 | 66.7 / 100.0 | 0:0 (1.0000) | 66.7 / 100.0 | 0:0 (1.0000) |
| Bedaquiline | 198 | 40 (20.2) | 35.0 (22.1-50.5) | 94.9 (90.3-97.4) | 0.3598 | 35.0 / 94.3 | 1:0 (1.0000) | 35.0 / 91.8 | 5:0 (0.0625) |
| Clofazimine | 201 | 60 (29.9) | 16.7 (9.3-28.0) | 92.2 (86.6-95.6) | 0.1090 | 18.3 / 92.2 | 0:1 (1.0000) | 18.3 / 90.1 | 3:1 (0.6250) |
| Linezolid | 203 | 43 (21.2) | 37.2 (24.4-52.1) | 100.0 (97.7-100.0) | 0.4830 | 37.2 / 100.0 | 0:0 (1.0000) | 37.2 / 100.0 | 0:0 (1.0000) |
| Delamanid | 195 | 50 (25.6) | 10.0 (4.3-21.4) | 98.6 (95.1-99.6) | 0.1200 | 10.0 / 100.0 | 0:2 (0.5000) | 10.0 / 100.0 | 0:2 (0.5000) |

\*`piezo` lower sensitivity on isoniazid, pyrazinamide, and ethionamide reflects unmapped
complex/in-frame indels during GARC1 translation (e.g., `pncA c.375_389del`). Lower
bedaquiline and clofazimine specificity (3 additional false positives each) reflects absence
of an `mmpL5` epistasis override on one clonal sublineage `4.11` cluster.

- **Secondary combined bedaquiline cohort** (adding 15 *in vitro* bedaquiline-selected
  isolates, `n = 213`): sensitivity `41.8%`, specificity `94.9%`, `kappa = 0.4285`.
- **`gnomonicus 3.2.2` smoke test** (Linux Docker): panicked on all three tested `freeBayes`
  VCFs with `No COV tag found in record` (requires Clockwork `FORMAT/COV`).

## 3. Diagnostic Auditing, Epistasis, VCF Enrichment, and Deletions

- **Diagnostic and compensatory flags (`N = 1,020`):** `125` Xpert Ultra/XDR escapes
  (`12.3%`), `88` BPaLM Group 1/2/LoF blind spots (`8.6%`), and `195` compensatory variants
  (`19.1%`).
- **`MTBGT` Xpert Ultra `rpoB` comparison (`N = 1,020` VCFs):** `994 / 1,020` (`97.45%`)
  agreement; `8` VCF-verified RRDR mutations absent from the `MTBGT` probe table (`3` had
  matched pDST: `2` `RIF=R`, `1` borderline `rpoB p.Leu430Pro` `ERR2200025` with `RIF=S`).
- **`Rv0678`-`mmpL5` epistasis:** `8 / 8` isolates carrying `Rv0678` + fixed `mmpL5` LoF
  belong to **one clonal sublineage `4.11` cluster** (`3 / 3` CRyPTIC isolates with pDST
  tested susceptible to both bedaquiline and clofazimine).
- **Companion VCF enrichment:** populated `mean_bq` (`QA/AO`) for `60,132 / 62,348`
  variants (`96.45%`) and `3,085 / 3,205` minor-frequency variants (`96.26%`); emitted
  `OXIDATIVE_DAMAGE_SAMPLE_CAUTION` on `7` samples and `VCF_COMPLEX_RECORD_UNMATCHED` on `42`.
- **Tier 1 deletion audit:** `11` gene-level calls across `10` sample rows (`9` unique
  biological strains, excluding replica `ERR13290877`), with `36` essential-gene drops
  excluded (`rrl = 27`, `rrs = 8`, `eis = 1`). Two complete `fbiD` deletions (`ERR2184312`,
  `ERR2184625`) tested `DLM=S` (interim WHO Group 2 rule false positives). Cross-checking
  upstream SV calls showed **`11 / 17` (`64.7%`) partial deletions `>= 50 bp`** were missed
  when using region-mean BED files alone (`1,009 / 1,020` runs).

## 4. Runtime and Memory

- **Real-world batch (`N = 1,020`):** `120.6 s` wall-clock time and `243.66 MiB` peak RSS
  (includes companion VCF parsing, `mosdepth` loading across `1,009` region BEDs and `11`
  `per-base.bed.gz` files, JSON serialization, and CSV export).
- **Synthetic in-memory scaling (`N = 1,523`):** `0.57 s` engine time (`0.79 s` with JSON/CSV
  export) and `6.80 MiB` peak Python memory allocation
  ([benchmarks/synthetic_scaling.md](benchmarks/synthetic_scaling.md)).

## 5. Key Limitations

1. Paired comparisons against `TB-Profiler` and `piezo` share the same upstream variant list
   rather than testing independent FASTQ-to-call pipelines.
2. `1,009 / 1,020` runs (`98.9%`) used `0 bp`-flank region-mean BED files instead of
   `per-base.bed.gz`, missing `64.7%` of partial deletions `>= 50 bp`.
3. Natural epistatic evidence comes from a single clonal sublineage `4.11` cluster (`3` pDST
   isolates); `EPISTASIS_AMBIGUOUS_HETEROGENEOUS` and natural `lineage 1.1.1.1` `mmpL5
   p.Tyr300*` + `Rv0678` double mutants were not observed clinically and remain covered by
   synthetic edge-case tests.
4. Binary WHO v2 sensitivity was low for bedaquiline (`35.0%`), linezolid (`37.2%`),
   clofazimine (`16.7%`), and delamanid (`10.0%`); capreomycin included only `3` resistant
   isolates; pretomanid pDST was unavailable.
5. `transmission_cluster_tier` stayed `NOT_PROVIDED` in targeted drug-gene VCF workflows
   because whole-genome core-SNP alignments are required for cluster calling.
6. The WHO v2 catalog (`CC BY-NC-SA 3.0 IGO`) is not redistributed inside this MIT package;
   standalone unannotated VCF workflows must supply it externally.
