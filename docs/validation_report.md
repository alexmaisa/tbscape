# Validation Summary (`v1.2.1` Re-Evaluation & `v1.0.0` Baseline, `N = 1,020`)

Technical summary of deterministic execution and comparator benchmarking for TBScape
**`v1.2.1`** (`rules/` bundle `2027.01.2`, manifest SHA-256 `f2e5df4b372c`,
`OUTPUT_SCHEMA_VERSION = "1.3.0"`), compared side-by-side against the locked **`v1.0.0`**
baseline (`2027.01.0`, manifest SHA-256 `b3185ad727f6`, `OUTPUT_SCHEMA_VERSION = "1.1.0"`).
Full per-sample audit tables, statistical JSON outputs, and reproduction scripts are archived
separately with the accompanying manuscript rather than bundled in this MIT software repository.

## 0. `v1.2.1` Re-Evaluation Summary (`N = 1,020`, Deltas vs `v1.0.0`)

All `1,020` runs executed with `0` errors (`140.56 s` wall-clock; `--allow-degraded-region-bed`
supplied explicitly for the `996` non-`FAIL_QC` region-only runs; fail-closed rejection without
the flag was verified). `v1.2.1` also fixes minor-heteroresistance preservation on
`bdq_epistasis_status` and `drug_calls["bedaquiline"]` (`ERR2510260`, `ERR553357`; `1,018` of
`1,020` rows matched `v1.2.0` identically).

| Metric | `v1.0.0` (`2027.01.0`) | **`v1.2.1` (`2027.01.2`)** | Delta | Driver |
| :--- | :---: | :---: | :---: | :--- |
| QC (`PASS` / `LOW_DEPTH_CAUTION` / `FAIL_QC`) | `977 / 30 / 13` | `977 / 30 / 13` | `0` | No QC regressions (`N = 1,019`: `976 / 30 / 13`) |
| `deletion_audit_status` | *(not emitted)* | `996` degraded / `13` disabled / `11` full | new | Explicit fail-closed `regions.bed` tracking |
| `xpert_escape_flag` (`1,020` / `1,019`) | `125` / `124` | **`121` / `121`** | `-4` / `-3` | `5` `katG` cases detected via `oxyR-ahpC` surrogate |
| `xpert_probe_dropout_flag` | *(not emitted)* | **`0`** | new | All `3` `FULL_PER_BASE` `katG` deletions carry `ahpC` promoter variants |
| `bpalm_xdr_blind_spot_flag` | `88` | **`91`** | `+3` | `2` `fbiD` deletions (`ERR2184312`, `ERR2184625`) + `ERR2510499` (`DP = 17`) |
| `bpalm_group3_monitored_flag` | — | **`450`** | tracked | Isolated from Group 1/2/LoF blind spots |
| Compensatory samples (`comp_mut != none`) | `195` | **`158`** (`158` at `1,019`) | `-37` | Neutral `rpoC p.Gly594Glu` (`53`) & `p.Glu1092Asp` (`2`) excluded |
| `EPISTATICALLY_SUSCEPTIBLE` | `8` | **`8`** | `0` | `8 / 8` pass binomial Wilson 95% lower bound (`>= 0.8808`) |
| `RESISTANT` / `INTERIM` / `MINOR_HETERO` (`Rv0678`) | `36` / `27` / *(—)* | **`35` / `27` / `2`** | `-1` / `0` / `+2` | `ERR2510499` (`DP = 17`); `ERR2510260` & `ERR553357` minor-only |
| `MTBGT` Xpert Ultra parity (`N = 1,020`) | `994 (97.45%)` | **`994 (97.45%)`** | `0` | Zero new or resolved `rpoB` discordances |
| Companion VCF `mean_bq` / `mean_mq` | `60,132` (`96.45%`) | **`60,192` (`96.54%`)** | `+60` | `canonical_trim_allele()` matching; unmatched `42 → 39` |
| `UNVERIFIED_MINOR_CANDIDATE_NOT_CALLED` | *(not emitted)* | **`100`** (`5` samples) | new | Fail-closed minor heteroresistance without BQ/MQ |
| `OXIDATIVE_DAMAGE_SAMPLE_CAUTION_UNVERIFIED_ORIENTATION` | `7` *(unqualified)* | **`7`** | relabeled | `freeBayes` VCFs lack `F1R2`/`F2R1` orientation tags |
| `VCF_FILTER_FAILED` variants | *(not enforced)* | **`1`** | new | Non-`PASS` VCF `FILTER` enforcement |
| Minor-only drug calls | *(unlabeled)* | **`20`** (`11` samples) | new | `MINOR_HETERORESISTANCE_DRIVEN = 11` |

- **Clinical pDST deltas (`v1.0.0 → v1.2.1`, `n = 465`):** Only **4 drugs** shifted, driven by two `DP = 17` isolates unlocked by `major_min_dp: 20 → 10`:
  - **Amikacin (`n = 323`):** `TP 24 → 25`, `FN 25 → 24`, Sens `48.98% → 51.02%` (`37.47–64.42%`), `κ = 0.5871 → 0.6059` (`ERR2510361`, `rrs n.1401A>G`).
  - **Kanamycin (`n = 199`):** `TP 26 → 27`, `FN 12 → 11`, Sens `68.42% → 71.05%` (`55.24–83.00%`), `κ = 0.7623 → 0.7830` (`ERR2510361`).
  - **Clofazimine (`n = 201`):** `TP 10 → 11`, `FN 50 → 49`, Sens `16.67% → 18.33%` (`10.56–29.92%`), `κ = 0.1090 → 0.1287` (`ERR2510499`, `Rv0678 c.139_140dupGA`).
  - **Bedaquiline (`n = 198`):** `TN 150 → 149`, `FP 8 → 9`, Spec `94.94% → 94.30%` (`89.53–96.97%`), `κ = 0.3598 → 0.3483` (`ERR2510499`, `BDQ=S, CFZ=R`). Combined `n = 213` (with `15` Guo 2022 isolates): Sens `41.82%` (`29.74–54.97%`), Spec `94.30%` (`89.53–96.97%`), `κ = 0.4182`.
  - **Sensitivity analysis excluding minor heteroresistance (`v1.2.1`):** bedaquiline `FP 9 → 8` (Spec `94.30% → 94.90%`), clofazimine `FP 11 → 10` (Spec `92.20% → 92.86%`), ethambutol `TP 146 → 144` (Sens `90.68% → 90.57%`), isoniazid `TP 226 → 225` (Sens `90.76% → 90.73%`). `n_ambiguous_excluded = 0` across all `14` drugs.
- **WHO `dr_profile` (`v1.2.1`):** `Sensitive = 545`, `Hr-TB = 73`, `RR-TB = 31`, `Mono-R = 65`, `Poly-R = 20`, `MDR = 182`, `Pre-XDR = 75`, `XDR = 29` (`ERR2510499` moved `Pre-XDR → XDR`).
- **Clinical stratification (`v1.2.1`):** `borderline_rif_pdst_caveat = 84`, `inh_resistance_level` (`HIGH_LEVEL_KATG = 251`, `LOW_LEVEL_INHA_FABG1 = 50`, `BOTH_HIGH_AND_LOW = 57`), `mfx_resistance_level` (`HIGH_LEVEL_MFX = 72`, `LOW_LEVEL_MFX_CONSIDER_HIGH_DOSE = 38`).
- **Synthetic scaling (`v1.2.1`, `f2e5df4b372c`, `N = 1,523`):** `2.15 s` engine time (`2.37 s` total with JSON/CSV export), `8.33 MiB` peak Python memory, `58.55 MiB` peak RSS ([benchmarks/synthetic_scaling.md](benchmarks/synthetic_scaling.md)).

---

## 1. Cohort Composition and QC Gates (`v1.0.0` Baseline Archive)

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
  matched pDST: `2` `RIF=R`, `1` `rpoB p.Asp435Ala` `ERR2200025` with `RIF=S`).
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
