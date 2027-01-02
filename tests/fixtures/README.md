# TBScape Golden Biological Edge-Case Fixtures

This directory stores 20 deterministic, synthetic clinical edge-case fixtures anchored to
*M. tuberculosis* H37Rv (`NC_000962.3`) and validated against the checksum-locked rule bundle
in `rules/manifest.json`.

All genomic positions, reference alleles, and codon translations are checked programmatically
by `tests/unit/test_golden_fixtures_integrity.py`.

## Fixture Files

| File | Cases | Biological Subsystems Covered |
| :--- | :--- | :--- |
| `golden_cases_diagnostics.json` | `GC01`-`GC08` | `rpoB` RRDR/legacy/off-target/Ultra Tm-silent (`GC05`)/minor heteroresistance (`GC06` with `mean_mq`), `fabG1-inhA` distinct mutations, `gyrB` Camus vs legacy |
| `golden_cases_epistasis_lof.json` | `GC09`-`GC15`, `GC19` | `katG` probe-dropout (`GC09`) and wild-type FN partial deletion (`GC10`), `ethA` frameshift, `Rv0678`-`mmpL5` epistasis (alone, fixed, subclonal, missing VAF), `atpE` non-overridden target |
| `golden_cases_qc_compensatory.json` | `GC16`-`GC18`, `GC20` | `rpoC` Tier 1 compensatory, neutral lineage exclusion, `FAIL_QC` deletion suppression, unpaired `rpoC` |

## Contract

- Missing numeric metadata (`dp`, `ad_alt`, `vaf`, `mean_bq`, `mean_mq`, `qual`,
  `kraken2_mtbc_pct`) stays JSON `null`, never coerced to `0`.
- Raw upstream variant records stay preserved in `input.variants` even when expected outputs
  apply epistasis overrides, heteroresistance warnings, or QC failure gating.
- Each case lists `doc_refs` pointing to `docs/methodology.md`.
