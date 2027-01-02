# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `1.2.x` | Yes |
| `1.1.x` | Maintenance |
| `1.0.x` | No |
| `< 1.0.0` | No |

## Reporting a Vulnerability

Security vulnerabilities should be reported privately using GitHub Security Advisories for
`alexmaisa/tbscape` or by email to `alexmaisa@fk.unp.ac.id`. Reports should include a concise
description, reproduction steps, affected version, and impact assessment. Public issue
threads should not contain unpatched exploit details.

## Threat Model and Scope

TBScape executes offline without network access, subprocess execution, or dynamic code
evaluation. Untrusted local inputs include `TB-Profiler` JSON or `.txt` files, native JSON
files, VCF files, `mosdepth` outputs, and optional Streamlit browser uploads.

Built-in controls include:

- Checksum verification and mandatory schema validation (`_validate_bundle_schema()`) of
  `rules/manifest.json` before execution (exit code `3` on mismatch or missing required keys),
  rejecting symlinks escaping the rules directory and malformed YAML, JSON, or CSV payloads.
- Path, control-character, and length (`<= 200` chars) validation on `sample_id` during
  companion VCF and `mosdepth` lookups (`CWE-22`, `CWE-117`), plus `safe_child_path()` symlink
  enforcement on every `tbscape batch` input file (exit code `4` on escape).
- Per-base BED coordinate bounds (`[0, 4,411,532]`) and overlap/duplicate rejection, binomial
  Wilson domain checks (`0 <= k <= n`, `n > 0`), and `ad_alt <= dp` / VAF drift verification.
- Multi-allelic VCF resource caps (`MAX_ALTS_PER_RECORD = 64`, `MAX_ALLELE_LEN = 50,000`),
  unsplit INFO annotation isolation (`VCF_MULTIALLELIC_UNSPLIT_ANNOTATION`), and `FILTER`
  enforcement (`--include-filtered-vcf` required to bypass).
- Linear, anti-ReDoS HGVS parsing guarded by `MAX_HGVS_LEN = 256`.
- Rejection of non-finite floats (`NaN`, `Inf`), non-standard JSON constants, invalid VAFs,
  negative depths or SNP distances, and strict RFC-8259 JSON serialization.
- Whitespace-aware spreadsheet formula prefix neutralization on CSV exports (`CWE-1236`).
- Direct bounded reads (`100 MiB`, FIFO/TOCTOU safe; `50 MiB` table cap in
  `scripts/compare_pdst.py`), streaming gzip decompression limits (`512 MiB`), HTTPS-only
  redirect enforcement with a `100 MiB` ceiling in rule downloads, and Streamlit upload caps
  (`50 MiB` per file, `250 MiB` aggregate batch, `200` files).
- Read-only `/app` permissions with direct `/app/.venv/bin/tbscape` execution under the
  non-root `tbscape` container user.

External pipeline tools executed before TBScape (`TB-Profiler`, `freeBayes`, `mosdepth`,
`snp-dists`) remain outside TBScape runtime control.
