# Security Policy

## Supported Versions

| Version | Supported |
| :--- | :--- |
| `1.0.x` | Yes |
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

- Checksum verification of `rules/manifest.json` before execution (exit code `3` on mismatch).
- Path validation rejecting traversal sequences in `sample_id` during companion VCF and
  `mosdepth` lookups (`CWE-22`).
- Rejection of non-finite floats (`NaN`, `Inf`) and strict RFC-8259 JSON serialization.
- Spreadsheet formula prefix neutralization on CSV exports (`CWE-1236`).
- Byte ceilings on plain-text reads (`100 MiB`), streaming gzip decompression (`512 MiB`), and
  Streamlit uploads (`50 MiB` per file, `200` files per batch).
- Read-only `/app` permissions under the non-root `tbscape` container user.

External pipeline tools executed before TBScape (`TB-Profiler`, `freeBayes`, `mosdepth`,
`snp-dists`) remain outside TBScape runtime control.
