# Contributing to TBScape

Contributors to TBScape follow the conventions below to keep the repository reproducible,
accurate, and maintainable.

## Repository Scope and Language

- All contributions (code, comments, docstrings, documentation, tests, commit messages, and
  pull request descriptions) use US English.
- TBScape is distributed under the MIT License. Submitted contributions are licensed under MIT.

## Development Setup

TBScape uses [`uv`](https://docs.astral.sh/uv/) with Python `3.12+`.

```bash
git clone https://github.com/alexmaisa/tbscape.git
cd tbscape
uv sync --all-extras
```

## Git Workflow and Commit Policy

1. SHA-256 repository: The repository uses Git `sha256` object format
   (`git init --object-format=sha256 -b main`), requiring Git `>= 2.42`.
2. Atomic commits: Each commit contains one coherent, revertible logical change.
3. Conventional Commits: Subjects follow `<type>(<scope>): <imperative summary>`
   (`feat`, `fix`, `docs`, `chore`, `refactor`, `test`, `ci`, `build`) under 72 characters.
4. Signed commits: Contributors enable signing (`git config commit.gpgsign true`) and
   sign each commit (`git commit -S`) without passing `--no-gpg-sign`.

## Modifying Biological Rules (`rules/`)

- Runtime Python modules do not hardcode genomic coordinates, codon offsets, or WHO confidence
  grades.
- Updates to `rules/*.yaml`, `rules/*.bed`, `rules/*.json`, or an external local catalog
  (`who_catalogue_v3.tsv.gz` or legacy `who_catalogue_v2.tsv.gz`) are generated or verified
  via `scripts/build_rules.py` together with refreshed SHA-256 digests in
  `rules/manifest.json`.
- Pull requests modifying biological rules cite primary standards (NCBI RefSeq `NC_000962.3`,
  WHO Mutation Catalogue 3rd edition (2026) or 2nd edition (2023), or official rapid assay
  specifications) and must pass H37Rv allele and bundle-schema checks in
  `tests/unit/test_rules_integrity.py`.

## Quality Checks

```bash
uv run tbscape validate-rules
uv run pytest -v --cov=tbscape --cov-report=term-missing
uv run ruff check src tests scripts app
uv run mypy src
```

All 20 synthetic edge-case tests, regression checks, and determinism checks pass prior to merge.
