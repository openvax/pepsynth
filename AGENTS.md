# AGENTS.md — pepsynth

Guide for coding agents working in `pirl-unc/pepsynth`.

## Standards

- **Universal dependency floors**: Python **3.11+**, **NumPy 2+ (`numpy>=2,<3`)**, and **Pandas 3+ (`pandas>=3,<4`)**.
- **Reuse `datacache`**: Download and cache all external open datasets via `datacache` with recorded provenance and SHA-256 checksums. Never commit multi-MB raw downloads or proprietary files to git.
- **No scraping around access controls**: Only ingest openly licensed / public scientific archives (Zenodo, GitHub, HuggingFace, NCBI PMC XML, Springer Nature open ESM, public academic portals). Support local opt-in ingest paths for publisher-hosted supplementary spreadsheets downloaded by the user.
- **Scientific provenance**: Every harmonized row preserves `source_id`, `doi`, synthesis process chemistry metadata (`synthesis_mode`, `resin`, `coupling`, `temperature_c`), raw endpoint values, units, and explicit `binary_label` definitions.
- **Code & testing**:
  - Keep modules small, pure, and public (avoid private-helper sprawl).
  - Plain top-level `def test_*():` pytest functions with plain `assert` statements.
  - Run `./lint.sh` (`ruff check` + `ty check --error-on-warning`) and `./test.sh` before every commit/PR.
- **Git workflow**: After initial repository bootstrap, never commit directly to `main`; use feature branches and PRs with version bumps in `pepsynth/version.py`.
