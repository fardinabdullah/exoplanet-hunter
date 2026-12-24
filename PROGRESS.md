# PROGRESS.md

## 2026-12-24 — Phase 0: design and setup

**Done**
- Science notes and pipeline diagram: `docs/science_and_pipeline.md`.
- Repo structure, Python 3.12 environment, pinned requirements, MIT licence.
- pre-commit (ruff, nbstripout), first tests, GitHub Actions CI.
- Public GitHub repo with one issue per phase.

**Decisions**
- 2-minute SPOC light curves only.
- Order: download, clean, search (BLS), fit (batman + emcee), vet, validate, report.

**Key results**
- 10 tests pass on the laptop and in CI. No real TESS data used yet.

**Notes**
- batman needs `setuptools` on Python 3.12+, so it is a listed dependency.
- lightkurve warns that `tpfmodel` is unavailable. We do not need it.

**Open questions**
- Which hot Jupiter should be our first target in Phase 1?
