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

## 2026-12-25 — Phase 1: first light curve

**Done**
- `download.py`: light curves and star properties from MAST, published values from
  the NASA Exoplanet Archive, all cached in `data/`.
- First target: WASP-62 b, a hot Jupiter. Notebook 01 and its figure.

**Decision:** we do not use lightkurve or astroquery. lightkurve took 30–40 s to
load on this laptop and its name search timed out, while MAST answered direct
requests in about 2 s. We read the same official SPOC files with Astropy.

**Key results**
- 59,505 points in sectors 1–3; 9,999 have a quality flag.
- Star: radius 1.21 ± 0.05 Suns, temperature 6391 ± 116 K.
- Published planet: period 4.41195 days, radius 14.8 ± 0.9 Earths.
- The 1.2% transits are visible by eye.

**Notes**
- The Exoplanet Archive gave a temporary error (502) once, so requests now retry.
