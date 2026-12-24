# PLAN.md — Step-by-step plan

Work on one phase at a time. Tick boxes as they are done. At the end of each
phase: update `PROGRESS.md`, commit, push, and stop until I say OK.

---

## Phase 0 — Design and setup
- [x] Explain the science in simple words: what a transit is, what TESS is,
      and what we can learn from a light curve.
- [x] Plan the pipeline with me and draw a diagram (Mermaid):
      download → clean → search → fit → vet → validate → report / app.
- [x] Create the structure from `CLAUDE.md`, virtual environment,
      `pyproject.toml`, pinned `requirements.txt`, `.gitignore`, MIT `LICENSE`,
      empty `PROGRESS.md`.
- [x] pre-commit (ruff, nbstripout), a first tiny test, GitHub Actions CI.
- [x] Teach me the Git workflow. Create the public GitHub repo, first commit,
      push, and one GitHub Issue per phase.

## Phase 1 — First light curve
- [x] Check current versions and access of lightkurve, MAST and the NASA
      Exoplanet Archive, and tell me what you found.
- [x] Download the TESS light curve of one well-known planet host
      (e.g. a hot Jupiter with a deep, clear transit). Plot it.
- [x] Explain SAP vs PDCSAP flux, quality flags, sectors and cadence.
- [x] Get the star's properties (radius, mass, temperature) from the TESS
      Input Catalog, and the known planet values from the Exoplanet Archive.

## Phase 2 — Cleaning
- [x] Remove bad-quality points and NaNs, normalise flux, and stitch sectors.
- [x] Sigma-clip outliers (upward only, so transits are not removed).
- [x] Detrend stellar variability and instrument trends (flattening) without
      erasing the transits. Explain the window-length trade-off.
- [x] Before/after plots, and a log of every step with counts.

## Phase 3 — Finding planets
- [x] Box Least Squares (BLS) periodogram: period, transit time, duration, depth.
- [x] Phase-fold and plot the transit, with binned points.
- [x] Multi-planet search: mask the first planet and search again.
- [x] Signal detection efficiency / SNR, and a threshold for "detected".

## Phase 4 — Fitting with uncertainties
- [ ] Physical transit model (e.g. batman) with limb darkening.
- [ ] MCMC (e.g. emcee): period, mid-transit time, radius ratio, impact
      parameter or inclination, a/R*. Check convergence and explain it.
- [ ] Corner plot and best-fit model over the data, with residuals.
- [ ] Convert to physical planet radius (Earth radii) and orbit size, with
      error propagation from the star's properties.

## Phase 5 — Vetting (false positives)
- [ ] Odd/even transit depth comparison.
- [ ] Secondary eclipse search (eclipsing binary sign).
- [ ] Transit shape (V-shaped vs U-shaped) and duration vs expected duration.
- [ ] A short vetting report per target: passed / failed / unclear.

## Phase 6 — Validation
- [ ] Run the full pipeline on 10–20 confirmed TESS planets of different sizes
      and periods.
- [ ] Table and plots: my period and radius vs the Exoplanet Archive values,
      with error bars. Explain every big disagreement.
- [ ] Injection–recovery: inject fake transits into real light curves and
      measure how often they are recovered, by planet size and period.
      Make a completeness heatmap.

## Phase 7 — Web app
- [ ] Streamlit app: enter a TIC ID or star name → raw and cleaned light curve,
      periodogram, folded transit, fitted parameters, vetting results, and a
      plain-English summary (e.g. "a planet about 2.3 times Earth's size
      orbiting every 4.1 days").
- [ ] Fast mode (BLS + quick fit) for the app; full MCMC only offline.
- [ ] Deploy free (Streamlit Community Cloud or Hugging Face Spaces);
      teach me each step. Tag `v0.1` if not done earlier.

## Phase 8 — Polish and release
- [ ] README: one-line summary, badges (app, CI, licence), example figures,
      the science in simple words, pipeline diagram, validation table,
      injection–recovery results, how to run, limitations, credits, and a note
      that it was built with AI assistance.
- [ ] `CITATION.cff`, remove unused code, CI green.
- [ ] Short portfolio text for my Fiverr/Upwork scientific data gig.
- [ ] Tag `v1.0` and create a GitHub Release.

## Optional extensions (only after v1.0, ask me first)
- [ ] Search a few TESS Objects of Interest (TOIs) that are not yet confirmed,
      and report them honestly as candidates.
- [ ] A small CNN that classifies phase-folded transits as planet vs false
      positive, compared with the rule-based vetting.
