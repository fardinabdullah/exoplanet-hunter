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

## 2026-12-25 — Phase 2: cleaning

**Done**
- `clean.py`: quality filter, normalise, upward sigma clip, biweight detrending.
  Each run returns a log with the number of points removed at every step.
- Notebook 02 with before/after and window-length figures.

**Key results (WASP-62, sectors 1–3)**
- 59,505 points became 49,497: 9,990 flagged or missing, 18 upward outliers.
- Window test: a 0.15-day window shrinks the transit to 0.05%, 0.3 days to
  0.74%, and 0.5 days or more keeps it near 1.36%. We use 1 day.
- Scatter per 2-minute point: 0.086%.

## 2026-12-25 — Phase 3: finding planets

**Done**
- `search.py`: BLS periodogram, folding, SNR with correlated noise, SDE, and a
  repeated search for more planets. "Detected" means SNR ≥ 7, SDE ≥ 7 and at
  least 2 transits.
- Notebook 03 with periodogram and folded-transit figures.

**Key results**
- WASP-62 b: period 4.4119 days (published 4.41195), SNR 271, 17 transits.
- TOI-270: all three known planets found. Periods 3.3599, 5.6603 and 11.3796
  days (published 3.35992, 5.66051, 11.38194). The next signal has SNR 6.3 and
  SDE 4.8, so it is correctly not accepted.
- No detection in 5 pure-noise test light curves.

**Notes**
- TOI-270's planets pull on each other, so their transits are a little early or
  late. A period from only 6 transits can differ slightly from the published one.

## 2026-12-25 — Phase 4: fitting with uncertainties

**Done**
- `fit.py`: batman transit model, quadratic limb darkening, quick least-squares
  fit and full MCMC with emcee. Planet radius and orbit include the star's
  uncertainty. Notebook 04 with fit and corner figures.

**Key results: WASP-62 b** (`results/first_target_fit.csv`)

| | This work | Published |
|---|---|---|
| Period (days) | 4.411943 ± 0.000018 | 4.41195 |
| Radius ratio | 0.1106 ± 0.0007 | 0.1111 |
| a / R* | 9.70 ± 0.16 | 9.55 ± 0.41 |
| Radius (Earths) | 14.6 ± 0.7 | 14.8 ± 0.9 |
| Duration (hours) | 3.788 ± 0.013 | 3.816 |

- Converged after 3,500 steps (autocorrelation time 62 steps).

**What went wrong first:** the first version fitted a/R* directly and had not
converged after 3,000 steps. Fitting the duration instead halved the
autocorrelation time.

**Limits:** we assume a circular orbit. TOI-270 c has a period of
5.66022 ± 0.00006 days here, 5 sigma from the published 5.66051. The likely
reason is its known transit timing variations, which our model ignores.

## 2026-12-25 — Phase 5: vetting

**Done**
- `vet.py`: odd/even depths, second eclipse, U or V shape, duration, size. Each
  gives passed, unclear or failed.
- `report.py`: the whole pipeline in one command:
  `python -m exohunter.report "WASP-62"` (add `--mcmc` for better uncertainties).
- Tagged `v0.1`: the pipeline works on a known planet from start to end.

**Key results**
- WASP-62 b and the three TOI-270 planets pass every check.
- Eclipsing binaries CM Dra and HD 23642 are rejected: odd and even dips differ
  by 5% (59 sigma) and 58% (105 sigma).
- Five TOIs listed as false positives were also tested (two more have no
  2-minute data). Two were rejected and three were "unclear". None passed.

**Problems found on real stars, and fixed**
- Edges of deep eclipses were found again as a second "planet".
- SDE was too strict for short periods, because the periodogram floor rises.

**Limits**
- We do not check whether the dip comes from a neighbouring star. TESS pixels
  are large (21 arcseconds), so this is a common cause of false positives.
- With the quick fit, the shape check is often "unclear". MCMC is better.

## 2026-12-25 — Phase 6: validation

**Done**
- `validate.py`: full pipeline with MCMC on 18 stars chosen before any result.
- `inject.py`: 720 fake planets hidden in real data, and a false-alarm test.
- Notebook 05, `results/validation.csv`, `results/injection_recovery.csv`,
  `results/false_alarms.csv`.

**Key results**
- 22 of 25 transiting planets found, all with the correct period (within 0.015%).
- All 22 radii agree within 1.2 sigma. The typical difference is 3.3%.
- Missed: TOI-700 b, d and e (Earth-size, only three sectors used).
- 73% of fake planets recovered: 91% at TOI-270 and 55% at WASP-62.
- 0 false alarms in 18 upside-down light curves. Seven would pass the SNR limit
  alone, so the SDE limit is needed.

**What the validation taught us**
- TOI-270 d and TOI-132 b were first too large, because the fit allowed planets
  that only touch the star's edge. We added the star's known density as a prior.
- The odd/even check wrongly failed WASP-8 b, because one transit was cut by a
  data gap. It now uses complete transits only.
- L 98-59 gives an extra 1.049-day signal in three separate groups of sectors.
  With the full MCMC fit it passes our vetting, but it is not a planet: it matches a known eclipsing binary
  54 arcseconds away.

**Open questions**
- Why are our radius ratios for WASP-18 b and WASP-100 b about 4% smaller than
  the archive values, and why is LTT 9779 b's archive duration so short?
- A check for neighbouring stars would be the best next improvement.

## 2026-12-25 — Phase 7: web app

**Done**
- `app/streamlit_app.py`: search by star name or TIC number with the fast fit.
  Tested without a browser in CI, and by hand with TOI-270 (three planets) and
  HD 23642 (eclipsing stars, rejected).
- `docs/deploy.md`: how to put it online.

**Not done:** the app is not online yet. It needs a sign-in to Streamlit
Community Cloud with the owner's GitHub account.

## 2026-12-25 — Phase 8: polish and release

**Done:** README, `CITATION.cff`, portfolio text in `docs/portfolio.md`.

**Released:** `v1.0` on 2026-12-25.

**Still open at that time:** the app was not online yet (issue 8). See the last
entry below.

## 2026-12-25 — After v1.0: check for neighbouring stars

**Idea:** picture two lamps seen from far away as one glow. If the left lamp dims,
the middle of the glow moves to the right. TESS records this centre of light every
two minutes. A dip of depth *d* from a star at distance *x* moves the centre by
*d* times *x*, so we divide the move by the depth to get the distance.

**Done**
- `neighbours.py`: measures where the dimming star is, and lists the catalogue
  stars that are bright enough to cause the dip.
- `impostors.py`: tests the check on real planets and on 20 proven impostors,
  chosen by a fixed rule before looking at any result.

**Key results**
- 22 real planets: 20 passed, 2 unclear (L 98-59 b and GJ 357 b), none rejected.
- 20 impostors: 8 rejected, 6 unclear, none passed. The other 6 have dips too weak
  for our search. In the one case we could compare, it named the correct star.
- The false 1.049-day "planet" at L 98-59 is now rejected (47 arcseconds from the
  target, 4.8 sigma).

**Limits**
- Stars closer than about 10 arcseconds cannot be separated.
- The limits (3 sigma and 10 arcseconds) were set after seeing the first tests on
  L 98-59 and a few planets, but before the impostor test.
- Weak dips give large position errors, so some real small planets are "unclear".

## 2026-12-25 — Phase 7 finished: the app is online

**Done**
- The app is online at <https://exoplanet-hunter-tess.streamlit.app>. Anyone can open it
  without an account.
- `docs/deploy.md` now has the real steps, and says where to find the address.

**Tested on the live app**

| Star | Result |
|---|---|
| WASP-62 | 1 planet: 4.41 days, 14.65 ± 0.70 Earth radii (published: 14.80) |
| TOI-270 | 3 planets with the correct periods: 1.26 ± 0.06, 2.45 ± 0.09 and 2.11 ± 0.09 Earth radii (published: 1.28, 2.33, 2.00) |
| L 98-59 | 3 planets kept, and the false 1.05-day signal rejected |
| HD 23642 | rejected: these are two eclipsing stars |
| a made-up name | a clear message, no crash |

Each search took less than 20 seconds.

**Learned:** Streamlit now uses a newer Python by default, so 3.12 must be chosen by
hand.

**Released:** `v1.1` on 2026-12-25, with the check for neighbouring stars and the
link to the live app.
