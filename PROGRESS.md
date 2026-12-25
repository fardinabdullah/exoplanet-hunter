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

## 2026-12-25 — Extension 1: unconfirmed TESS candidates

**Idea:** a TESS Object of Interest (TOI) is a dip that could be a planet. If we choose
stars after seeing the results, we keep only the nice ones. So we wrote a fixed rule,
pushed it to GitHub, and only then ran the pipeline.

**Done**
- `candidates.py`: applies the rule, runs the pipeline with the fast fit and with the
  full MCMC fit, and compares the results with the TOI list and the NASA Exoplanet
  Archive.
- Two extra tests, to understand the misses: a look at the listed transit times, and 20
  fake planets hidden in the data of each star.
- `results/toi_candidates.csv`, `results/toi_transits.csv` and notebook 06.

**Key results (nine TOIs, all reported)**

| TOI | Result (full fit) | Checks that were not passed | Fake planets found |
|---|---|---|---|
| 880.01 | passed | none | 20 of 20 |
| 883.01 | passed | none | 20 of 20 |
| 1718.01 | passed | none | 19 of 20 |
| 5708.01 | failed | failed: V shape; unclear: duration, size, neighbours | 19 of 20 |
| 1783.01 | not found | no signal to check | 0 of 20 |
| 2123.01 | not found | no signal to check | 0 of 20 |
| 4451.01 | not found | no signal to check | 0 of 20 |
| 5088.01 | not found | no signal to check | 3 of 20 |
| 6058.01 | not found | no signal to check | 0 of 20 |

- With the fast fit, 5708.01 is "unclear". All other results are the same.
- For the four that we found, the periods agree with the TOI list within 1.6 sigma and
  the radii within 1 sigma. The radius of 5708.01 (25 ± 18 Earths) is not usable.
- Other signals of the same stars: 880.02 and 880.03 are found, but "unclear", because we
  cannot rule out a star 8 arcseconds away. 5088.02 is not found. An extra 0.567-day
  signal at the star of 4451.01 is rejected: the star pulsates.
- We ran everything twice, and every signal got exactly the same numbers.

**A surprise: three of them are already planets**
- The TOI list still says "planet candidate" for 880.01, 883.01 and 1718.01, but the
  NASA Exoplanet Archive lists them as confirmed. We saw this after our results were
  fixed, and we did not change the list. So none of the six TOIs that are really
  unconfirmed passed our checks.
- It became a blind test. Radii in Earths, ours and then the papers': 4.89 ± 0.33 and
  4.95 ± 0.20 (TOI-880 c), 7.13 ± 0.40 and 7.17 ± 0.48 (TOI-883 b), 4.06 ± 0.25 and
  4.11 ± 0.27 (TOI-1718 b). The papers also use TESS data, so this tests our method and
  not the data.
- Three ways to confirm a planet: the star's spectrum changes during the transit
  ([TOI-880 c](https://arxiv.org/abs/2507.16194)), the planet's mass from radial
  velocities ([TOI-883 b](https://arxiv.org/abs/2602.16646)), or statistics that leave
  less than a 1% chance of a false positive
  ([TOI-883 b and TOI-1718 b](https://arxiv.org/abs/2603.22597)).

**Where we disagree, and why**
- 1718.01: our dip is 1808 ± 30 ppm (list: 1907 ± 17) and lasts 2.95 ± 0.02 hours (list:
  2.75 ± 0.05). The 2026 paper gives 3.00 ± 0.05 hours, like us. Our depth is the same in
  every sector and with other cleaning windows, so we do not know why the list is deeper.
- 880.01: transits come 11 ± 4 minutes later than the list predicts (2.7 sigma).
- TOI-880 c: the 2025 paper gives a duration of 2.34 ± 0.05 hours, and we give
  2.69 ± 0.03. Both are right: the paper counts only the time when the whole planet is in
  front of the star. Counted like this, ours is 2.37 ± 0.05 hours.
- 880.02: our period (2.5732 days) agrees with the TOI list, but not with the 2025 paper
  (2.5757 days, 8.6 sigma). With the paper's period, the signal in our data gets weaker
  (SNR 11 instead of 18).

**What we learned**
- The rule promised about 8 of 9, and we found 4. Its fake planets were hidden around two
  quiet stars. Around these nine stars we find 81 of 180, which predicts 4 of 9.
- 1783.01 should give a clear dip of about 6 sigma, but we see none in three sectors.
- 4451.01 and 5088.01 do show a dip at the listed times (SNR 11 and 9). The search missed
  4451.01 because it stops when the strongest signal is left over from a pulsation.
- The notes of the ExoFOP follow-up teams, which we read last, name the same problems: a
  V shape and a close neighbour for 5708.01, and changing stars for 2123.01 and 4451.01.
  They also say that 5088.01 may be a pair of eclipsing stars. We could not test this.

**What we did not check:** masses (radial velocities), very sharp images, spectra of the
stars. Stars closer than about 10 arcseconds cannot be separated.

**Open questions**
- Why is the dip of 1718.01 deeper in the TOI list?
- Should the search go on after it meets a star's own pulsation? This needs a new
  validation, so we did not change it here.
