# Exoplanet Hunter

[![Open the app](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://exoplanet-hunter-tess.streamlit.app)
[![CI](https://github.com/fardinabdullah/exoplanet-hunter/actions/workflows/ci.yml/badge.svg)](https://github.com/fardinabdullah/exoplanet-hunter/actions/workflows/ci.yml)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)
![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)

**A Python pipeline and web app that finds planets around other stars in real
NASA TESS data, and measures their period and size with uncertainties.**

It found 22 of the 25 transiting planets in a test on 18 stars, and all 22
measured radii agree with the published values within 1.2 sigma.

**Try it online: <https://exoplanet-hunter-tess.streamlit.app>**

Type the name of a star, for example TOI-270, and the app searches for its
planets. If the app is asleep, wake it with one click.

![Transit of WASP-62 b with the best model](docs/figures/04_fit.png)

*17 transits of the hot Jupiter WASP-62 b, stacked. Black: our model.*

## The science in simple words

When a planet passes in front of its star, the star looks slightly dimmer for a
few hours. This is a **transit**. The time between dips is the planet's year.
The depth of the dip gives its size: Jupiter would dim the Sun by 1%, and Earth
by only 0.008%. NASA's TESS telescope measures the brightness of many stars
every two minutes, and this project looks for those dips.

```mermaid
flowchart LR
    A[Download<br/>TESS data] --> B[Clean<br/>outliers, trends]
    B --> C[Search<br/>Box Least Squares]
    C --> D[Fit<br/>batman + emcee]
    D --> E[Vet<br/>false positives]
    E --> F[Validate<br/>vs published values]
    F --> G[Report / web app]
```

More detail: [the science and the pipeline](docs/science_and_pipeline.md).

## Results

### Known planets

The 18 stars were chosen before we saw any result, and every one is reported.
The full table is [results/validation.csv](results/validation.csv).

![Our periods and radii against the published values](docs/figures/05_validation.png)

| Planet | Period (days) | Radius (Earths) | Published radius |
|---|---|---|---|
| WASP-62 b | 4.411943 ± 0.000017 | 14.64 ± 0.66 | 14.80 ± 0.90 |
| WASP-18 b | 0.9414554 ± 0.0000019 | 14.32 ± 0.74 | 13.90 ± 0.89 |
| WASP-121 b | 1.2749239 ± 0.0000046 | 20.16 ± 0.81 | 19.53 ± 0.07 |
| WASP-100 b | 2.849354 ± 0.000015 | 16.12 ± 0.73 | 14.91 ± 1.57 |
| WASP-126 b | 3.288773 ± 0.000020 | 10.53 ± 0.53 | 10.51 ± 0.52 |
| HD 209458 b | 3.524736 ± 0.000018 | 15.73 ± 0.61 | 15.58 ± 0.22 |
| HD 189733 b | 2.2185742 ± 0.0000077 | 13.08 ± 0.95 | 12.67 ± 0.11 |
| WASP-8 b | 8.158567 ± 0.000062 | 12.80 ± 0.76 | 12.67 ± 0.56 |
| LTT 9779 b | 0.792054 ± 0.000015 | 4.73 ± 0.54 | 4.72 ± 0.23 |
| TOI-132 b | 2.10979 ± 0.00011 | 3.53 ± 0.28 | 3.42 ± 0.14 |
| HD 219666 b | 6.03456 ± 0.00011 | 4.86 ± 0.31 | 4.90 ± 0.06 |
| GJ 436 b | 2.643939 ± 0.000024 | 3.94 ± 0.14 | 4.17 ± 0.17 |
| pi Men c | 6.26794 ± 0.00012 | 2.184 ± 0.098 | 2.11 ± 0.04 |
| TOI-270 b | 3.360163 ± 0.000087 | 1.230 ± 0.061 | 1.28 ± 0.05 |
| TOI-270 c | 5.660215 ± 0.000055 | 2.435 ± 0.087 | 2.33 ± 0.01 |
| TOI-270 d | 11.38018 ± 0.00027 | 2.082 ± 0.083 | 2.00 ± 0.05 |
| L 98-59 b | 2.253093 ± 0.000044 | 0.875 ± 0.041 | 0.84 ± 0.02 |
| L 98-59 c | 3.690677 ± 0.000035 | 1.393 ± 0.050 | 1.33 ± 0.03 |
| L 98-59 d | 7.45086 ± 0.00012 | 1.49 ± 0.11 | 1.63 ± 0.04 |
| GJ 357 b | 3.93071 ± 0.00016 | 1.218 ± 0.056 | 1.20 ± 0.06 |
| GJ 1132 b | 1.628910 ± 0.000022 | 1.184 ± 0.047 | 1.19 ± 0.04 |
| TOI-700 b | missed | | 0.96 |
| TOI-700 c | 16.05020 ± 0.00073 | 2.71 ± 0.29 | 2.54 ± 0.08 |
| TOI-700 e | missed | | 0.92 |
| TOI-700 d | missed | | 1.15 |

- **Radius:** the typical difference is 3.3%, and the largest is 1.2 sigma.
- **Period:** every period agrees within 0.015%.
- **Missed:** TOI-700 b, d and e. They are about the size of Earth, and we used
  only three sectors (up to 80 days) of data.
- **By surprise:** we also see the hot day side of WASP-18 b disappear behind its
  star: 389 ± 35 ppm, where [Shporer et al. 2019](https://arxiv.org/abs/1811.06020)
  report 341 ppm.

### Several planets around one star

![The three planets of TOI-270](docs/figures/03_multi_planet.png)

### Which planets can we find?

We hid 720 fake planets in real data and searched for them again.

![Fraction of fake planets recovered](docs/figures/05_completeness.png)

We found 73% of them again: 91% around the small star TOI-270 and 55% around the
larger star WASP-62. For periods under 8 days, we find 92% of planets of 1 to 1.5
Earth radii around TOI-270, but none around WASP-62, because the same planet
covers a much smaller part of a big star. Each cell has 12 planets, so its
percentage is uncertain by up to about 14 points.

**False alarms:** none in 18 real light curves turned upside down, which cannot
contain transits. With so few, the true rate could still be up to about 15%.

### Is it really the target star that dims?

TESS pixels are large (21 arcseconds), so light from nearby stars mixes in. When
one star dims, the centre of all the light moves away from it. We measure this
tiny move to find out where the dimming star is.

This was added in version 1.1, because of a real mistake. At L 98-59 the full MCMC
fit reported a 0.5-Earth "planet" with a 1.049-day period that passed every check.
(The fast fit had already rejected it, because the dip looked too long.) Now both
reject it: the dimming star is 47 arcseconds away from the target (4.8 sigma).
This matches a known pair of eclipsing stars there
([2025 study](https://arxiv.org/abs/2507.09343)).

We then tested the check on real planets, and on 20 impostors that other
astronomers traced to a neighbouring star:

| | Passed | Unclear | Rejected | Dip too weak for our search |
|---|---|---|---|---|
| 22 real planets | 20 | 2 | **0** | |
| 20 impostors | **0** | 6 | 8 | 6 |

Four impostors have a guilty star named in the notes. Only one of those four was
strong enough for our search, and the check picked the correct star. Most of the
"unclear" impostors are too close to the target, or their dips are too weak.

The full table is [results/neighbour_check.csv](results/neighbour_check.csv).

### Unconfirmed candidates

A TESS Object of Interest (TOI) is a dip that could be a planet. We ran the finished
pipeline on nine of them. A fixed rule in
[configs/targets.yaml](configs/targets.yaml) chose them before we saw any result. It
takes every "planet candidate" with a period of 1 to 13 days in the
[public TOI list](https://exofop.ipac.caltech.edu/tess/view_toi.php) (25 December 2026)
that we should be able to find, according to our fake-planet test.

**We do not claim any planet here. A signal that passes our checks is only a
candidate.**

![Stacked transits of the nine TOIs, with our result](docs/figures/06_candidates.png)

**We found four of the nine: three passed all six checks, and one failed.**

| TOI | Checks (full MCMC fit) | Period (days) | Depth (ppm) | Radius (Earths) | Radius in the TOI list |
|---|---|---|---|---|---|
| 880.01 | all passed | 6.38733 ± 0.00008 | 3527 ± 72 | 4.89 ± 0.33 | 5.04 ± 0.33 |
| 883.01 | all passed | 10.0587 ± 0.0009 | 4755 ± 88 | 7.13 ± 0.40 | 7.18 ± 0.38 |
| 1718.01 | all passed | 5.58713 ± 0.00006 | 1808 ± 30 | 4.06 ± 0.25 | 4.24 ± 0.25 |
| 5708.01 | failed: V shape; unclear: duration, size, neighbours | 2.69535 ± 0.00005 | 739 ± 77 | 25 ± 18 | 5 ± 10 |

- **The three that passed are already known planets.** The TOI list still calls them
  candidates, but papers have confirmed or statistically validated them: TOI-880 c
  ([2025](https://arxiv.org/abs/2507.16194)), TOI-883 b and TOI-1718 b
  ([2026](https://arxiv.org/abs/2603.22597)). We noticed this only after our results
  were fixed, so it was a blind test. Our radii agree with the papers within 1.3%.
- **None of the other six passed.** TOI 5708.01 has a V-shaped dip, so the object only
  touches the edge of its star. Pairs of stars often look like this, and the radius
  cannot be measured. With the fast fit, which the web app uses, this TOI is
  "unclear". The other results are the same with both fits.

**We missed five.** "Not found" does not mean "not real":

| TOI | Depth in the TOI list (ppm) | Dip at the listed times (ppm) | Similar fake planets found | Why we missed it |
|---|---|---|---|---|
| 1783.01 | 465 ± 48 | 78 ± 74 | 0 of 20 | We see no dip in our three sectors |
| 2123.01 | 2122 ± 143 | 1295 ± 490 | 0 of 20 | The star's own changes are too strong |
| 4451.01 | 1035 ± 37 | 846 ± 80 | 0 of 20 | The dip is there, but the star pulsates, and our search stopped at that stronger signal |
| 5088.01 | 822 ± 876 | 609 ± 68 | 3 of 20 | The dip is there, but four transits do not stand out enough |
| 6058.01 | 592 ± 1782 | 503 ± 119 | 0 of 20 | Too weak for our one sector of data |

**What this taught us:** the rule promised about 8 of 9, because its fake planets were
hidden around two quiet stars. Around these nine stars we find only 81 of 180 similar
fake planets, which predicts 4 of 9. A test on one star does not tell us what we can
find around another.

**Where we disagree with the TOI list:** our dip for TOI 1718.01 is 5% less deep (2.9
sigma) and 12 minutes longer (4.1 sigma). The 2026 paper supports our duration, but we
have not found out why the depth differs. The transits of TOI 880.01 come 11 ± 4
minutes later than the list predicts (2.7 sigma).

**What we did not check:** the masses (they need radial velocities), very sharp images
that could show a close companion star, and spectra of the stars.

The full table is [results/toi_candidates.csv](results/toi_candidates.csv). It also has
three more TOIs and one rejected signal of the same stars.

## Where we disagree with published values

- **TOI-270 b, c and d:** our periods differ by 2 to 6 sigma (at most two and a
  half minutes). These planets pull on each other, so their transits come early or late. Our
  model assumes a perfectly regular orbit, so its period uncertainty is too small.
- **WASP-18 b and WASP-100 b:** our planet/star radius ratios are about 4% smaller
  than the archive values, which is many sigma. We have not found out why. The
  radii in Earths still agree, because the star's size is less certain.
- **LTT 9779 b:** we measure a transit of 0.82 hours, and the archive lists 0.37.
  We have not found out why.
- **GJ 357 b** fails one vetting check, although it is a real planet. Only 27 days
  of data are used, and slow noise looks like a second dip.

## Limitations

- **Very close neighbours cannot be separated.** The check for neighbouring stars
  does not work for stars closer than about 10 arcseconds, half a TESS pixel.
- A signal that passes our checks is only a **candidate**. This project does not
  claim any new planet.
- Orbits are assumed to be circles, and transits to be perfectly regular.
- **Restless stars are hard.** A star that pulsates or changes strongly can hide a
  planet, and our search can then stop too early.
- After the first validation, two radii were too large (TOI-270 d and TOI-132 b).
  We then added the star's known density to the fit, a standard method. So the
  validation stars also helped to improve the pipeline, and they are not a fully
  independent test.
- Only 2-minute TESS data are used, so many stars are not available.

## Run it

Python 3.12, Windows PowerShell:

```powershell
git clone https://github.com/fardinabdullah/exoplanet-hunter
cd exoplanet-hunter
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pip install --no-deps -e .
```

| Command | What it does |
|---|---|
| `python -m exohunter.report "WASP-62"` | Search one star (about a minute) |
| `python -m exohunter.report "WASP-62" --mcmc` | The same, with full MCMC uncertainties |
| `streamlit run app/streamlit_app.py` | Start the web app on your own computer |
| `python -m exohunter.validate --mcmc` | Repeat the validation (about 30 minutes) |
| `python -m exohunter.inject` | Repeat the injection and false-alarm tests (about an hour) |
| `python -m exohunter.impostors` | Repeat the neighbouring-star test (about 10 minutes) |
| `python -m exohunter.candidates --choose` | Apply the rule to the TOI list again (the list changes with time) |
| `python -m exohunter.candidates` | Repeat the analysis of the nine TOIs (about 10 minutes) |
| `pytest` | Run the tests |

The notebooks explain each step: [first light curve](notebooks/01_first_light_curve.ipynb),
[cleaning](notebooks/02_cleaning.ipynb), [search](notebooks/03_search.ipynb),
[fitting](notebooks/04_fitting.ipynb), [validation](notebooks/05_validation.ipynb) and
[unconfirmed candidates](notebooks/06_candidates.ipynb).
How the app was put online: [docs/deploy.md](docs/deploy.md).

## Credits

This project uses public data from NASA's TESS mission, processed by the SPOC
team and served by the MAST archive at STScI, and from the NASA Exoplanet Archive,
operated by Caltech under contract with NASA. The TOI list and the list of proven
impostors come from [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/)
([DOI](https://doi.org/10.26134/ExoFOP5)), also operated by Caltech for NASA, and its
follow-up teams.

Main libraries: NumPy, SciPy, pandas, Matplotlib,
[Astropy](https://www.astropy.org),
[batman](https://github.com/lkreidberg/batman) (transit model),
[emcee](https://emcee.readthedocs.io) (MCMC),
[corner](https://corner.readthedocs.io) and [Streamlit](https://streamlit.io).

**Built with AI assistance** (Claude Code) as a learning project.

To cite it, see [CITATION.cff](CITATION.cff). Licence: [MIT](LICENSE).
