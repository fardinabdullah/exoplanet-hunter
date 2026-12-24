# CLAUDE.md — Exoplanet Hunter

Read this file at the start of every session. The step-by-step plan is in
`PLAN.md`, and progress so far is in `PROGRESS.md`.

## Project
Exoplanet Hunter is a Python pipeline and web app that downloads real NASA TESS
light curves, finds planet transits (tiny dips in a star's brightness), and
measures each planet's orbital period, size and other properties, with
uncertainties. It checks its results against known, confirmed planets.

It is three things at once:
1. A portfolio project for freelance "scientific data analysis" work: cleaning
   noisy real data, model fitting, uncertainties and publication-quality plots.
2. Proof for my master's / PhD applications in astronomy and astrophysics.
3. A learning project: I want to understand both the astronomy and the code.

I only have the idea. No design, no code yet.

## About me
- Final-year CSE student in Bangladesh, minor in astronomy and astrophysics,
  research assistant at an astronomy research centre.
- I know Python, NumPy, Pandas, Matplotlib and some SciPy. I have used BAGPIPES.
  I have never worked with light curves, periodograms or MCMC fitting.
- My English is improving, so use simple, clear English.

## How to teach me
- Before each new idea (light curves, flux, detrending, sigma clipping, Box
  Least Squares, phase folding, transit models, limb darkening, MCMC,
  posteriors, corner plots, error propagation), explain it in a few simple
  sentences with a small example or picture, and the physics behind it.
- After each step: show what you built, explain the code, and tell me exactly
  how to run and check it myself.
- At the end of each phase: a short summary of what I learned and 2–3 quick
  questions to check my understanding.
- If I can do a small part myself, suggest it and help me if I get stuck.

## How we work (very important)
- Follow `PLAN.md` one phase at a time. Work ONLY on the current phase.
- At the end of each phase: tick its boxes in `PLAN.md`, add a short entry to
  `PROGRESS.md` (date, what was done, key results, open questions), commit,
  push, and STOP. Wait for my OK before starting the next phase.
- At the start of a new session: read `CLAUDE.md`, `PLAN.md` and `PROGRESS.md`,
  then tell me in 3–4 lines where we are and what comes next.
- Ask me before big decisions. Explain the options simply.
- Tell me honestly if a result looks wrong, too good, or disagrees with the
  published values.

## Compute setup
- Everything runs on my laptop CPU. No GPU is needed.
- MCMC can be slow: start with short chains, use multiprocessing, and tell me
  how long a run will take before starting it. Long runs can go to Google Colab
  (CPU is fine), using the same code from GitHub.
- Downloaded light curves are cached in `data/` (git-ignored), never in Git.

## Repository structure
```
exoplanet-hunter/
├── .github/workflows/ci.yml   ruff + pytest on every push
├── app/                       Streamlit web app
├── configs/                   targets, search and fitting settings (YAML)
├── data/                      downloaded light curves cache (git-ignored)
├── docs/                      method notes, figures/ for the README
├── notebooks/                 01_first_light_curve, 02_cleaning, 03_search,
│                              04_fitting, 05_validation
├── results/                   tables and fit results (small files only)
├── src/exohunter/             download, clean, search, fit, vet, report
├── tests/
├── CLAUDE.md  PLAN.md  PROGRESS.md
├── README.md  LICENSE  CITATION.cff
├── pyproject.toml  requirements.txt
└── .pre-commit-config.yaml    ruff, nbstripout
```
- Notebooks are thin: they call functions in `src/` and show results.
  Outputs are stripped before commit. Figures are saved as files.

## Non-negotiable rules
- Raw downloaded data is never edited; every cleaning step is a logged,
  repeatable function.
- Every reported value comes with an uncertainty.
- Always compare with published values (NASA Exoplanet Archive) and say
  honestly where we disagree and why.
- Do not claim a new planet discovery. A new candidate is only a "candidate",
  and we say what checks it has and has not passed.
- Credit NASA TESS, MAST, the NASA Exoplanet Archive and every library used.

## Code and Git style
- Python 3.10+, type hints, short functions with docstrings.
- Settings in YAML in `configs/`, never hard-coded.
- ruff for formatting and linting; pytest for tests; both run in CI.
- Small commits in Conventional Commits style (`feat: add BLS search`).
- One GitHub Issue per phase. Tag `v0.1` when the pipeline works on one known
  planet, `v1.0` when validation and the web app are done.
