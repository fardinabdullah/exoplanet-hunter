# Exoplanet Hunter

[![CI](https://github.com/fardinabdullah/exoplanet-hunter/actions/workflows/ci.yml/badge.svg)](https://github.com/fardinabdullah/exoplanet-hunter/actions/workflows/ci.yml)

A Python pipeline that finds exoplanet transits in real NASA TESS light curves
and measures each planet's period and size, with uncertainties.

**Status:** early development. The design and setup are done; the pipeline
itself is not built yet. See [PLAN.md](PLAN.md) and [PROGRESS.md](PROGRESS.md).

- [The science and the pipeline](docs/science_and_pipeline.md)
- [Git workflow](docs/git_workflow.md)

## Set up (Windows PowerShell, Python 3.12)

```powershell
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pip install --no-deps -e .
pre-commit install
pytest
```

## Credits

Data: NASA's TESS mission, the MAST archive at STScI, and the NASA Exoplanet
Archive. Main libraries: lightkurve, astropy, astroquery, batman, emcee, corner,
NumPy, SciPy, pandas and Matplotlib. Built with AI assistance (Claude Code).

## Licence

[MIT](LICENSE)
