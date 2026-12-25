# The science and the pipeline

## What is a transit?

When a planet passes in front of its star, it blocks a little starlight. The
star looks slightly dimmer for a few hours. This is a **transit**.

    depth ≈ (planet radius / star radius)²

| Planet in front of the Sun | Depth |
|---|---|
| Jupiter | about 1% |
| Earth | about 0.008% (84 parts per million) |

We only see a transit when the orbit is nearly edge-on from our view.

## What is TESS?

TESS is a NASA space telescope that looks for transits of bright, nearby stars.
It watches one large strip of sky, called a **sector**, for about 27 days, and
then moves on. We use its 2-minute light curves processed by NASA's SPOC team.

## What does a light curve tell us?

A **light curve** is a star's brightness over time.

| We measure | We learn |
|---|---|
| Time between dips | Orbital period |
| Dip depth | Planet size, if we know the star's size |
| Dip length and shape | Orbit size and tilt |

It does not give the planet's mass. Also, two stars that eclipse each other can
look like a planet, so every signal must be vetted.

## Pipeline

```mermaid
flowchart LR
    A[Download<br/>TESS 2-min data] --> B[Clean<br/>outliers, trends]
    B --> C[Search<br/>Box Least Squares]
    C --> D[Fit<br/>batman + emcee]
    D --> E[Vet<br/>false positives]
    E --> F[Validate<br/>vs published values]
    F --> G[Report / web app]
```

| Step | Question it answers | Module |
|---|---|---|
| Download | What did TESS see? | `download.py` |
| Clean | Which changes are noise? | `clean.py` |
| Search | Is there a repeating dip? | `search.py` |
| Fit | How big is it, and how sure are we? | `fit.py` |
| Vet | Could it be something else? | `vet.py`, `neighbours.py` |
| Validate, report | Do we agree with published values? | `report.py` |

## Design decisions (Phase 0)

- Data: 2-minute SPOC light curves only. Reliable, but covers fewer stars.
- Fitting comes before vetting, so vetting can use the fitted transit shape.
- Python 3.12, with every library version pinned in `requirements.txt`.
