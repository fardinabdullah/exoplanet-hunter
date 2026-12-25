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
| Waves (inside the search) | Is it only the star's own rhythm? | `waves.py` |
| Fit | How big is it, and how sure are we? | `fit.py` |
| Vet | Could it be something else? | `vet.py`, `neighbours.py` |
| Validate, report | Do we agree with published values? | `report.py` |

## Stars that pulsate

Some stars swell and shrink, or ripple, in a steady rhythm. Their light then goes up
and down like a sine wave, or like many sine waves together. This confuses a search
for planets in two ways:

- **The low part of a wave looks like a transit.** TIC 23229805 fades every 0.189
  days. Our search starts at 0.5 days, so it reported 3 x 0.189 = 0.567 days.
- **A real planet stays hidden**, because the waves are stronger than its dip.

```
 brightness
   /\      /\      /\      /\      a pulsating star: smooth and regular
  /  \    /  \    /  \    /  \
 /    \__/    \__/    \__/    \
 _____    _______________    _____
      |__|               |__|       a transit: a sudden box in a flat line
```

Three facts help us to tell them apart:

1. **A spectrum shows every wave.** A Fourier transform tells us how high a sine wave
   of each speed is. A wave counts only if it is 5 times higher than the noise.
2. **A wave can be predicted from the light around the dip. A transit cannot.** So we
   hide the dips, fit the waves to the rest, and let them predict the hidden part. If
   less than half of the dip is left, it was only a wave.
3. **Light that repeats with an orbit is not a pulsation.** A hot planet, or a second
   star, also changes the light a few times per orbit. We never remove those waves,
   because our checks must see them.

The waves are removed step by step, the highest first, with a new planet search in
between. A transit is also a sum of (small) sine waves. If we removed all waves at once,
we could remove the planet too.

The idea of subtracting pulsations before a transit search is not new. For example,
[Hey et al. 2021](https://arxiv.org/abs/2108.03785) did it for Kepler stars.

## Design decisions (Phase 0)

- Data: 2-minute SPOC light curves only. Reliable, but covers fewer stars.
- Fitting comes before vetting, so vetting can use the fitted transit shape.
- Python 3.12, with every library version pinned in `requirements.txt`.
