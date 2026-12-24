"""Fit transit models and derive planet properties (Phase 4)."""


def transit_depth(planet_radius: float, star_radius: float) -> float:
    """Return the fraction of starlight blocked in a central transit.

    This simple version ignores limb darkening: the depth is the area of the
    planet's disc divided by the area of the star's disc.

    Parameters
    ----------
    planet_radius, star_radius : float
        Radii in the same unit (for example km). Both must be positive.

    Returns
    -------
    float
        Transit depth, for example 0.01 for a 1% dip.
    """
    if planet_radius <= 0 or star_radius <= 0:
        raise ValueError("Radii must be positive.")
    return (planet_radius / star_radius) ** 2
