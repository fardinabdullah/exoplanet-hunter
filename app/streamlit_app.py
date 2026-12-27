"""Exoplanet Hunter web app. Run with: streamlit run app/streamlit_app.py."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import requests
import streamlit as st

# On the hosting service the package is not installed, so point Python to it.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from exohunter import plots
from exohunter.download import get_published_planets
from exohunter.report import (
    PlanetResult,
    StarResult,
    analyse_target,
    describe,
    explain_no_planet,
    format_value,
)

EXAMPLES = ["WASP-62", "TOI-270", "pi Men", "HD 23642"]
ICONS = {
    "passed": ":green[:material/check_circle:]",
    "unclear": ":orange[:material/help:]",
    "failed": ":red[:material/cancel:]",
}
LABELS = {
    "period_days": "Orbital period (days)",
    "radius_earth": "Planet radius (Earths)",
    "radius_ratio": "Planet / star radius ratio",
    "duration_hours": "Transit duration (hours)",
    "impact_parameter": "Impact parameter (0 = centre)",
    "a_over_rstar": "Orbit size / star radius",
    "orbit_au": "Orbit size (AU)",
    "inclination_deg": "Inclination (degrees)",
}


@st.cache_data(max_entries=6, show_spinner=False)
def run(name: str, sectors: int) -> StarResult:
    """Run the fast pipeline once for each star and number of sectors."""
    return analyse_target(name, max_sectors=sectors)


@st.cache_data(max_entries=50, show_spinner=False)
def published(tic_id: int) -> list[dict]:
    """Return published planets of a star."""
    return get_published_planets(tic_id)


def show(figure: plt.Figure, alt: str) -> None:
    """Display a figure and free its memory."""
    st.pyplot(figure, alt=alt)
    plt.close(figure)


def show_planet(planet: PlanetResult) -> None:
    """Show the plain-English result, plots, values and checks of one signal."""
    failed = any(check.status == "failed" for check in planet.checks)
    (st.warning if failed else st.info)(describe(planet))
    period = planet.values["period_days"][0]
    show(
        plots.plot_fit(planet.fit, f"All transits stacked ({period:.3f} days)"),
        f"Folded transit, about {planet.signal.depth * 1e6:.0f} ppm deep, with model",
    )
    st.subheader("Measured values")
    st.table(
        pd.DataFrame(
            [(LABELS[k], format_value(planet.values[k])) for k in LABELS],
            columns=["Property", "Value"],
        ),
        hide_index=True,
        border="horizontal",
    )
    st.caption(
        "This is the fast fit, so the uncertainties are approximate. The orbit is "
        "assumed to be a circle."
    )
    st.subheader("Is it really a planet?")
    st.table(
        pd.DataFrame(
            [
                (c.name, f"{ICONS[c.status]} {c.status}", c.detail)
                for c in planet.checks
            ],
            columns=["Check", "Result", "Detail"],
        ),
        hide_index=True,
        border="horizontal",
    )
    st.caption(
        "We cannot separate stars that are closer together than about 10 arcseconds. "
        "A signal that passes is only a candidate, unless it is already a confirmed "
        "planet."
    )


def show_published(tic_id: int) -> None:
    """Show published planets, to compare with our result."""
    st.subheader("Known planets of this star")
    try:
        planets = published(tic_id)
    except requests.RequestException:
        st.caption("The NASA Exoplanet Archive did not answer. Please try later.")
        return
    if not planets:
        st.caption("The NASA Exoplanet Archive lists no confirmed planet here.")
        return
    rows = [
        (
            p["pl_name"],
            p["pl_orbper"],
            p["pl_rade"],
            "yes" if p["tran_flag"] else "no",
        )
        for p in planets
    ]
    names = ["Planet", "Period (days)", "Radius (Earths)", "Crosses its star"]
    st.dataframe(
        pd.DataFrame(rows, columns=names), hide_index=True, alt="Published planets"
    )


def show_star(name: str, result: StarResult) -> None:
    """Show the full result for one star."""
    star, planets = result.star, result.planets
    st.header(f"{name} (TIC {star.tic_id})")
    with st.container(horizontal=True):
        st.metric("Signals found", len(planets))
        st.metric("Star radius", f"{star.radius:.2f} Suns")
        st.metric("Star temperature", f"{star.teff:.0f} K")
        st.metric("TESS sectors", len(set(result.raw.sector.tolist())))
    if planets:
        chosen = 0
        if len(planets) > 1:
            chosen = st.segmented_control(
                "Signal",
                range(len(planets)),
                default=0,
                required=True,
                format_func=lambda i: f"{planets[i].signal.period:.2f} days",
            )
        show_planet(planets[chosen])
    else:
        st.info(
            f"{explain_no_planet(result.searches[0].signal)} This does not mean that "
            "the star has no planets: most orbits never cross the star from our view."
        )
    show_published(star.tic_id)
    st.subheader("How we got here")
    raw, cleaned, search = st.tabs(["Raw data", "Cleaned data", "Period search"])
    with raw:
        show(plots.plot_raw(result.raw, name), "Raw and corrected light curves")
    with cleaned:
        show(
            plots.plot_cleaning(result.cleaned, name), "Flux before and after cleaning"
        )
        for step in result.cleaned.log:
            if step.name == "remove waves":
                st.caption(
                    "This star pulsates: its light has its own waves. We removed "
                    f"{step.note}, so that they cannot hide a planet or look like one."
                )
        st.dataframe(
            pd.DataFrame(result.cleaned.log), hide_index=True, alt="Cleaning log"
        )
    with search:
        show(
            plots.plot_periodogram(result.searches[0], f"{name}: first search"),
            "Signal strength for every trial period",
        )
        st.caption("A tall, narrow peak is a period at which the dips line up.")


st.set_page_config(page_title="Exoplanet Hunter", page_icon=":material/travel_explore:")
st.title("Exoplanet Hunter")
st.markdown(
    "Find planets in real NASA TESS data. When a planet crosses its star, the star "
    "looks slightly dimmer. This app searches for those repeating dips."
)
with st.form("search"):
    name = st.text_input(
        "Star name or TIC number",
        value=EXAMPLES[0],
        max_chars=60,
        help=f"Examples: {', '.join(EXAMPLES)} (an eclipsing pair of stars).",
    )
    sectors = st.segmented_control(
        "TESS sectors to use (27 days each)", [1, 2, 3], default=2, required=True
    )
    if st.form_submit_button("Search for planets", type="primary"):
        st.session_state.query = (name.strip(), sectors)

if query := st.session_state.get("query"):
    result = None
    try:
        with st.spinner(
            "Downloading and searching. This can take a minute or two, and longer if "
            "the star pulsates..."
        ):
            result = run(*query)
    except ValueError as error:
        st.error(str(error), title="No result for this star")
    except requests.RequestException:
        st.error("The NASA data archive did not answer. Please try again later.")
    if result:
        show_star(query[0], result)

st.divider()
st.caption(
    "Data: NASA TESS mission, MAST at STScI, and the NASA Exoplanet Archive. "
    "[Code and method on GitHub]"
    "(https://github.com/fardinabdullah/exoplanet-hunter). "
    "Built with AI assistance."
)
