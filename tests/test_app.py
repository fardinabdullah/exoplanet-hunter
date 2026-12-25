"""Run the web app without a browser and without the network."""

from dataclasses import replace
from pathlib import Path

import pytest
from helpers import add_waves, fake_curve
from streamlit.testing.v1 import AppTest

from exohunter import download, report
from exohunter.download import Star
from exohunter.search import Signal

APP = Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py"
SUN = Star(1, 9, 5772, 100, 1.0, 0.05, 1.0, 0.05)
PLANET = {
    "pl_name": "Fake b",
    "pl_orbper": 3.0,
    "pl_rade": 10.9,
    "tran_flag": 1,
}


@pytest.fixture
def app(monkeypatch):
    monkeypatch.setattr(download, "get_published_planets", lambda _: [PLANET])
    return AppTest.from_file(str(APP), default_timeout=90)


def search(app, monkeypatch, answer):
    """Fill in the form and submit it with a fake pipeline behind it."""

    def fake(name, mcmc=False, max_sectors=None):
        if isinstance(answer, Exception):
            raise answer
        return report.analyse(answer, SUN)

    monkeypatch.setattr(report, "analyse_target", fake)
    app.run()
    app.text_input[0].set_value(f"star {id(answer)}")
    app.button[0].click().run()
    assert not app.exception
    return app


def test_a_planet_is_described(app, monkeypatch):
    curve = fake_curve([(3.0, 1.5, 0.12, 0.01)])
    search(app, monkeypatch, curve)
    assert app.metric[0].value == "1"
    assert "every 3.00 days" in app.info[0].value + "".join(
        w.value for w in app.warning
    )


def test_no_planet_is_explained(app, monkeypatch):
    search(app, monkeypatch, fake_curve([]))
    assert "No planet signal is strong enough" in app.info[0].value


def test_removed_waves_are_explained(app, monkeypatch):
    search(app, monkeypatch, add_waves(fake_curve([]), [(5.29, 2e-3)]))
    assert "This star pulsates" in "".join(c.value for c in app.caption)


def test_a_strong_signal_that_is_only_a_wave_is_explained():
    wave = Signal(0.567, 1, 0.07, 1e-3, 7e-5, 15, 11, 73, False)
    assert "light waves" in report.explain_no_planet(wave)
    assert "SNR 5.0" in report.explain_no_planet(replace(wave, snr=5))


def test_unknown_star_gives_a_clear_message(app, monkeypatch):
    search(app, monkeypatch, ValueError("No star called 'x' was found."))
    assert "No star called" in app.error[0].value
