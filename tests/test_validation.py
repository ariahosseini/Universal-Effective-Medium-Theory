"""The accuracy quoted in docs/validation.md, and the geometries added there."""

import csv
from pathlib import Path

import numpy as np
import pytest

import bcm

NM = 1e-9
DATA = Path(__file__).resolve().parents[1] / "docs" / "validation_data.csv"
GEOMETRY = {"film in-plane": bcm.film_in_plane, "film cross-plane": bcm.film_cross_plane,
            "grains": bcm.grains}


def errors(source, geometry, method, materials):
    with open(DATA, newline="", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f)
                if (r["source"], r["geometry"]) == (source, geometry) and r["material"] in materials]
    assert rows
    return [bcm.kappa_eff(r["material"], 300, GEOMETRY[geometry](float(r["length_nm"]) * NM),
                          method).ratio / float(r["kappa_over_bulk"]) - 1 for r in rows]


def test_measured_silicon_membranes():
    e = errors("Cuffe 2015", "film in-plane", "closed form", ["Si"])
    assert len(e) == 11 and np.abs(e).max() < 0.095


@pytest.mark.parametrize("geometry, method, materials, low, high", [
    ("film in-plane", "closed form", ("GaAs", "Ge", "InAs", "Si"), -0.29, 0.01),
    ("film in-plane", "full spectrum", ("AlN", "GaN"), -0.04, 0.16),
    ("film cross-plane", "closed form", ("AlN", "GaN"), 0.36, 1.23),
    ("film cross-plane", "full spectrum", ("GaAs", "Ge", "InAs", "Si"), -0.14, 0.14),
])
def test_calculated_films(geometry, method, materials, low, high):
    e = errors("Xie 2025", geometry, method, materials)
    assert (min(e), max(e)) == (pytest.approx(low, abs=0.006), pytest.approx(high, abs=0.006))


def test_specular_film():
    assert bcm.film_in_plane(100 * NM, 0.5).L_c == pytest.approx(3 * bcm.film_in_plane(100 * NM).L_c)
    assert bcm.film_in_plane(100 * NM) == bcm.film_in_plane(100 * NM, specularity=0)
    for p in (-0.1, 1):
        with pytest.raises(ValueError):
            bcm.film_in_plane(100 * NM, p)


def test_grains_are_matthiessen_exactly():
    mfp, D = np.logspace(-9, -4, 20), 76 * NM
    assert mfp * bcm.suppression(mfp, bcm.grains(D).L_c) == pytest.approx(
        1 / (1 / mfp + 1 / (0.86 * D))
    )
    assert bcm.grains(D, ratio=0.5).L_c == pytest.approx(38 * NM)


def test_transient_grating_against_the_exact_suppression():
    period = 10e-6
    c = bcm.load_curve("GaAs", 300)
    x = 2 * np.pi * np.r_[c.mfp[0], np.sqrt(c.mfp[1:] * c.mfp[:-1])] / period
    S = np.where(x < 1e-3, 1 - 0.6 * x**2, 3 / x**2 * (1 - np.arctan(x) / x))
    exact = np.sum(np.diff(c.alpha, prepend=0) * S)
    assert bcm.kappa_eff("GaAs", 300, bcm.transient_grating(period)).ratio == pytest.approx(
        exact, rel=0.1
    )
