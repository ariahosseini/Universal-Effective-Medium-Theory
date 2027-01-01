"""The recalculated films: the exact S(Lambda), the stored table and the quoted errors."""

import csv
import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("plot_films", ROOT / "scripts" / "plot_films.py")
films = importlib.util.module_from_spec(spec)
spec.loader.exec_module(films)


@pytest.mark.parametrize("x", [1e-3, 0.0099, 0.0101, 0.3, 3.0, 50.0])
def test_suppression_against_the_angular_integrals(x):
    # Gray film, averaged over the direction cosine mu to the film normal.
    t, w = np.polynomial.legendre.leggauss(400)
    mu, w = (t + 1) / 2, w / 2
    along = 1 - 1.5 * x * np.sum(w * (1 - mu**2) * mu * (1 - np.exp(-1 / (x * mu))))
    across = 3 * np.sum(w * mu**2 / (1 + 2 * x * mu))
    assert films.suppression_in_plane(x) == pytest.approx(along, rel=1e-6)
    assert films.suppression_cross_plane(x) == pytest.approx(across, rel=1e-5)


def test_stored_table_and_quoted_errors():
    with open(ROOT / "docs" / "films_recalculated.csv", newline="", encoding="utf-8") as f:
        stored = list(csv.DictReader(f))
    rows = films.results()
    assert [float(r["exact_isotropic"]) for r in stored] == pytest.approx(
        [r[4] for r in rows], abs=6e-5)
    assert [float(r["closed_form"]) for r in stored] == pytest.approx(
        [r[5] for r in rows], abs=6e-5)
    quoted = {("in-plane", 0): (-15, 19), ("in-plane", 1): (-5, 6), ("in-plane", 2): (-4, 7),
              ("cross-plane", 0): (-11, 63), ("cross-plane", 1): (-8, 14),
              ("cross-plane", 2): (-5, 7)}
    for (geometry, band), limits in quoted.items():
        e = [100 * (r[5] / r[4] - 1) for r in rows
             if r[0] == geometry and np.digitize(r[3], (99, 999)) == band]
        assert (round(min(e)), round(max(e))) == limits
