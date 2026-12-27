"""Checks against the papers, exact integrals and the repository's own data."""

import numpy as np
import pytest
from scipy.integrate import quad

import bcm
from bcm._tables import read_table
from bcm.bulk import available_curves, logistic
from bcm.geometry import pore_table

NM = 1e-9


def exact_xi(*kn):
    """Integral of K(Lambda) S(Lambda) for logistic alpha, with t = alpha."""

    def integrand(t):
        u = t / (1 - t)  # Lambda / Lambda_0
        return 1 / np.prod([1 + k * u for k in kn])

    return quad(integrand, 0, 1, epsabs=1e-13, epsrel=1e-12, limit=500)[0]


# --- closed form -----------------------------------------------------------


def test_xi_reference_values_and_limits():
    assert bcm.xi(1) == pytest.approx(0.5, abs=1e-15)
    assert bcm.xi(3) == pytest.approx(0.323959, abs=1e-6)
    assert bcm.xi(0) == 1
    assert bcm.xi(np.inf) == 0
    assert bcm.xi(1e9) == pytest.approx(np.log(1e9) / 1e9, rel=0.06)


@pytest.mark.parametrize("kn", [1e-3, 0.2, 0.89, 0.91, 0.999, 1.001, 1.09, 1.11, 5, 300])
def test_xi_matches_its_defining_integral(kn):
    assert bcm.xi(kn) == pytest.approx(exact_xi(kn), rel=1e-9)


@pytest.mark.parametrize("d", [1e-3, 1e-6, 1e-8, 1e-9, 1e-12])
def test_xi_is_stable_near_one(d):
    for s in (d, -d):
        assert bcm.xi(1 + s) == pytest.approx(0.5 - s / 6 + s**2 / 12, abs=1e-10)


def test_xi_array_and_bad_input():
    kn = np.array([[0.0, 0.5], [1.0, 3.0]])
    assert bcm.xi(kn).shape == kn.shape
    assert np.all(np.diff(bcm.xi(np.logspace(-4, 4, 2000))) < 0)
    for bad in (-1, np.nan):
        with pytest.raises(ValueError):
            bcm.xi(bad)


@pytest.mark.parametrize("kn", [0.01, 0.5, 0.95, 1.0, 1.05, 2, 50])
def test_dxi_matches_finite_difference(kn):
    h = 1e-5 * kn
    assert bcm.dxi(kn) == pytest.approx((bcm.xi(kn + h) - bcm.xi(kn - h)) / (2 * h), rel=1e-6)


# --- two lengths, multiplied (APL 2023) ------------------------------------


def printed_two_lengths(a, b):
    """The APL 2023 expression as printed, valid away from its singular points."""
    return (
        a**2 * np.log(a) / ((a - 1) ** 2 * (a - b))
        + b**2 * np.log(b) / ((b - 1) ** 2 * (b - a))
        + 1 / ((a - 1) * (b - 1))
    )


def test_two_lengths():
    assert bcm.xi_two_lengths(3, 0.5) == pytest.approx(0.266010, abs=1e-6)
    assert bcm.xi_two_lengths(3, 0.5) == pytest.approx(printed_two_lengths(3, 0.5), rel=1e-12)
    assert bcm.xi_two_lengths(1, 1) == pytest.approx(1 / 3, abs=1e-12)
    assert bcm.xi_two_lengths(0, 0) == 1
    assert bcm.xi_two_lengths(4, 0) == pytest.approx(bcm.xi(4), rel=1e-12)


@pytest.mark.parametrize("pair", [(2, 2), (2, 2 + 1e-6), (2, 2.001), (1, 5), (0.3, 0.3), (40, 7)])
def test_two_lengths_matches_integral(pair):
    assert bcm.xi_two_lengths(*pair) == pytest.approx(exact_xi(*pair), rel=1e-8)


# --- full spectrum ---------------------------------------------------------


def test_spectrum_recovers_closed_form_for_a_logistic_curve():
    mfp = np.logspace(-16, 2, 20000)
    alpha = logistic(mfp, 200 * NM)
    L_c = np.array([1, 200, 5000]) * NM
    assert bcm.xi_spectrum(mfp, alpha, L_c) == pytest.approx(bcm.xi(200 * NM / L_c), rel=1e-5)


def test_spectrum_limits_and_bad_input():
    c = bcm.load_curve("Si", 300)
    assert bcm.xi_spectrum(c.mfp, c.alpha, 1e3) == pytest.approx(1, abs=1e-6)
    with pytest.raises(ValueError):
        bcm.xi_spectrum(c.mfp, c.kappa_cumulative, 1e-7)
    with pytest.raises(ValueError):
        bcm.xi_spectrum(c.mfp, c.alpha, 0)


# --- bulk data -------------------------------------------------------------


def test_refit_agrees_with_shipped_table_and_with_the_deleted_one():
    recovered = {(r["material"], r["T_K"]): r for r in read_table("bulk_recovered_from_history.csv")}
    rows = read_table("bulk_from_raw_curves.csv")
    assert len(rows) == len(available_curves()) == 442
    for r in rows:
        c = bcm.load_curve(r["material"], int(r["T_K"]))
        lam = bcm.fit_lambda0(c.mfp, c.alpha) / NM
        assert lam == pytest.approx(float(r["Lambda0_nm"]), rel=2e-4)
        assert c.kappa_bulk == pytest.approx(float(r["kappa_W_mK"]), rel=1e-5)
        old = recovered[r["material"], r["T_K"]]
        assert lam == pytest.approx(float(old["Lambda0_nm"]), rel=3e-4)
        assert c.kappa_bulk == pytest.approx(float(old["kappa_W_mK"]), rel=1e-5)


def test_lambda0_agrees_with_published_table2():
    for p in read_table("published_tables2_3_bulk.csv"):
        b = bcm.bulk_properties(p["material"], int(p["T_K"]))
        assert b.Lambda0 * 1e6 == pytest.approx(float(p["Lambda0_um"]), abs=0.0051)


def test_sources_are_kept_apart():
    repo = bcm.bulk_properties("Si", 300)
    paper = bcm.bulk_properties("Si", 300, kappa_source="table3")
    assert (repo.kappa, paper.kappa) == (160.251, 165)
    assert "Table III" in paper.kappa_source
    assert bcm.bulk_properties("InP", 300).kappa_source == "recovered table"
    assert bcm.bulk_properties("InP", 800).kappa_source == "raw curve"
    with pytest.raises(KeyError):
        bcm.bulk_properties("Si0.8Ge0.2", 300, kappa_source="table3")
    with pytest.raises(KeyError):
        bcm.bulk_properties("Si", 350)


def test_median_is_not_lambda0():
    c = bcm.load_curve("Si", 300)
    assert c.median_mfp / NM == pytest.approx(349, abs=2)
    assert bcm.fit_lambda0(c.mfp, c.alpha) / NM == pytest.approx(491, abs=1)


# --- geometry --------------------------------------------------------------


def test_pore_table():
    assert len(pore_table()) == 56
    g = bcm.aligned_pores("circle", 0.25, 100 * NM)
    assert (g.L_c / NM, g.S0) == (pytest.approx(182), 0.59)
    for args in [("circle", 0.22), ("triangle", 0.45), ("hexagon", 0.25)]:
        with pytest.raises(ValueError):
            bcm.aligned_pores(*args, 100 * NM)


def test_porous_film_example_from_apl():
    pores = bcm.aligned_pores("square", 0.25, 100e-6)
    both = bcm.combine(bcm.film_in_plane(100e-6), pores)
    assert both.L_c * 1e6 == pytest.approx(94, abs=0.5)
    assert both.S0 == 0.56
    with pytest.raises(ValueError):
        bcm.combine(pores, pores)


# --- model -----------------------------------------------------------------


@pytest.mark.parametrize("D, expected", [(0.1e-6, 0.26), (1e-6, 0.62), (10e-6, 0.89)])
def test_si_wires_quoted_in_apl(D, expected):
    assert round(bcm.kappa_eff("Si", 300, bcm.circular_wire(D)).ratio, 2) == expected


@pytest.mark.parametrize(
    "material, closed, spectrum",
    [
        ("Si", 0.72, 0.72),
        ("Si0.8Ge0.2", 0.82, 0.80),
        ("AlAs", 0.67, 0.67),
        ("Al0.9In0.1As", 0.65, 0.66),
        ("Ge0.1Sn0.9", 0.63, 0.65),
        ("Sn", 0.65, 0.66),
    ],
)
def test_porous_reductions(material, closed, spectrum):
    """Circular pores, phi = 0.25, L = 100 nm, 500 K. Reference: the project brief."""
    a, b = bcm.compare(material, 500, bcm.aligned_pores("circle", 0.25, 100 * NM))
    assert (a.method, b.method) == ("closed form", "full spectrum")
    assert 1 - a.ratio == pytest.approx(closed, abs=0.0051)
    assert 1 - b.ratio == pytest.approx(spectrum, abs=0.0051)


def test_result_is_consistent():
    g = bcm.aligned_pores("square", 0.25, 100 * NM)
    r = bcm.kappa_eff("Si", 300, g, kappa_source="table3")
    assert r.kappa == pytest.approx(165 * 0.56 * bcm.xi(r.Kn))
    with pytest.raises(ValueError):
        bcm.kappa_eff("Si", 300, g, method="exact")
    with pytest.raises(KeyError):
        bcm.kappa_eff("Ga0.5In0.5P", 300, g, method="full spectrum")
