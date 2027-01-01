"""Checks of the Phonix data and of the Lambda_0 estimate."""

import numpy as np
import pytest

import bcm

NM = 1e-9


def test_every_entry():
    materials = bcm.phonix_materials()
    assert len(materials) == len({m.mp_id for m in materials}) == 6490
    for m in materials:
        mfp, alpha = bcm.phonix_curve(m.mp_id)
        assert mfp.shape == alpha.shape == (51,)
        assert alpha[0] == pytest.approx(m.below_1nm, abs=1e-4)
        assert alpha[-1] == 1 and np.all(np.diff(alpha) >= 0)
        assert m.kappa > 0 and m.Lambda0 > 0
        ratio = m.Lambda0 / bcm.lambda0_estimate(m.kappa, m.cell_volume, m.n_atoms)
        assert ratio == pytest.approx(m.Lambda0_over_estimate, rel=6e-3)


def test_shipped_lambda0_is_the_fit():
    for m in bcm.phonix_materials()[::50]:
        fit = bcm.fit_lambda0(*bcm.phonix_curve(m.mp_id))
        assert fit == pytest.approx(m.Lambda0, rel=1e-3, abs=1e-4 * NM)


def test_coarse_grid_does_not_move_lambda0():
    grid, _ = bcm.phonix_curve("mp-149")
    for material in ("Si", "GaAs", "AlN", "Ge"):
        c = bcm.load_curve(material, 300)
        alpha = np.interp(np.log(grid), np.log(c.mfp), c.alpha)
        assert bcm.fit_lambda0(grid, alpha) == pytest.approx(
            bcm.bulk_properties(material, 300).Lambda0, rel=0.01
        )


def test_find_by_formula():
    ids = [m.mp_id for m in bcm.find_phonix("GaAs")]
    assert "mp-2534" in ids and ids == [m.mp_id for m in bcm.find_phonix("As2Ga2")]
    assert bcm.find_phonix("SiGe3Sn7") == []
    with pytest.raises(ValueError):
        bcm.find_phonix("Si0.8Ge0.2")


def test_phonix_names_work_in_the_model():
    closed, spectrum = bcm.compare("mp-2534", 300, bcm.circular_wire(100 * NM))
    assert closed.kappa_source == "Phonix"
    assert closed.kappa == pytest.approx(spectrum.kappa, rel=0.1)
    assert closed.kappa_bulk == pytest.approx(39.7, abs=0.1)
    assert bcm.bulk_properties("GaAs", 300).Lambda0 / NM == pytest.approx(183, abs=1)
    assert bcm.bulk_properties("mp-2534", 300).Lambda0 / NM == pytest.approx(220, abs=1)
    assert 100 * NM < bcm.load_curve("mp-2534", 300).median_mfp < 400 * NM
    for args in [("mp-2534", 400), ("mp-0", 300), ("mp-2534", 300, "table3")]:
        with pytest.raises(KeyError):
            bcm.bulk_properties(*args)


def test_median_below_the_first_point_is_refused():
    m = next(m for m in bcm.phonix_materials() if m.below_1nm > 0.5)
    with pytest.raises(ValueError, match="below the first"):
        _ = bcm.load_curve(m.mp_id, 300).median_mfp


def test_closed_form_accuracy():
    """The 100 nm row of the accuracy table in docs/phonix.md."""
    good = [m for m in bcm.phonix_materials() if m.kappa > 10]
    error = [bcm.xi(m.Lambda0 / 1e-7) / bcm.xi_spectrum(*bcm.phonix_curve(m.mp_id), 1e-7) - 1
             for m in good]
    assert len(good) == 949
    assert np.percentile(error, [2.5, 97.5]) == pytest.approx([-0.08, 0.15], abs=0.006)


def test_estimate_accuracy():
    resolved = [m for m in bcm.phonix_materials() if m.below_1nm < 0.5]
    factor = np.exp(np.abs(np.log([m.Lambda0_over_estimate for m in resolved])))
    assert len(resolved) == 4995
    assert np.percentile(factor, [50, 90, 95]) == pytest.approx([1.43, 2.55, 3.14], abs=0.02)
    with pytest.raises(ValueError):
        bcm.lambda0_estimate(0, 45e-30, 2)
