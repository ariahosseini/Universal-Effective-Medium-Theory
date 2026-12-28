"""Checks of the Lambda_0 temperature rule for pure crystals."""

import numpy as np
import pytest

import bcm
from bcm._tables import read_table
from bcm.crystal import debye_heat_capacity

CRYSTALS = [r["material"] for r in read_table("debye_temperatures.csv")]


def test_debye_heat_capacity():
    assert debye_heat_capacity(1e5, 300) == pytest.approx(1, abs=1e-5)
    assert debye_heat_capacity(300, 300) == pytest.approx(0.9517, abs=1e-4)
    assert debye_heat_capacity(5, 500) == pytest.approx(4 * np.pi**4 / 5 * 1e-6, rel=1e-3)
    with pytest.raises(ValueError):
        debye_heat_capacity(0, 300)


@pytest.mark.parametrize("material", CRYSTALS)
def test_reference_temperature_returns_the_fit(material):
    assert bcm.lambda0_crystal(material, 300) == pytest.approx(
        bcm.bulk_properties(material, 300).Lambda0
    )


def test_rule_against_the_fits():
    """The accuracy quoted in docs/lambda0-temperature.md."""
    error = {
        (m, T): np.log(bcm.lambda0_crystal(m, T) / bcm.bulk_properties(m, T).Lambda0)
        for m in CRYSTALS
        for T in (200, 400, 500, 600, 700, 800)
    }
    e = np.array(list(error.values()))
    assert len(e) == 60
    assert np.exp(np.sqrt(np.mean(e**2))) < 1.09
    assert np.exp(np.abs(e).max()) < 1.32
    assert max(error, key=lambda k: abs(error[k]))[0] == "Si"


def test_given_conductivity():
    base = bcm.lambda0_crystal("Si", 350, kappa=130)
    assert bcm.lambda0_crystal("Si", 350, kappa=260) == pytest.approx(2 * base)
    assert bcm.lambda0_crystal("Si", 350, kappa=260, kappa_ref=2 * 160.251) == pytest.approx(
        base, rel=1e-5
    )
    with pytest.raises(KeyError):
        bcm.lambda0_crystal("Si", 350)


def test_alloys_are_refused():
    with pytest.raises(KeyError, match="not alloys"):
        bcm.lambda0_crystal("Si0.5Ge0.5", 500)
