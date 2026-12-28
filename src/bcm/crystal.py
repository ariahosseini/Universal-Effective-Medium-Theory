"""Temperature dependence of Lambda_0 in pure crystals, from kinetic theory.

This rule is not in the papers cited by the package. See
docs/lambda0-temperature.md for the reasoning and the test against the data.
"""

import numpy as np
from scipy.integrate import quad

from ._tables import read_table
from .bulk import bulk_properties


def debye_temperature(material):
    """Debye temperature (K) from data/debye_temperatures.csv, which lists the sources."""
    for row in read_table("debye_temperatures.csv"):
        if row["material"] == material:
            return float(row["theta_K"])
    raise KeyError(
        f"No Debye temperature for {material}. The rule covers elements and binaries, not alloys."
    )


def debye_heat_capacity(T, theta):
    """Debye heat capacity divided by its classical limit (0 to 1)."""
    if not (T > 0 and theta > 0):
        raise ValueError("Temperatures must be positive.")

    def integrand(x):
        return x**4 * np.exp(-x) / np.expm1(-x) ** 2 if x > 0 else 0.0

    u = theta / T
    return 3 / u**3 * quad(integrand, 0, min(u, 100.0))[0]


def lambda0_crystal(material, T, kappa=None, T_ref=300, kappa_ref=None, theta=None):
    """Lambda_0 (m) of a pure crystal at T, from its fitted value at one temperature.

    Lambda_0(T) = Lambda_0(T_ref) * [kappa(T) / C(T)] / [kappa(T_ref) / C(T_ref)]

    C is the Debye heat capacity. The rule assumes that the shape of the MFP
    distribution does not change with T, so it does not apply to alloys.

    kappa     : bulk conductivity at T, W/(m K). By default the repository's
                value, which exists only at the tabulated temperatures.
    kappa_ref : conductivity at T_ref. By default the repository's value. Pass it
                when kappa comes from another source, so that both share one source.
    theta     : Debye temperature (K), by default from debye_temperature().
    """
    if theta is None:
        theta = debye_temperature(material)
    ref = bulk_properties(material, T_ref)
    if kappa is None:
        kappa = bulk_properties(material, T).kappa
    if kappa_ref is None:
        kappa_ref = ref.kappa
    heat_capacity_ratio = debye_heat_capacity(T, theta) / debye_heat_capacity(T_ref, theta)
    return ref.Lambda0 * (kappa / kappa_ref) / heat_capacity_ratio
