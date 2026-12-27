"""Geometry parameters of the BCM: L_c (called L_w in APL 2023) and S(0)."""

import math
from dataclasses import dataclass

from ._tables import read_table


@dataclass(frozen=True)
class Geometry:
    """L_c in metres, and S0 = kappa_Fourier / kappa_bulk."""

    L_c: float
    S0: float = 1.0
    label: str = ""

    def __post_init__(self):
        if not self.L_c > 0:
            raise ValueError("L_c must be positive.")
        if not 0 < self.S0 <= 1:
            raise ValueError("S(0) must lie in (0, 1].")


def _nm(length):
    return f"{length * 1e9:g} nm"


def film_in_plane(L):
    """Film of thickness L, heat flowing along it: L_c = 2.33 L (APL 2023).

    The exact suppression function (APL 2023, Eq. 5) has a logarithmic tail
    that the logistic does not, so this underestimates kappa for very thin films.
    """
    return Geometry(2.33 * L, label=f"film, in-plane, L = {_nm(L)}")


def film_cross_plane(L):
    """Film of thickness L, heat flowing across it: L_c = 0.70 L (APL 2023)."""
    return Geometry(0.70 * L, label=f"film, cross-plane, L = {_nm(L)}")


def circular_wire(D):
    """Wire of diameter D: L_c = D (APL 2023, fit to Eq. 6)."""
    return Geometry(D, label=f"circular wire, D = {_nm(D)}")


def square_wire(L):
    """Wire of side L: L_c = 1.15 L, as printed in APL 2023.

    Two slabs of 2.33 L combined by Matthiessen's rule give 1.165 L.
    """
    return Geometry(1.15 * L, label=f"square wire, L = {_nm(L)}")


def pore_table():
    """IJHMT 2022a, Table I, as {(shape, porosity): (L_c / L, S0)}."""
    return {
        (r["shape"], float(r["porosity"])): (float(r["Lc_over_L"]), float(r["S0"]))
        for r in read_table("published_table1_pores.csv")
    }


def aligned_pores(shape, porosity, L):
    """Aligned pores with periodicity L, from IJHMT 2022a, Table I.

    Heat flows along x. ``shape`` is circle, square, triangle, rhombus,
    rectangle_lx2ly (long side along x) or rectangle_ly2lx (long side along y).
    Only tabulated porosities are accepted; nothing is interpolated.
    """
    table = pore_table()
    shapes = sorted({s for s, _ in table})
    if shape not in shapes:
        raise ValueError(f"Unknown pore shape {shape!r}. Choose from {shapes}.")
    for (s, phi), (ratio, s0) in table.items():
        if s == shape and math.isclose(phi, porosity, abs_tol=1e-9):
            return Geometry(ratio * L, s0, f"{shape} pores, phi = {phi:g}, L = {_nm(L)}")
    available = sorted(phi for s, phi in table if s == shape)
    raise ValueError(f"No Table I entry for {shape} at porosity {porosity}. Available: {available}.")


def combine(*geometries):
    """Several confinements at once by Matthiessen's rule (APL 2023).

    1/L_c = sum of 1/L_i. S(0) is that of the porous member. More than one
    member with S(0) < 1 is rejected, because the papers give no rule for it.
    """
    if len(geometries) < 2:
        raise ValueError("Give at least two geometries.")
    porous = [g for g in geometries if g.S0 < 1]
    if len(porous) > 1:
        raise ValueError("Only one of the combined geometries may have S(0) < 1.")
    return Geometry(
        1.0 / sum(1.0 / g.L_c for g in geometries),
        porous[0].S0 if porous else 1.0,
        " + ".join(g.label for g in geometries),
    )
