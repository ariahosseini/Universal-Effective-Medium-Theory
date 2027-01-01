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


def film_in_plane(L, specularity=0.0):
    """Film of thickness L, heat flowing along it: L_c = 2.33 L (APL 2023).

    The exact suppression function (APL 2023, Eq. 5) has a logarithmic tail
    that the logistic does not, so this underestimates kappa for very thin films.

    specularity : share p of phonons that the surfaces reflect like a mirror, from
                  0 (diffuse, the case in the paper) up to but not including 1. It
                  gives L_c = 2.33 L (1 + p) / (1 - p), Ziman's factor for smooth
                  boundaries. This is not in the paper; see docs/validation.md.
    """
    if not 0 <= specularity < 1:
        raise ValueError("specularity must lie in [0, 1).")
    label = f"film, in-plane, L = {_nm(L)}"
    if specularity:
        label += f", p = {specularity:g}"
    return Geometry(2.33 * L * (1 + specularity) / (1 - specularity), label=label)


def film_cross_plane(L):
    """Film of thickness L, heat flowing across it: L_c = 0.70 L (APL 2023)."""
    return Geometry(0.70 * L, label=f"film, cross-plane, L = {_nm(L)}")


def circular_wire(D):
    """Wire of diameter D: L_c = D (APL 2023, fit to Eq. 6)."""
    return Geometry(D, label=f"circular wire, D = {_nm(D)}")


def square_wire(L):
    """Wire of side L: L_c = 1.15 L (APL 2023)."""
    return Geometry(1.15 * L, label=f"square wire, L = {_nm(L)}")


def grains(D, ratio=0.86):
    """Dense polycrystal with mean grain size D: L_c = ratio * D.

    Not in the BCM papers. Grain boundaries that scatter all phonons alike add
    1 / (ratio * D) to 1 / Lambda, which is the logistic S(Lambda) exactly. The
    default ratio is the gray value of Z. Wang et al., Nano Lett. 11, 2206 (2011),
    Table 3, fitted to dense nanocrystalline Si. Grain boundaries in other
    materials may need another value. Not for temperatures far below 300 K, where
    that paper shows the scattering to depend on frequency.
    """
    return Geometry(ratio * D, label=f"grains, D = {_nm(D)}")


def transient_grating(period):
    """Bulk crystal probed by a transient thermal grating: L_c = 0.28 * period.

    Not in the BCM papers. The result is the apparent conductivity. The logistic
    stands in for S = 3 / x^2 * (1 - arctan(x) / x), x = 2 pi Lambda / period, for
    heat flow along the surface: A. A. Maznev et al., Phys. Rev. B 84, 195206
    (2011); C. Hua and A. J. Minnich, arXiv:1402.1449, Eq. (11). For periods of
    about 1 um and above.
    """
    return Geometry(0.28 * period, label=f"transient grating, period = {_nm(period)}")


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
    member with S(0) < 1 is rejected, because no rule is defined for it.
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
