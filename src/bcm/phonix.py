"""Crystals from the Phonix database, at 300 K, and an estimate of Lambda_0.

Neither is in the papers cited by the package. Data: M. Ohnishi et al.,
npj Comput. Mater. 12, 150 (2026), arXiv:2504.21245. See docs/phonix.md.
"""

import re
from dataclasses import dataclass
from functools import cache

import numpy as np

from ._tables import DATA_DIR, read_table

T = 300
CURVES = DATA_DIR / "phonix_curves_300K.npz"
_ESTIMATE_NM = 0.0200  # nm per (W/(m K) A^4.5), the median over Phonix


@dataclass(frozen=True)
class PhonixMaterial:
    """One compound at 300 K. Its ``mp_id`` is the material name for kappa_eff and compare."""

    mp_id: str  # Materials Project id
    formula: str
    space_group: int
    n_atoms: int  # per primitive cell
    cell_volume: float  # of the primitive cell, m^3
    kappa: float  # Peierls part, W/(m K); this is what the MFP spectrum describes
    kappa_coherence: float  # the rest of the lattice conductivity, W/(m K)
    Lambda0: float  # m
    below_1nm: float  # share of kappa below 1 nm, where the spectrum starts
    Lambda0_over_estimate: float  # a value far from 1 is a reason to doubt the entry


@cache
def phonix_materials():
    """Every Phonix compound in the package."""
    return tuple(
        PhonixMaterial(
            r["mp_id"], r["formula"], int(r["space_group"]), int(r["n_atoms"]),
            float(r["cell_volume_A3"]) * 1e-30, float(r["kappa_W_mK"]),
            float(r["kappa_coherence_W_mK"]), float(r["Lambda0_nm"]) * 1e-9,
            float(r["below_1nm"]), float(r["Lambda0_over_estimate"]),
        )
        for r in read_table("phonix_300K.csv")
    )


@cache
def _by_id():
    return {m.mp_id: m for m in phonix_materials()}


def phonix_material(mp_id):
    """The entry for a Materials Project id, such as 'mp-2534'."""
    try:
        return _by_id()[mp_id]
    except KeyError:
        raise KeyError(f"{mp_id} is not among the Phonix compounds in this package.") from None


def _composition(formula):
    if not re.fullmatch(r"([A-Z][a-z]?\d*)+", formula):
        raise ValueError(f"Not a plain formula: {formula!r}. Example: 'Bi2Te3'.")
    counts = {}
    for element, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        counts[element] = counts.get(element, 0) + int(n or 1)
    divisor = np.gcd.reduce(list(counts.values()))
    return {e: n // divisor for e, n in counts.items()}


@cache
def _compositions():
    return tuple((m, _composition(m.formula)) for m in phonix_materials())


def find_phonix(formula):
    """All Phonix compounds of a formula, in any element order. Often several polymorphs."""
    wanted = _composition(formula)
    return [m for m, composition in _compositions() if composition == wanted]


@cache
def _curves():
    with np.load(CURVES) as f:
        mfp, ids, alpha = f["mfp_nm"] * 1e-9, f["mp_id"], f["alpha"].astype(float)
    return mfp, {f"mp-{i}": row for i, row in zip(ids, alpha)}


def phonix_curve(mp_id):
    """(mfp in m, normalized cumulative conductivity): 51 points from 1 nm to 100 um."""
    phonix_material(mp_id)
    mfp, alpha = _curves()
    return mfp.copy(), alpha[mp_id].copy()


def lambda0_estimate(kappa, cell_volume, n_atoms):
    """Rough Lambda_0 (m) of a crystal at 300 K from kappa and the unit cell alone.

    Lambda_0 / nm = 0.020 * kappa * v * sqrt(V), with kappa in W/(m K), V the
    volume of the primitive cell and v = V / n_atoms, both in cubic angstroms.

    An empirical rule with one constant, set on Phonix: typically within a factor
    of 1.4, and within 3.2 for 95% of compounds. Not for alloys. For other
    temperatures, scale the result as in lambda0_crystal.

    kappa       : bulk lattice conductivity at 300 K, W/(m K)
    cell_volume : volume of the primitive cell, m^3
    n_atoms     : atoms in the primitive cell
    """
    if not (np.all(np.asarray(kappa) > 0) and cell_volume > 0 and n_atoms >= 1):
        raise ValueError("kappa and cell_volume must be positive, and n_atoms at least 1.")
    volume = cell_volume * 1e30
    return _ESTIMATE_NM * 1e-9 * kappa * (volume / n_atoms) * volume**0.5
