"""Effective conductivity by the closed form or by the full bulk spectrum."""

from dataclasses import dataclass

from .bulk import bulk_properties, load_curve
from .core import xi, xi_spectrum


@dataclass(frozen=True)
class Result:
    """kappa = kappa_bulk * S0 * xi, with the method and data source named."""

    material: str
    T: int
    geometry: str
    method: str  # "closed form" or "full spectrum"
    kappa: float  # W/(m K)
    kappa_bulk: float
    kappa_source: str
    S0: float
    xi: float
    L_c: float  # m
    Kn: float  # Lambda_0 / L_c

    @property
    def ratio(self):
        """kappa / kappa_bulk."""
        return self.S0 * self.xi


def kappa_eff(material, T, geometry, method="closed form", kappa_source="repo"):
    """Effective thermal conductivity of a nanostructured material.

    method="closed form"   : kappa_bulk S(0) Xi(Kn). IJHMT 2022a, Eqs. (13)-(14);
                             APL 2023, Eqs. (1)-(2).
    method="full spectrum" : kappa_bulk S(0) times the integral of the raw MFP
                             spectrum. IJHMT 2022a, Eq. (4) with Eq. (11).

    ``kappa_source`` is passed to ``bulk_properties``. It scales kappa only;
    the ratio to bulk does not depend on it.
    """
    bulk = bulk_properties(material, T, kappa_source)
    kn = bulk.Lambda0 / geometry.L_c
    if method == "closed form":
        correction = float(xi(kn))
    elif method == "full spectrum":
        curve = load_curve(material, T)
        correction = float(xi_spectrum(curve.mfp, curve.alpha, geometry.L_c))
    else:
        raise ValueError("method must be 'closed form' or 'full spectrum'.")
    return Result(
        material=material,
        T=T,
        geometry=geometry.label,
        method=method,
        kappa=bulk.kappa * geometry.S0 * correction,
        kappa_bulk=bulk.kappa,
        kappa_source=bulk.kappa_source,
        S0=geometry.S0,
        xi=correction,
        L_c=geometry.L_c,
        Kn=kn,
    )


def compare(material, T, geometry, kappa_source="repo"):
    """(closed form, full spectrum) results for the same case."""
    return tuple(
        kappa_eff(material, T, geometry, method, kappa_source)
        for method in ("closed form", "full spectrum")
    )
