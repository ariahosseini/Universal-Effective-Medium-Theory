"""Bulk data: the raw almaBTE curves, the one-parameter fit, and lookup tables."""

import os
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from . import phonix
from ._tables import read_table

RAW_FOLDER = "Cumulative-Thermal-Conductivity"
_NAME = re.compile(r"(?P<material>[^_]+)_(?P<mesh>\d+_\d+_\d+)_1,0,0_(?P<T>\d+)K\.kappacumul_MFP$")


@dataclass(frozen=True)
class MFPCurve:
    """One cumulative curve: raw almaBTE data along [100], or a Phonix compound."""

    material: str
    T: int
    mesh: str
    mfp: np.ndarray  # m
    kappa_cumulative: np.ndarray  # W/(m K)
    alpha: np.ndarray  # kappa_cumulative / kappa_bulk
    path: Path

    @property
    def kappa_bulk(self):
        return float(self.kappa_cumulative[-1])

    @property
    def median_mfp(self):
        """MFP below which half of the heat is carried (m). Lambda_0 is the fit parameter."""
        i = int(np.searchsorted(self.alpha, 0.5))
        if i == 0:
            raise ValueError(f"Over half of kappa of {self.material} lies below the first MFP point.")
        x, a = np.log(self.mfp[i - 1 : i + 1]), self.alpha[i - 1 : i + 1]
        return float(np.exp(np.interp(0.5, a, x)))


@dataclass(frozen=True)
class BulkProperties:
    material: str
    T: int
    Lambda0: float  # m
    kappa: float  # W/(m K)
    Lambda0_source: str
    kappa_source: str


def logistic(mfp, Lambda0):
    """alpha(Lambda) = 1 / (1 + Lambda_0 / Lambda). IJHMT 2022a, Eq. (10)."""
    return 1.0 / (1.0 + Lambda0 / np.asarray(mfp, dtype=float))


def fit_lambda0(mfp, alpha):
    """Fit Lambda_0 (m) of IJHMT 2022a, Eq. (10), to a cumulative curve.

    Unweighted least squares over the given points, which reproduces the
    Lambda_0 tables of this repository. ``MFPCurve.median_mfp`` is a separate
    quantity, read directly from the curve.
    """
    mfp = np.asarray(mfp, dtype=float)
    alpha = np.asarray(alpha, dtype=float)
    start = np.log(mfp[min(int(np.searchsorted(alpha, 0.5)), mfp.size - 1)])
    fit = least_squares(
        lambda p: logistic(mfp, np.exp(p[0])) - alpha, [start], xtol=1e-12, ftol=1e-12, gtol=1e-12
    )
    return float(np.exp(fit.x[0]))


def raw_data_dir():
    """Folder with the raw curves.

    $BCM_RAW_DATA if set, then the copy inside an installed package, then the
    folder in this checkout.
    """
    env = os.environ.get("BCM_RAW_DATA")
    if env:
        candidates = [Path(env)]
    else:
        here = Path(__file__).resolve()
        candidates = [here.parent / "raw_curves", here.parents[2] / RAW_FOLDER]
    for folder in candidates:
        if folder.is_dir():
            return folder
    raise FileNotFoundError(
        f"Raw curves not found at {' or '.join(map(str, candidates))}. Reinstall the package, "
        f"or set BCM_RAW_DATA to the repository's {RAW_FOLDER} folder."
    )


@lru_cache(maxsize=4)
def _index(folder):
    found = {}
    for path in sorted(folder.glob("*/*.kappacumul_MFP")):
        m = _NAME.match(path.name)
        if m is None:
            raise ValueError(f"Unexpected raw file name: {path}")
        key = (m["material"], int(m["T"]))
        if key in found:
            raise ValueError(f"Two raw curves for {key}: {found[key][0]} and {path}")
        found[key] = (path, m["mesh"].replace("_", "x"))
    return found


def available_curves():
    """Sorted (material, T) pairs that have a raw curve."""
    return sorted(_index(raw_data_dir()))


def load_curve(material, T):
    """Read the raw curve of a material, named as in the files, e.g. 'Si0.8Ge0.2'.

    A name such as 'mp-2534' gives the Phonix curve, which exists at 300 K only.
    """
    if material.startswith("mp-"):
        kappa = _phonix(material, T).kappa
        mfp, alpha = phonix.phonix_curve(material)
        return MFPCurve(material, int(T), "not listed", mfp, kappa * alpha, alpha, phonix.CURVES)
    try:
        path, mesh = _index(raw_data_dir())[(material, T)]
    except KeyError:
        raise KeyError(f"The repository has no raw curve for {material} at {T} K.") from None
    mfp, kappa, alpha = np.loadtxt(path, delimiter=",", skiprows=1, unpack=True)
    return MFPCurve(material, int(T), mesh, mfp, kappa, alpha, path)


def _phonix(material, T):
    if T != phonix.T:
        raise KeyError(f"Phonix data are at {phonix.T} K only, not {T} K.")
    return phonix.phonix_material(material)


def _find(table, material, T):
    for r in read_table(table):
        if r["material"] == material and int(r["T_K"]) == T:
            return r
    return None


def bulk_properties(material, T, kappa_source="repo"):
    """Tabulated Lambda_0 and kappa_bulk.

    kappa_source="repo"   : last value of the raw curve. For InGaP, and InP below
                            800 K, no raw curve exists and the values come from
                            the tables recovered from this repository's history.
    kappa_source="table3" : IJHMT 2022a, Table III, from the full BTE. Elements
                            and binaries only.

    A name such as 'mp-2534' gives a Phonix compound, at 300 K only. Its kappa is
    the Peierls part, which is what the MFP spectrum describes.

    Lambda_0 always comes from the repository data. No interpolation in T or x.
    """
    if material.startswith("mp-"):
        if kappa_source != "repo":
            raise KeyError("Table III has no Phonix compounds.")
        m = _phonix(material, T)
        return BulkProperties(material, T, m.Lambda0, m.kappa, "fit to Phonix curve", "Phonix")
    row, source = _find("bulk_from_raw_curves.csv", material, T), "fit to raw curve"
    kappa_label = "raw curve"
    if row is None:
        row, source = _find("bulk_recovered_from_history.csv", material, T), "recovered table"
        kappa_label = source
    if row is None:
        raise KeyError(f"No bulk data for {material} at {T} K.")
    kappa = float(row["kappa_W_mK"])
    if kappa_source == "table3":
        published = _find("published_tables2_3_bulk.csv", material, T)
        if published is None:
            raise KeyError(f"Table III has no entry for {material} at {T} K.")
        kappa, kappa_label = float(published["kappa_W_mK"]), "IJHMT 2022a, Table III (full BTE)"
    elif kappa_source != "repo":
        raise ValueError("kappa_source must be 'repo' or 'table3'.")
    return BulkProperties(material, T, float(row["Lambda0_nm"]) * 1e-9, kappa, source, kappa_label)
