"""Ballistic Correction Model (BCM) for thermal conductivity in nanostructures.

An independent implementation of the model.

References (cited in the docstrings by the short names on the left):

IJHMT 2022a : Hosseini et al., Int. J. Heat Mass Transf. 183, 122040 (arXiv:2105.10613)
IJHMT 2022b : Hosseini et al., Int. J. Heat Mass Transf. 195, 123191 (arXiv:2203.13279)
APL 2023    : Hosseini et al., Appl. Phys. Lett. 122, 262202

Equation numbers for the first two refer to the arXiv versions. Lengths are in
metres, temperatures in K and conductivities in W/(m K).
"""

from importlib.metadata import version

from .bulk import BulkProperties, MFPCurve, bulk_properties, fit_lambda0, load_curve
from .core import dxi, suppression, xi, xi_spectrum, xi_two_lengths
from .crystal import lambda0_crystal
from .geometry import (
    Geometry,
    aligned_pores,
    circular_wire,
    combine,
    film_cross_plane,
    film_in_plane,
    grains,
    square_wire,
    transient_grating,
)
from .model import Result, compare, kappa_eff
from .phonix import (
    PhonixMaterial,
    find_phonix,
    lambda0_estimate,
    phonix_curve,
    phonix_material,
    phonix_materials,
)

__version__ = version("ballistic-correction-model")

__all__ = [
    "BulkProperties",
    "Geometry",
    "MFPCurve",
    "PhonixMaterial",
    "Result",
    "aligned_pores",
    "bulk_properties",
    "circular_wire",
    "combine",
    "compare",
    "dxi",
    "film_cross_plane",
    "film_in_plane",
    "find_phonix",
    "fit_lambda0",
    "grains",
    "kappa_eff",
    "lambda0_crystal",
    "lambda0_estimate",
    "load_curve",
    "phonix_curve",
    "phonix_material",
    "phonix_materials",
    "square_wire",
    "suppression",
    "transient_grating",
    "xi",
    "xi_spectrum",
    "xi_two_lengths",
]
