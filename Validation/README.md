# Validation

The BCM against BTE simulations.

## Porous materials (OpenBTE)

Porous Si, GaAs and InAs:
<p align="center"><img src="kappa.png" alt="BCM against BTE for porous Si, GaAs and InAs" width="500"></p>

Porous GeSn, AlGaAs and InGaP:
<p align="center"><img src="kappa_predic_alloys.png" alt="BCM against BTE for porous alloys" width="500"></p>

## Thin films, published (almaBTE)

Source: Appl. Phys. Lett. **122**, 262202 (2023), Fig. 2(a) and (b). The numbers behind these plots are not in this repository.

| In-plane | Cross-plane |
|---|---|
| <img src="kappa_predic.png" alt="Published: BCM against almaBTE for in-plane films" width="400"> | <img src="kappa_predic_crossplane.png" alt="Published: BCM against almaBTE for cross-plane films" width="400"> |

## Thin films, recalculated

<p align="center"><img src="../docs/figures/films_recalculated.png" alt="Closed form against the exact isotropic film solution" width="850"></p>

This is a new calculation, made in January 2027. It covers the same materials and the same ranges, 10 nm to 10 µm and 300 to 800 K, but the points do not coincide with the published ones:

| | Published | Recalculated |
|---|---|---|
| Film solution | Mode by mode, with the direction of each MFP (Eq. 4) | Exact S(Λ) for isotropic MFPs (Eq. 5) |
| Bulk input | almaBTE phonon modes | almaBTE cumulative curves in [`Cumulative-Thermal-Conductivity/`](../Cumulative-Thermal-Conductivity) |
| Thicknesses | Not listed | 13, evenly spaced on a log scale |

Error of the closed form relative to the recalculated film, over all three materials and all temperatures:

| Thickness | In-plane | Cross-plane |
|---|---|---|
| Below 100 nm | -15 to +19% | -11 to +63% |
| 100 nm to below 1 µm | -5 to +6% | -8 to +14% |
| 1 µm and above | -4 to +7% | -5 to +7% |

Both sides use the same bulk curves. The comparison therefore tests the two logistic approximations of the model, but not the bulk data or the isotropic assumption.

The values are in [`docs/films_recalculated.csv`](../docs/films_recalculated.csv). To rebuild them and the figure: `python scripts/plot_films.py`
