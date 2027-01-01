# Validation against published data, and added geometries

Nothing on this page comes from the BCM papers. They compare the model with the BTE, in the published figures shown in [`Validation/`](../Validation/README.md).

## Films

<p align="center"><img src="figures/validation.png" alt="Closed form against measured Si membranes and against calculated GaAs, Si and GaN films" width="900"></p>

The comparison uses κ_eff/κ_bulk at room temperature, with no adjusted parameter. The model takes its bulk data from the almaBTE curves of this repository.

**Measured Si membranes.** J. Cuffe et al., Phys. Rev. B **91**, 245423 (2015), [arXiv:1408.6747](https://arxiv.org/abs/1408.6747), measured 11 suspended membranes from 15 to 1518 nm. The closed form is within 9% of every one. The full-spectrum method is within 8%, except at 15 nm, where it is 20% high.

**Calculated films.** H. Xie et al., Chin. Phys. B **34**, 046501 (2025), [arXiv:2501.15736](https://arxiv.org/abs/2501.15736), calculated films of 5 to 50 nm from first principles, with their own bulk spectra and the exact suppression functions. Six of their materials are in this repository. Error of this package relative to them:

| | Closed form | Full spectrum |
|---|---|---|
| Along the film: GaAs, Ge, InAs, Si | -29 to +1% | -23 to +3% |
| Along the film: AlN, GaN | +18 to +49% | -4 to +16% |
| Across the film: GaAs, Ge, InAs, Si | -25 to +15% | -14 to +14% |
| Across the film: AlN, GaN | +36 to +123% | +12 to +19% |

**For AlN and GaN films below 50 nm, use `method="full spectrum"`.** One Λ₀ does not describe their spectra well at short MFPs. The other differences also include the difference between two first-principles calculations of the bulk.

Both data sets were read from the published figures, to about 0.5 W/(m K) for the membranes and 0.2 percentage points for the calculated films. [`validation_data.csv`](validation_data.csv) has the values, and [`validation_results.csv`](validation_results.csv) has every comparison. The membranes are divided by the bulk value of 148 W/(m K) in the source figure.

## Added geometries

| Geometry | Function | L_c | Origin of the number |
|---|---|---|---|
| Dense polycrystal, mean grain size D | `grains(D)` | 0.86 D | Fitted to nanocrystalline Si by Z. Wang et al., Nano Lett. **11**, 2206 (2011), Table 3 |
| Transient thermal grating | `transient_grating(period)` | 0.28 × period | Fitted here to the exact S(Λ) |
| Film along which heat flows, surfaces of specularity p | `film_in_plane(L, specularity=p)` | 2.33 L (1+p)/(1−p) | The APL 2023 value times Ziman's factor |

### Grains

If grain boundaries scatter all phonons alike, they add 1/(0.86 D) to 1/Λ. That is the logistic S(Λ) exactly, so the closed form needs no further approximation for the geometry.

| Mean grain size | Measured at 310 K | Closed form at 300 K | Full spectrum |
|---|---|---|---|
| 76 nm | 0.18 | 0.20 | 0.23 |
| 144 nm | 0.22 | 0.28 | 0.32 |
| 550 nm | 0.53 | 0.49 | 0.50 |

The values are κ_eff/κ_bulk, and the measured ones are read from Fig. 4 of Wang et al. to about 3%. **This is a consistency check, not a validation,** because 0.86 was fitted to these samples. Another material may need another ratio, which `grains(D, ratio=...)` accepts.

At low temperature, Wang et al. find that the scattering depends on frequency, and this form fails.

### Transient gratings and specular films

The closed form is compared with an integral of the exact S(Λ) over the bulk spectrum, for the 949 [Phonix compounds](phonix.md) with κ above 10 W/(m K). The ranges cover 95% of them.

| Grating period | Error |
|---|---|
| 1 µm | -12 to +44% |
| 3 µm | -12 to +27% |
| 10 µm | -11 to +8% |
| 50 µm | -8 to 0% |

| Specularity | 30 nm film | 100 nm | 1 µm |
|---|---|---|---|
| 0 | -20 to +12% | -7 to +8% | -6 to +4% |
| 0.25 | -10 to +13% | -4 to +9% | -4 to +5% |
| 0.5 | -3 to +13% | -2 to +9% | -3 to +5% |
| 0.75 | -1 to +12% | -2 to +9% | -2 to +4% |

The exact functions are S = 3/x² · (1 − arctan(x)/x) with x = 2πΛ/period for the grating (A. A. Maznev et al., Phys. Rev. B **84**, 195206 (2011); [arXiv:1402.1449](https://arxiv.org/abs/1402.1449), Eq. 11), and Fuchs–Sondheimer for the film.

To rebuild the figure and the numbers: `python scripts/plot_validation.py`
