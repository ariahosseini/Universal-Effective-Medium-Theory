# Universal Effective Medium Theory

[![PyPI](https://img.shields.io/pypi/v/ballistic-correction-model)](https://pypi.org/project/ballistic-correction-model/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702007.svg)](https://doi.org/10.5281/zenodo.25702007)

Data and code for the **Ballistic Correction Model (BCM)**, a closed-form estimate of lattice thermal conductivity in nanostructured dielectrics: porous materials, thin films and nanowires.

At the nanoscale, phonons with long mean free paths (MFPs) stop diffusing, and Fourier's law overestimates heat flow. The Boltzmann transport equation (BTE) captures this but is expensive to solve. The BCM keeps the full spread of phonon MFPs, unlike gray models, and reduces the problem to one Knudsen number.

- [Quick start](#quick-start)
- [Theory](#theory)
- [Geometry parameters](#geometry-parameters)
- [When to use the closed form](#when-to-use-the-closed-form)
- [Data in this repository](#data-in-this-repository)
- [Figures](#figures)
- [References](#references)
- [License](#license)

## Quick start

```bash
pip install ballistic-correction-model
```

```python
import bcm

nm = 1e-9
pores = bcm.aligned_pores("circle", porosity=0.25, L=100 * nm)

for r in bcm.compare("Si0.8Ge0.2", 300, pores):
    print(r.method, round(r.kappa, 2), "W/(m K)")
# closed form 1.27 W/(m K)
# full spectrum 1.56 W/(m K)
```

Lengths are in metres, temperatures in K and conductivities in W/(m K). Each result names the method and the source of the bulk conductivity. More cases are in [`examples/quickstart.py`](examples/quickstart.py).

The `bcm` package is an independent implementation of the model, added in December 2026.

## Theory

The effective conductivity integrates the bulk MFP spectrum $K(\Lambda)$ against a suppression function $S(\Lambda)$ set by the geometry:

```math
\kappa_{\rm eff} = \int_0^\infty K(\Lambda)\,S(\Lambda)\,d\Lambda
```

The BCM approximates both with logistic functions. The normalized cumulative bulk conductivity is

```math
\alpha(\Lambda) = \frac{1}{\kappa_{\rm bulk}}\int_0^\Lambda K(\Lambda')\,d\Lambda' \approx \frac{1}{1 + \Lambda_0/\Lambda}
```

and the suppression function is

```math
S(\Lambda) \approx \frac{S(0)}{1 + \Lambda/L_c}
```

The integral then has a closed form:

```math
\kappa_{\rm eff} = \kappa_{\rm bulk}\,S(0)\,\Xi({\rm Kn}), \qquad \Xi({\rm Kn}) = \frac{1 + {\rm Kn}\,(\ln {\rm Kn} - 1)}{({\rm Kn}-1)^2}, \qquad {\rm Kn} = \frac{\Lambda_0}{L_c}
```

| Symbol | Meaning |
|---|---|
| $\Lambda_0$ | Characteristic MFP of the bulk material, from the logistic fit |
| $L_c$ | Geometric length, also written $L_w$ |
| $S(0)$ | $\kappa_{\rm Fourier}/\kappa_{\rm bulk}$. It is 1 for non-porous films and wires, and below 1 for porous materials |

Limits: $\Xi \to 1$ as Kn → 0 (diffusive), $\Xi(1) = 1/2$, and $\Xi \approx \ln({\rm Kn})/{\rm Kn}$ for large Kn (ballistic).

<p align="center"><img src="Kn.png" alt="Ballistic correction term against Knudsen number" width="500"></p>

The docstrings cite the source equation of each function.

### Λ₀ at other temperatures

For pure crystals, Λ₀ at one temperature gives Λ₀ at others through kinetic theory, with C the Debye heat capacity:

```math
\Lambda_0(T) = \Lambda_0(T_{\rm ref})\,\frac{\kappa_{\rm bulk}(T)\,/\,C(T)}{\kappa_{\rm bulk}(T_{\rm ref})\,/\,C(T_{\rm ref})}
```

<p align="center"><img src="docs/figures/lambda0_crystals.png" alt="Lambda_0 from the rule and from the fits, ten crystals, 200 to 800 K" width="850"></p>

The function is `bcm.lambda0_crystal`. It matches the fits to 8% typically and to a factor of 1.31 at worst (Si at 200 K). It does not apply to alloys. [`docs/lambda0-temperature.md`](docs/lambda0-temperature.md) has the reasoning and the test.

### Λ₀ from κ and the unit cell

Where no MFP spectrum exists, `bcm.lambda0_estimate` gives a rough Λ₀ of a crystal at 300 K from its bulk conductivity and its primitive cell:

```math
\Lambda_0 \approx 0.020\;\kappa_{\rm bulk}\;v\,\sqrt{V}
```

Λ₀ is in nm, κ in W/(m K), V is the volume of the primitive cell in Å³ and v = V/n is the volume per atom. The rule is empirical, with its one constant set on the 6,490 compounds below. It is typically within a factor of 1.4, and within 3.2 for 95% of them. It does not apply to alloys. [`docs/phonix.md`](docs/phonix.md) has the test.

## Geometry parameters

| Geometry | Function | $L_c$ | $S(0)$ |
|---|---|---|---|
| Film, heat along it | `film_in_plane(L)` | 2.33 L | 1 |
| The same, surfaces of specularity p ¹ | `film_in_plane(L, specularity=p)` | 2.33 L (1+p)/(1−p) | 1 |
| Film, heat across it | `film_cross_plane(L)` | 0.70 L | 1 |
| Circular wire | `circular_wire(D)` | D | 1 |
| Square wire | `square_wire(L)` | 1.15 L | 1 |
| Aligned pores, periodicity L | `aligned_pores(shape, porosity, L)` | [table](src/bcm/data/published_table1_pores.csv) × L | [table](src/bcm/data/published_table1_pores.csv) |
| Dense polycrystal, grain size D ¹ | `grains(D)` | 0.86 D | 1 |
| Transient thermal grating ¹ | `transient_grating(period)` | 0.28 × period | 1 |
| Several at once | `combine(a, b)` | $1/L_c = \sum 1/L_i$ | that of the pores |

¹ Not in the BCM papers. [`docs/validation.md`](docs/validation.md) has the sources and limits. The grain value was fitted to Si.

The pore table covers six shapes at porosities from 0.05 to 0.50. The package accepts only tabulated porosities and does not interpolate.

## When to use the closed form

`bcm.compare` returns the closed form next to a direct integral over the raw almaBTE spectrum with the same $S(\Lambda)$. The gap between them is the error of fitting the bulk spectrum with one parameter. It is not a comparison with a full BTE solution.

<p align="center"><img src="docs/figures/closed_form_vs_spectrum.png" alt="Closed form and full spectrum for GaAs, Si and Si0.8Ge0.2 at 300 K" width="850"></p>

Range of that error over every temperature and composition here:

| System | $L_c$ = 10 nm | 100 nm | 1 µm |
|---|---|---|---|
| GaAs | +4 to +16% | 0 to +1% | -1 to 0% |
| InAs | -5 to -2% | -3 to 0% | 0 to +1% |
| Si | -15 to -4% | -22 to -1% | -3 to +9% |
| Ge | -9 to -6% | -11 to 0% | +4 to +6% |
| AlN | +14 to +79% | -3 to +15% | -2 to -1% |
| GaN | +35 to +69% | 0 to +14% | -5 to -2% |
| AlGaAs | -50 to -10% | -15 to +2% | -1 to +4% |
| AlGaN | -49 to -17% | -16 to +3% | +1 to +5% |
| AlInAs | -51 to -13% | -12 to +3% | 0 to +4% |
| SiGe | -77 to -51% | -43 to -12% | -4 to +7% |
| SiSn | -69 to -30% | -30 to +2% | 0 to +6% |
| GeSn | -73 to -12% | -40 to +4% | -2 to +8% |

All systems are in [`docs/closed_form_error.csv`](docs/closed_form_error.csv).

- **At about 1 µm and above,** the closed form is within 10%.
- **For alloys at tens of nanometres,** use `method="full spectrum"`. The closed form can be low by half or more.
- **For very thin films with in-plane heat flow,** the logistic $S(\Lambda)$ itself runs low, in both methods, because the exact suppression function has a logarithmic tail.

## Data in this repository

| Location | Contents |
|---|---|
| [`Cumulative-Thermal-Conductivity/`](Cumulative-Thermal-Conductivity) | 442 raw almaBTE curves, 200–800 K, with plots |
| [`src/bcm/data/bulk_from_raw_curves.csv`](src/bcm/data/bulk_from_raw_curves.csv) | $\Lambda_0$, median MFP and $\kappa_{\rm bulk}$ for each raw curve |
| [`src/bcm/data/bulk_recovered_from_history.csv`](src/bcm/data/bulk_recovered_from_history.csv) | Tables restored from this repository's history, including InGaP and InP |
| [`src/bcm/data/phonix_300K.csv`](src/bcm/data/phonix_300K.csv) | $\Lambda_0$ and κ of 6,490 compounds from Phonix, at 300 K |
| [`src/bcm/data/published_table1_pores.csv`](src/bcm/data/published_table1_pores.csv) | Pore geometry (reference 1, Table I) |
| [`src/bcm/data/published_tables2_3_bulk.csv`](src/bcm/data/published_tables2_3_bulk.csv) | Λ₀ and full-BTE conductivity (reference 1, Tables II and III) |

Materials are AlAs, AlN, GaAs, GaN, GaP, Ge, InAs, InP, Si and Sn, and the alloys AlGaAs, AlGaN, AlInAs, GeSn, InGaP, SiGe and SiSn in steps of 0.1.

**There are two sources for $\kappa_{\rm bulk}$.** The package uses the raw almaBTE curves by default, since they also cover the alloys. Pass `kappa_source="table3"` for the full-BTE values, which cover elements and binaries. The two can differ by up to 20%. The ratio $\kappa_{\rm eff}/\kappa_{\rm bulk}$ is the same either way.

[`docs/data-notes.md`](docs/data-notes.md) explains how the tables were made.

To rebuild the derived tables and the figures, and to run the tests:

```bash
git clone https://github.com/ariahosseini/Universal-Effective-Medium-Theory.git
cd Universal-Effective-Medium-Theory
pip install -e ".[dev]"
python scripts/build_tables.py
python scripts/plot_closed_form_vs_spectrum.py
python scripts/plot_lambda0_temperature.py
python scripts/plot_films.py
pytest
```

### 6,490 more crystals, at 300 K

The package also holds Λ₀, κ and the MFP spectrum of 6,490 compounds from the [Phonix database](https://arxiv.org/abs/2504.21245). They are used by their Materials Project id:

```python
for m in bcm.find_phonix("Bi2Te3"):
    print(m.mp_id, m.space_group, m.kappa, m.Lambda0)

bcm.compare("mp-1265", 300, bcm.film_in_plane(100e-9))   # MgO
```

<p align="center"><img src="docs/figures/phonix.png" alt="Left: estimated against fitted Lambda_0. Right: error of the closed form against the full spectrum" width="850"></p>

These come from an automated high-throughput calculation with a different code, and can differ a lot from the almaBTE values: Λ₀ of GaP is 762 nm there and 214 nm here. The two sets are kept apart. [`docs/phonix.md`](docs/phonix.md) has the comparison, the selection and the accuracy. If you use these data, please cite M. Ohnishi et al., npj Comput. Mater. **12**, 150 (2026).

## Figures

### Films against measurements and other calculations

Without any adjusted parameter, the closed form is within 9% of all 11 Si membranes measured by [Cuffe et al.](https://arxiv.org/abs/1408.6747), from 15 to 1518 nm. Against the [calculated films](https://arxiv.org/abs/2501.15736) of 5 to 50 nm, it is too high for AlN and GaN, where the full-spectrum method should be used. [`docs/validation.md`](docs/validation.md) has the numbers.

<p align="center"><img src="docs/figures/validation.png" alt="Closed form against measured Si membranes and against calculated GaAs, Si and GaN films" width="900"></p>

### Validation against the BTE

Porous Si, GaAs and InAs (OpenBTE):
<p align="center"><img src="Validation/kappa.png" alt="BCM against BTE for porous Si, GaAs and InAs" width="500"></p>

Porous GeSn, AlGaAs and InGaP (OpenBTE):
<p align="center"><img src="Validation/kappa_predic_alloys.png" alt="BCM against BTE for porous alloys" width="500"></p>

Thin films of AlAs, GaN and Ge, 10 nm to 10 µm thick, 300 to 800 K (recalculated):
<p align="center"><img src="docs/figures/films_recalculated.png" alt="Closed form against the exact isotropic film solution, in-plane and cross-plane" width="850"></p>

The film points were recalculated in January 2027 from the bulk MFP curves in this repository, with the exact solution of the BTE for a film with isotropic MFPs (reference 3, Eq. 5). They are not the published almaBTE film results. Those plots, and how the two calculations differ, are in [`Validation/`](Validation/README.md).

### Phonon band-pass filtering in porous alloys

Mass disorder in an alloy scatters high-frequency phonons, and pores scatter phonons with long MFPs. Together they suppress heat flow across the spectrum. In Al<sub>0.8</sub>In<sub>0.2</sub>As with porosity 0.25 and periodicity 100 nm at 500 K, the conductivity is about 97% below that of bulk AlAs.

| | Bulk | Porosity 0.25, L = 100 nm |
|---|---|---|
| AlAs, 500 K | <img src="Bandpass/Fig-00-bulk-AlAs-500K-L-100nm.png" alt="Mode MFPs in bulk AlAs" width="400"> | <img src="Bandpass/Fig-01-NP-AlAs-500K-L-100nm-025.png" alt="Mode MFPs in porous AlAs" width="400"> |
| Al<sub>0.8</sub>In<sub>0.2</sub>As, 500 K | <img src="Bandpass/Fig-02-bulk-Al08In02As-500K-L-100nm.png" alt="Mode MFPs in bulk Al0.8In0.2As" width="400"> | <img src="Bandpass/Fig-03-NP-Al08In02As-500K-L-100nm-025.png" alt="Mode MFPs in porous Al0.8In0.2As" width="400"> |

### Bulk conductivity and phonon lifetimes

Group III–V:
<p align="center"><img src="Bulk-Thermal-Conductivity/Picture1.png" alt="Bulk conductivity and phonon lifetimes, group III-V" width="850"></p>

Group IV:
<p align="center"><img src="Bulk-Thermal-Conductivity/Picture2.png" alt="Bulk conductivity and phonon lifetimes, group IV" width="850"></p>

Lifetimes for each material are in [`Phonon-Lifetime/`](Phonon-Lifetime).

### Characteristic MFP of alloys

[AlGaAs](Characteristic-MFP/AlGaAs.png) · [AlGaN](Characteristic-MFP/AlGaN.png) · [AlInAs](Characteristic-MFP/AlInAs.png) · [GeSn](Characteristic-MFP/GeSn.png) · [InGaP](Characteristic-MFP/InGaP.png) · [SiGe](Characteristic-MFP/SiGe.png) · [SiSn](Characteristic-MFP/SiSn.png)

## References

1. S. A. Hosseini, S. Khanniche, P. A. Greaney, G. Romano. *Universal effective medium theory to predict the thermal conductivity in nanostructured materials.* Int. J. Heat Mass Transf. **183**, 122040 (2022). [arXiv:2105.10613](https://arxiv.org/abs/2105.10613). Derives the BCM and gives Tables I–III.
2. S. A. Hosseini, S. Khanniche, G. J. Snyder, S. Huberman, P. A. Greaney, G. Romano. *Mode- and space-resolved thermal transport of alloy nanostructures.* Int. J. Heat Mass Transf. **195**, 123191 (2022). [arXiv:2203.13279](https://arxiv.org/abs/2203.13279). Extends it to porous alloys.
3. S. A. Hosseini, A. Greaney, G. Romano. *Reduced-order model to predict thermal conductivity of dimensionally confined materials.* Appl. Phys. Lett. **122**, 262202 (2023). [doi:10.1063/5.0149792](https://doi.org/10.1063/5.0149792). Covers films, porous films and wires.

The bulk data were computed with [almaBTE](https://arxiv.org/abs/1704.04142). If you use this repository, please cite the paper that matches your use; [`CITATION.cff`](CITATION.cff) has the details. To cite the software itself, use [doi:10.5281/zenodo.25702007](https://doi.org/10.5281/zenodo.25702007), which always leads to the latest version.

## License

[MIT](LICENSE), for the code and the data. The Phonix tables are derived from [phonon_e3nn](https://github.com/phonix-db/phonon_e3nn), under [its own MIT license](src/bcm/data/PHONIX_LICENSE.txt).
