# Universal Effective Medium Theory

[![PyPI](https://img.shields.io/pypi/v/ballistic-correction-model)](https://pypi.org/project/ballistic-correction-model/) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702007.svg)](https://doi.org/10.5281/zenodo.25702007) [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/ariahosseini/Universal-Effective-Medium-Theory/blob/main/examples/tutorial.ipynb)

Data and code for the **Ballistic Correction Model (BCM)**, a closed-form estimate of lattice thermal conductivity in nanostructured dielectrics: porous materials, thin films and nanowires.

At the nanoscale, phonons with long mean free paths (MFPs) stop diffusing, and Fourier's law overestimates heat flow. The Boltzmann transport equation (BTE) captures this but is expensive to solve. The BCM keeps the full spread of phonon MFPs, unlike gray models, and reduces the problem to one Knudsen number.

- [Quick start](#quick-start)
- [Theory](#theory)
- [Geometry parameters](#geometry-parameters)
- [Bulk properties](#bulk-properties)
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

**New here?** The [tutorial notebook](examples/tutorial.ipynb) goes from a bulk material to the conductivity of a film, a wire and a porous structure. [Open it in Colab](https://colab.research.google.com/github/ariahosseini/Universal-Effective-Medium-Theory/blob/main/examples/tutorial.ipynb) to run it in the browser, with nothing to install.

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
| Aligned pores, periodicity L | `aligned_pores(shape, porosity, L)` | [table](#pore-geometry) × L | [table](#pore-geometry) |
| Dense polycrystal, grain size D ¹ | `grains(D)` | 0.86 D | 1 |
| Transient thermal grating ¹ | `transient_grating(period)` | 0.28 × period | 1 |
| Several at once | `combine(a, b)` | $1/L_c = \sum 1/L_i$ | that of the pores |

¹ Not in the BCM papers. [`docs/validation.md`](docs/validation.md) has the sources and limits. The grain value was fitted to Si.

### Pore geometry

Aligned pores of periodicity L, with heat flowing along x (reference 1, Table I):

<table>
<tr><th rowspan="2">Porosity</th><th colspan="2">Circle</th><th colspan="2">Square</th><th colspan="2">Triangle</th><th colspan="2">Rectangle, l<sub>x</sub> = 2l<sub>y</sub></th><th colspan="2">Rectangle, l<sub>y</sub> = 2l<sub>x</sub></th><th colspan="2">Rhombus</th></tr>
<tr><th>L<sub>c</sub>/L</th><th>S(0)</th><th>L<sub>c</sub>/L</th><th>S(0)</th><th>L<sub>c</sub>/L</th><th>S(0)</th><th>L<sub>c</sub>/L</th><th>S(0)</th><th>L<sub>c</sub>/L</th><th>S(0)</th><th>L<sub>c</sub>/L</th><th>S(0)</th></tr>
<tr><td>0.05</td><td>3.92</td><td>0.90</td><td>3.22</td><td>0.90</td><td>2.74</td><td>0.90</td><td>3.26</td><td>0.92</td><td>3.00</td><td>0.85</td><td>3.48</td><td>0.90</td></tr>
<tr><td>0.10</td><td>2.64</td><td>0.83</td><td>2.38</td><td>0.80</td><td>2.04</td><td>0.77</td><td>2.34</td><td>0.84</td><td>2.08</td><td>0.73</td><td>2.54</td><td>0.80</td></tr>
<tr><td>0.15</td><td>2.24</td><td>0.74</td><td>1.86</td><td>0.73</td><td>1.56</td><td>0.69</td><td>1.80</td><td>0.80</td><td>1.68</td><td>0.62</td><td>2.22</td><td>0.70</td></tr>
<tr><td>0.20</td><td>2.02</td><td>0.66</td><td>1.54</td><td>0.66</td><td>1.66</td><td>0.54</td><td>1.62</td><td>0.72</td><td>1.46</td><td>0.51</td><td>1.74</td><td>0.64</td></tr>
<tr><td>0.25</td><td>1.82</td><td>0.59</td><td>1.58</td><td>0.56</td><td>1.14</td><td>0.51</td><td>1.48</td><td>0.67</td><td>1.32</td><td>0.41</td><td>1.60</td><td>0.56</td></tr>
<tr><td>0.30</td><td>1.54</td><td>0.54</td><td>1.36</td><td>0.51</td><td>1.04</td><td>0.42</td><td>1.34</td><td>0.63</td><td>1.10</td><td>0.33</td><td>1.36</td><td>0.49</td></tr>
<tr><td>0.35</td><td>1.46</td><td>0.48</td><td>1.18</td><td>0.46</td><td>0.90</td><td>0.33</td><td>1.16</td><td>0.59</td><td>1.02</td><td>0.24</td><td>1.22</td><td>0.42</td></tr>
<tr><td>0.40</td><td>1.40</td><td>0.42</td><td>1.08</td><td>0.41</td><td>0.76</td><td>0.24</td><td>0.98</td><td>0.57</td><td>0.88</td><td>0.17</td><td>1.04</td><td>0.36</td></tr>
<tr><td>0.45</td><td>1.26</td><td>0.37</td><td>1.02</td><td>0.36</td><td>–</td><td>–</td><td>0.84</td><td>0.54</td><td>0.68</td><td>0.09</td><td>1.00</td><td>0.26</td></tr>
<tr><td>0.50</td><td>1.18</td><td>0.32</td><td>0.94</td><td>0.31</td><td>–</td><td>–</td><td>0.78</td><td>0.50</td><td>–</td><td>–</td><td>–</td><td>–</td></tr>
</table>

The package accepts only these porosities and does not interpolate. The same values are in [`published_table1_pores.csv`](src/bcm/data/published_table1_pores.csv).

## Bulk properties

Elements and binaries. The package has the same Λ₀ with more digits, and the seven alloys in steps of 0.1.

**Characteristic MFP Λ₀, in µm** (reference 1, Table II):

| T (K) | AlAs | AlN | GaAs | GaN | GaP | Ge | InAs | InP | Si | Sn |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 0.41 | 0.43 | 0.31 | 0.46 | 0.35 | 0.53 | 0.47 | 1.35 | 1.33 | 0.26 |
| 300 | 0.24 | 0.16 | 0.18 | 0.25 | 0.21 | 0.30 | 0.29 | 0.80 | 0.49 | 0.18 |
| 400 | 0.17 | 0.10 | 0.13 | 0.18 | 0.16 | 0.21 | 0.21 | 0.58 | 0.29 | 0.13 |
| 500 | 0.13 | 0.07 | 0.10 | 0.15 | 0.13 | 0.16 | 0.17 | 0.45 | 0.21 | 0.11 |
| 600 | 0.11 | 0.05 | 0.08 | 0.13 | 0.10 | 0.13 | 0.14 | 0.37 | 0.17 | 0.09 |
| 700 | 0.09 | 0.04 | 0.07 | 0.11 | 0.09 | 0.11 | 0.12 | 0.32 | 0.14 | 0.08 |
| 800 | 0.08 | 0.04 | 0.06 | 0.10 | 0.08 | 0.10 | 0.10 | 0.28 | 0.12 | 0.07 |

**Bulk conductivity κ<sub>bulk</sub>, in W/(m K)**, from the full BTE (reference 1, Table III):

| T (K) | AlAs | AlN | GaAs | GaN | GaP | Ge | InAs | InP | Si | Sn |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 127 | 594 | 71 | 359 | 122 | 90 | 44 | 126 | 287 | 28 |
| 300 | 81 | 302 | 45 | 250 | 82 | 60 | 28 | 81 | 165 | 19 |
| 400 | 60 | 203 | 34 | 197 | 62 | 45 | 21 | 60 | 118 | 14 |
| 500 | 48 | 155 | 27 | 165 | 50 | 37 | 17 | 48 | 93 | 12 |
| 600 | 40 | 126 | 22 | 142 | 42 | 31 | 14 | 40 | 76 | 10 |
| 700 | 34 | 106 | 19 | 126 | 36 | 27 | 12 | 34 | 65 | 8 |
| 800 | 30 | 92 | 17 | 113 | 32 | 24 | 10 | 30 | 57 | 7 |

By default the package takes κ<sub>bulk</sub> from the raw almaBTE curves instead. The values above are up to 20% higher; pass `kappa_source="table3"` to use them.

**Λ₀ of the alloys:**

<p align="center"><img src="docs/figures/alloys_lambda0.png" alt="Lambda_0 of seven alloys against composition, at 200, 300, 500 and 800 K" width="900"></p>

The points at x = 0 and 1 are the pure materials. At 300 K, alloying raises Λ₀ well above both of them in SiGe, and brings it below both in AlInAs. The conductivities are plotted in [`Bulk-Thermal-Conductivity/`](Bulk-Thermal-Conductivity/README.md).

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
python scripts/plot_bulk.py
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

Porous materials: the model is compared with OpenBTE simulations of Si, GaAs and InAs, and of the alloys GeSn, AlGaAs and InGaP, in [`Validation/`](Validation/README.md#porous-materials-openbte).

Thin films of AlAs, GaN and Ge, 10 nm to 10 µm thick, 300 to 800 K (recalculated):
<p align="center"><img src="docs/figures/films_recalculated.png" alt="Closed form against the exact isotropic film solution, in-plane and cross-plane" width="850"></p>

The film points were recalculated in January 2027 from the bulk MFP curves in this repository, with the exact solution of the BTE for a film with isotropic MFPs (reference 3, Eq. 5). They are not the published almaBTE film results. Those plots, and how the two calculations differ, are in [`Validation/`](Validation/README.md).

### More figures

- [Phonon band-pass filtering in porous alloys](Bandpass/README.md)
- [Bulk conductivity of the alloys, and phonon lifetimes](Bulk-Thermal-Conductivity/README.md)
- [Λ₀ of the alloys, original plots with a finer composition step](Characteristic-MFP/README.md)

## References

1. S. A. Hosseini, S. Khanniche, P. A. Greaney, G. Romano. *Universal effective medium theory to predict the thermal conductivity in nanostructured materials.* Int. J. Heat Mass Transf. **183**, 122040 (2022). [arXiv:2105.10613](https://arxiv.org/abs/2105.10613). Derives the BCM and gives Tables I–III.
2. S. A. Hosseini, S. Khanniche, G. J. Snyder, S. Huberman, P. A. Greaney, G. Romano. *Mode- and space-resolved thermal transport of alloy nanostructures.* Int. J. Heat Mass Transf. **195**, 123191 (2022). [arXiv:2203.13279](https://arxiv.org/abs/2203.13279). Extends it to porous alloys.
3. S. A. Hosseini, A. Greaney, G. Romano. *Reduced-order model to predict thermal conductivity of dimensionally confined materials.* Appl. Phys. Lett. **122**, 262202 (2023). [doi:10.1063/5.0149792](https://doi.org/10.1063/5.0149792). Covers films, porous films and wires.

The bulk data were computed with [almaBTE](https://arxiv.org/abs/1704.04142). If you use this repository, please cite the paper that matches your use; [`CITATION.cff`](CITATION.cff) has the details. To cite the software itself, use [doi:10.5281/zenodo.25702007](https://doi.org/10.5281/zenodo.25702007), which always leads to the latest version.

## License

[MIT](LICENSE), for the code and the data. The Phonix tables are derived from [phonon_e3nn](https://github.com/phonix-db/phonon_e3nn), under [its own MIT license](src/bcm/data/PHONIX_LICENSE.txt).
