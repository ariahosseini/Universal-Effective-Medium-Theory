# Phonix compounds

`phonix_300K.csv` and `phonix_curves_300K.npz` in [`src/bcm/data`](../src/bcm/data) hold 6,490 compounds at 300 K. They come from Phonix, an open database of first-principles phonon calculations: M. Ohnishi et al., npj Comput. Mater. **12**, 150 (2026), [arXiv:2504.21245](https://arxiv.org/abs/2504.21245). The source is `DATA/data_all.csv` of [phonix-db/phonon_e3nn](https://github.com/phonix-db/phonon_e3nn), under the MIT license.

Nothing on this page comes from the BCM papers.

```python
import bcm

for m in bcm.find_phonix("SiC"):             # all polymorphs
    print(m.mp_id, m.space_group, m.kappa, m.Lambda0)

bcm.compare("mp-2534", 300, bcm.circular_wire(100e-9))   # GaAs wire, both methods
bcm.lambda0_estimate(kappa=40, cell_volume=45.2e-30, n_atoms=2)
```

<p align="center"><img src="figures/phonix.png" alt="Left: estimated against fitted Lambda_0. Right: error of the closed form against the full spectrum" width="850"></p>

## What is in the tables

- **Λ₀** is fitted to the normalized cumulative curve exactly as for the almaBTE data. The Phonix curves have 51 points from 1 nm to 100 µm. Refitting the almaBTE curves on those points changes Λ₀ by less than 1%.
- **κ** is the Peierls part, which is what the MFP spectrum describes. The coherence part is listed separately and the model does not include it. It matters for poor conductors.
- **below_1nm** is the share of κ carried below 1 nm, where the curves start. In 1,495 compounds it is over half, so Λ₀ is below the resolved range. The effect on κ_eff is small for L_c of 10 nm or more.
- **Lambda0_over_estimate** is the fitted Λ₀ divided by the estimate described below.

## Selection

The source has 7,341 rows for 6,641 compounds.

- 74 compounds were left out because every row has an error of 10% or more in the second- or third-order force constants.
- 77 were left out because repeated calculations differ by more than a factor of 1.5 in κ or Λ₀.
- Where repeats agree, the row with the strict relaxation is used.

**Some wrong entries remain.** In 40 compounds with a resolved Λ₀, the fit and the estimate differ by more than a factor of 8. SiI₄ (`mp-635441`), for example, is listed with a Λ₀ of 56 µm. Check `Lambda0_over_estimate` before relying on a single compound.

## Against the almaBTE data

Six crystals are in both sets, taking this repository's nitrides as wurtzite:

| | Λ₀ almaBTE (nm) | Λ₀ Phonix (nm) | κ almaBTE | κ Phonix | Ξ at L_c = 100 nm |
|---|---|---|---|---|---|
| AlAs | 236 | 429 | 81 | 92 | 0.36, 0.27 |
| AlN | 165 | 266 | 259 | 261 | 0.42, 0.34 |
| GaAs | 183 | 220 | 43 | 40 | 0.40, 0.37 |
| GaN | 254 | 351 | 231 | 208 | 0.35, 0.30 |
| GaP | 214 | 762 | 69 | 115 | 0.38, 0.20 |
| Si | 491 | 369 | 160 | 122 | 0.26, 0.29 |

Λ₀ differs by a factor of 1.2 to 1.8, and 3.6 for GaP. The package never mixes the two sets: a name such as `GaP` always means the almaBTE data, and `mp-2490` the Phonix data.

## Accuracy of the closed form

Closed form relative to the full-spectrum integral with the same S(Λ), for 95% of the compounds:

| L_c | All 6,490 | The 949 with κ > 10 W/(m K) |
|---|---|---|
| 10 nm | -15 to +24% | -38 to +66% |
| 100 nm | -4 to +9% | -8 to +15% |
| 1 µm | -4 to +4% | -6 to +5% |

Poor conductors have short MFPs, so for them 100 nm is already close to bulk. The right-hand column is the harder test. This is the error of fitting the spectrum with one parameter, not a comparison with a BTE solution.

## Estimating Λ₀

```math
\Lambda_0 \approx 0.020\;\kappa_{\rm bulk}\;v\,\sqrt{V}
```

Λ₀ is in nm, κ in W/(m K), V is the volume of the primitive cell in Å³ and v = V/n the volume per atom.

**Why this form.** Kinetic theory gives Λ = 3κ/(C·v_g), and near the classical limit the heat capacity per volume C is 3k_B/v, so Λ grows as κ v. Two effects are missing. With more atoms in the cell, more of the heat capacity sits in optical modes that carry little heat. And crystals with larger atoms tend to have slower phonons. Free fits to the data put these at about n^0.5 and v^0.4, close to the single factor √V = √(n v).

**How good it is.** For the 4,995 compounds with a resolved Λ₀, the estimate is within a factor of 1.4 for half of them, 2.6 for 90% and 3.2 for 95%. The constant is the median of these same compounds.

The ten almaBTE crystals were not used to set it. Their fitted Λ₀ is between 0.47 (AlN) and 2.9 (InP) times the estimate.

**What it does to κ_eff.** With the estimate in place of the fitted Λ₀, the closed form is within -17 to +37% of the full spectrum for 95% of these compounds at L_c = 100 nm, and -27 to +60% for those with κ > 10.

**Limits.** The rule is for crystals at 300 K. Use `lambda0_crystal` for the change with temperature. Alloys do not follow it, because mass disorder lowers κ and leaves the heat to phonons with long MFPs: for Si₀.₈Ge₀.₂ it is too low by a factor of about 40.

Full numbers are in [`phonix_closed_form_error.csv`](phonix_closed_form_error.csv) and [`phonix_shared_crystals.csv`](phonix_shared_crystals.csv). To rebuild the tables and the figure:

```bash
python scripts/build_phonix_tables.py path/to/data_all.csv
python scripts/plot_phonix.py
```
