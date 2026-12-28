# Λ₀ at other temperatures

Λ₀ is a fit parameter, so each new temperature would normally need a new first-principles MFP spectrum. For pure crystals, kinetic theory gives a short cut from the value at one temperature:

```math
\Lambda_0(T) = \Lambda_0(T_{\rm ref})\,\frac{\kappa_{\rm bulk}(T)\,/\,C(T)}{\kappa_{\rm bulk}(T_{\rm ref})\,/\,C(T_{\rm ref})}
```

C is the Debye heat capacity. Only its ratio enters, so the Debye temperature is the one extra input.

```python
import bcm

bcm.lambda0_crystal("GaAs", 500)             # with the tabulated kappa at 500 K
bcm.lambda0_crystal("GaAs", 350, kappa=37)   # with your own kappa at 350 K (here a placeholder)
```

This rule is an addition of this repository and does not come from the papers it cites.

## Why it works

Kinetic theory gives κ = C v Λ / 3, where Λ is an average MFP. Well above the temperature of peak conductivity, three-phonon scattering dominates and its rates grow roughly in proportion to T. All MFPs then shrink by about the same factor, and the shape of the MFP distribution stays the same. Λ₀ follows the average MFP, and the group velocity v cancels in the ratio.

The raw curves show this directly. With each MFP divided by the change in κ/C, the GaAs curves from 200 to 800 K fall on one line:

<p align="center"><img src="figures/lambda0_spectrum_shape.png" alt="Scaled cumulative conductivity of GaAs and Al0.5Ga0.5As at 200, 300, 500 and 800 K" width="850"></p>

## Accuracy

The rule starts from the fitted Λ₀ at 300 K and is compared with the fits at 200 K and 400–800 K, for ten elements and binaries:

<p align="center"><img src="figures/lambda0_crystals.png" alt="Lambda_0 from the rule and from the fits, ten crystals, 200 to 800 K" width="900"></p>

- **Λ₀** is within 8% typically (root mean square). The worst case is Si at 200 K, a factor of 1.31 too low. Without Si, the worst is a factor of 1.19.
- **κ_eff** from the closed form changes by at most 23% at L_c = 10 nm, 18% at 100 nm and 10% at 1 µm.
- **Debye temperatures** come from one published table where possible, and `src/bcm/data/debye_temperatures.csv` lists the sources. Moving them all up or down by 15% changes the typical error to 9% and the worst case to a factor of 1.32 or 1.37. Pass `theta=` to use another value.

Values for each crystal and temperature are in [`lambda0_crystal_rule.csv`](lambda0_crystal_rule.csv).

The rule needs a fitted Λ₀ at one temperature. It does not give Λ₀ from bulk constants alone.

## Alloys

`lambda0_crystal` does not accept alloys. Applied to the alloys here, with Debye temperatures averaged by composition, the same rule is off by a factor of 1.45 typically and 2.2 at worst.

This is expected. almaBTE describes an alloy as an averaged crystal, and adds scattering from the mass mismatch between the atoms. That scattering is elastic and its rate does not depend on temperature, while three-phonon scattering does. The balance between the two shifts with temperature, so the MFP distribution changes shape, as the right-hand panel above shows.

Mass mismatch is also an approximation for the alloy data themselves, since it leaves out the disorder in the bonds. [Arrigoni et al.](https://arxiv.org/abs/1712.02577) find that this matters little for SiGe (under 10% in κ for Si₀.₃Ge₀.₇) but overestimates κ for InGaAs.

## Sources

- Debye temperatures: C. Toher et al., Phys. Rev. B **90**, 174107 (2014), Tables I and III. The listed acoustic values are multiplied by n^(1/3), with n atoms per primitive cell.
- α-Sn: Debye fit to the heat capacity at 100 K listed in [arXiv:2003.00437](https://arxiv.org/abs/2003.00437), Table II.
- almaBTE: [arXiv:1704.04142](https://arxiv.org/abs/1704.04142).

To rebuild the figures and the table: `python scripts/plot_lambda0_temperature.py`
