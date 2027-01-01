# Ballistic Correction Model

The **Ballistic Correction Model (BCM)** is a closed-form estimate of lattice thermal conductivity in nanostructured dielectrics: porous materials, thin films and nanowires.

    kappa_eff = kappa_bulk * S(0) * Xi(Kn)
    Xi(Kn)    = [1 + Kn (ln Kn - 1)] / (Kn - 1)^2,    Kn = Lambda_0 / L_c

Lambda_0 is the characteristic phonon mean free path of the bulk material, L_c is a length set by the geometry, and S(0) is the diffusive (Fourier) reduction, which is 1 for films and wires without pores.

## Install

```bash
pip install ballistic-correction-model
```

The import name is `bcm`:

```python
import bcm

nm = 1e-9
pores = bcm.aligned_pores("circle", porosity=0.25, L=100 * nm)

for r in bcm.compare("Si0.8Ge0.2", 300, pores):
    print(r.method, round(r.kappa, 2), "W/(m K)")
# closed form 1.27 W/(m K)
# full spectrum 1.56 W/(m K)
```

Lengths are in metres, temperatures in K and conductivities in W/(m K).

The [tutorial notebook](https://colab.research.google.com/github/ariahosseini/Universal-Effective-Medium-Theory/blob/main/examples/tutorial.ipynb) runs in the browser, with nothing to install.

## What is included

- The closed form, and a direct integral over the bulk mean-free-path spectrum to check it against.
- Geometry parameters for films with diffuse or partly specular surfaces, circular and square wires, grains, transient gratings, and six shapes of aligned pores.
- `bcm.lambda0_crystal`, which gives Lambda_0 of a pure crystal at other temperatures from its value at one temperature.
- Bulk data at 200–800 K for AlAs, AlN, GaAs, GaN, GaP, Ge, InAs, InP, Si and Sn, and for the alloys AlGaAs, AlGaN, AlInAs, GeSn, InGaP, SiGe and SiSn.
- Lambda_0, conductivity and the mean-free-path spectrum of 6,490 more crystals at 300 K, from the [Phonix database](https://arxiv.org/abs/2504.21245). Look them up with `bcm.find_phonix("Bi2Te3")`.
- `bcm.lambda0_estimate`, a rough Lambda_0 of a crystal from its conductivity and unit cell.
- 442 raw almaBTE curves, used by the full-spectrum method. There are none for InGaP, and only one for InP, at 800 K.

The closed form is within 10% of the full-spectrum integral at L_c of about 1 µm and above. For alloys at tens of nanometres it can be low by half or more, so use `method="full spectrum"` there.

This package is an independent implementation of the model, added in December 2026. The [repository](https://github.com/ariahosseini/Universal-Effective-Medium-Theory) has the theory, the validation figures and notes on the data.

## References

1. S. A. Hosseini, S. Khanniche, P. A. Greaney, G. Romano. Int. J. Heat Mass Transf. **183**, 122040 (2022). [arXiv:2105.10613](https://arxiv.org/abs/2105.10613)
2. S. A. Hosseini, S. Khanniche, G. J. Snyder, S. Huberman, P. A. Greaney, G. Romano. Int. J. Heat Mass Transf. **195**, 123191 (2022). [arXiv:2203.13279](https://arxiv.org/abs/2203.13279)
3. S. A. Hosseini, A. Greaney, G. Romano. Appl. Phys. Lett. **122**, 262202 (2023). [doi:10.1063/5.0149792](https://doi.org/10.1063/5.0149792)
