"""Closed form and full spectrum side by side for a few structures at 300 K."""

import bcm

nm = 1e-9
cases = [
    ("Si", bcm.circular_wire(100 * nm)),
    ("GaAs", bcm.film_cross_plane(200 * nm)),
    ("Si0.8Ge0.2", bcm.aligned_pores("circle", 0.25, 100 * nm)),
    ("Si", bcm.combine(bcm.film_in_plane(500 * nm), bcm.aligned_pores("square", 0.25, 200 * nm))),
]

for material, geometry in cases:
    print(f"{material}, {geometry.label}")
    for r in bcm.compare(material, 300, geometry):
        print(f"  {r.method:13s}  kappa = {r.kappa:7.3f} W/(m K)   kappa/kappa_bulk = {r.ratio:.3f}")
