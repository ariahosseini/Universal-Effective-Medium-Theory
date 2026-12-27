"""Figure: closed form against the full-spectrum integral, both from this package.

    python scripts/plot_closed_form_vs_spectrum.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bcm

T = 300
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
MATERIALS = [
    ("GaAs", "GaAs", "#257de0"),
    ("Si", "Si", "#f47230"),
    ("Si0.8Ge0.2", "Si$_{0.8}$Ge$_{0.2}$", "#00b894"),
]

plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.4), layout="constrained")
L_c = np.logspace(-8, -5, 200)

for name, label, color in MATERIALS:
    curve = bcm.load_curve(name, T)
    spectrum = bcm.xi_spectrum(curve.mfp, curve.alpha, L_c)
    closed = bcm.xi(bcm.bulk_properties(name, T).Lambda0 / L_c)
    left.plot(L_c * 1e9, spectrum, color=color, lw=2, label=label)
    left.plot(L_c * 1e9, closed, color=color, lw=2, ls=(0, (4, 2)))
    right.plot(L_c * 1e9, 100 * (closed / spectrum - 1), color=color, lw=2, label=label)

left.plot([], [], color=MUTED, lw=2, label="full spectrum")
left.plot([], [], color=MUTED, lw=2, ls=(0, (4, 2)), label="closed form")
left.set(ylabel=r"$\kappa_{\rm eff}\,/\,[\kappa_{\rm bulk}\,S(0)]$", ylim=(0, 1))
left.set_title("Correction term", loc="left", fontsize=11)
right.axhline(0, color=MUTED, lw=1.5, ls=(0, (6, 4)), zorder=1)
right.set(ylabel="Relative to the full spectrum (%)")
right.set_title("Error of the closed form", loc="left", fontsize=11)
for ax in (left, right):
    ax.set_xscale("log")
    ax.set_xlim(10, 1e4)
    ax.set_xlabel(r"Geometric length $L_c$ (nm)")
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0, which="both")
    ax.legend(frameon=False)

out = Path(__file__).resolve().parents[1] / "docs" / "figures" / "closed_form_vs_spectrum.png"
fig.savefig(out, dpi=200)
print(out)
