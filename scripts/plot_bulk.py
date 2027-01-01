"""Kn.png, and Lambda_0 and kappa_bulk of the seven alloys against composition.

    python scripts/plot_bulk.py

Every point is a value of bcm.bulk_properties. The compositions are those of the
tables, x = 0, 0.1, ... 1, and nothing is interpolated.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bcm

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
TEMPERATURES = {200: "#9ec5f0", 300: "#5b9fe6", 500: "#1f6bc2", 800: "#0c356a"}
# Material name, panel title, material at x = 0, material at x = 1.
SYSTEMS = [
    ("Al{}Ga{}As", "Al$_x$Ga$_{1-x}$As", "GaAs", "AlAs"),
    ("Al{}Ga{}N", "Al$_x$Ga$_{1-x}$N", "GaN", "AlN"),
    ("Al{}In{}As", "Al$_x$In$_{1-x}$As", "InAs", "AlAs"),
    ("Ga{}In{}P", "Ga$_x$In$_{1-x}$P", "InP", "GaP"),
    ("Ge{}Sn{}", "Ge$_x$Sn$_{1-x}$", "Sn", "Ge"),
    ("Si{}Ge{}", "Si$_x$Ge$_{1-x}$", "Ge", "Si"),
    ("Si{}Sn{}", "Si$_x$Sn$_{1-x}$", "Sn", "Si"),
]

plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})


def style(ax):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0, which="both")


def correction_term():
    """IJHMT 2022a, the closed form Xi(Kn)."""
    Kn = np.logspace(-3, 3, 400)
    fig, ax = plt.subplots(figsize=(6.5, 4.2), layout="constrained")
    ax.plot(Kn, bcm.xi(Kn), color="#257de0", lw=2)
    ax.plot(1, 0.5, "o", color="#257de0", ms=8, mec="white", mew=1.5)
    ax.annotate(r"$\Xi(1) = 1/2$", (1, 0.5), (12, 6), textcoords="offset points")
    ax.text(1.3e-3, 0.9, "diffusive", color=MUTED)
    ax.text(8e2, 0.07, "ballistic", color=MUTED, ha="right")
    ax.set(xscale="log", xlim=(1e-3, 1e3), ylim=(0, 1),
           xlabel=r"Knudsen number, Kn = $\Lambda_0\,/\,L_c$",
           ylabel=r"Ballistic correction term, $\Xi$(Kn)")
    style(ax)
    ax.tick_params(pad=7)
    fig.savefig(ROOT / "Kn.png", dpi=200)


def alloys(value, ylabel, ylim, yticks, out):
    """Seven panels on one log scale. value maps BulkProperties to the plotted number."""
    fig, axes = plt.subplots(2, 4, figsize=(12, 6), sharey=True, layout="constrained")
    for ax, (name, title, zero, one) in zip(axes.flat, SYSTEMS):
        x = np.arange(1, 10) / 10
        names = [name.format(f"{a:.1f}", f"{1 - a:.1f}") for a in x]
        for T, color in TEMPERATURES.items():
            dots = {"marker": "o", "ms": 6, "mec": "white", "mew": 0.8, "color": color}
            ax.plot(x, [value(bcm.bulk_properties(m, T)) for m in names], lw=1.5, **dots)
            ends = [value(bcm.bulk_properties(m, T)) for m in (zero, one)]
            ax.plot([0, 1], ends, ls="none", clip_on=False, **dots)
        ax.set(yscale="log", ylim=ylim, xlim=(-0.05, 1.05))
        ax.set_xticks([0, 0.5, 1], [f"0\n{zero}", "0.5", f"1\n{one}"])
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_yticks(yticks, [f"{y:g}" for y in yticks])
        style(ax)
        ax.tick_params(labelleft=True)
    key = axes.flat[-1]
    key.axis("off")
    for T, color in TEMPERATURES.items():
        key.plot([], [], "o-", color=color, ms=6, mec="white", mew=0.8, lw=1.5, label=f"{T} K")
    key.legend(frameon=False, loc="center left", fontsize=11)
    fig.supxlabel("Composition x", fontsize=11)
    fig.supylabel(ylabel, fontsize=11)
    fig.savefig(ROOT / "docs" / "figures" / out, dpi=200)


if __name__ == "__main__":
    correction_term()
    alloys(lambda b: b.Lambda0 * 1e9, r"Characteristic MFP $\Lambda_0$ (nm)", (30, 3000),
           (30, 100, 300, 1000, 3000), "alloys_lambda0.png")
    alloys(lambda b: b.kappa, r"Bulk conductivity $\kappa_{\rm bulk}$ (W m$^{-1}$ K$^{-1}$)",
           (1, 1000), (1, 10, 100, 1000), "alloys_kappa.png")
