"""Figures and table for docs/lambda0-temperature.md.

    python scripts/plot_lambda0_temperature.py
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bcm
from bcm.crystal import debye_heat_capacity, debye_temperature

DOCS = Path(__file__).resolve().parents[1] / "docs"
TEMPERATURES = [200, 300, 400, 500, 600, 700, 800]
CRYSTALS = ["Si", "Ge", "Sn", "GaN", "AlN", "AlAs", "GaAs", "InAs", "GaP", "InP"]
ALLOYS = {  # first and second element or binary, weighted by x and 1 - x
    "Al{}Ga{}As": ("AlAs", "GaAs"),
    "Al{}Ga{}N": ("AlN", "GaN"),
    "Al{}In{}As": ("AlAs", "InAs"),
    "Ga{}In{}P": ("GaP", "InP"),
    "Ge{}Sn{}": ("Ge", "Sn"),
    "Si{}Ge{}": ("Si", "Ge"),
    "Si{}Sn{}": ("Si", "Sn"),
}
INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
POINT, LINE = "#191919", "#257de0"

plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})


def style(ax):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0, which="both")


def summary(label, ratios):
    e = np.log(ratios)
    print(f"{label}: n = {len(e)}, typical factor {np.exp(np.sqrt(np.mean(e**2))):.3f}, "
          f"worst {np.exp(np.abs(e).max()):.3f}")


def scale(material, theta, T):
    """kappa(T) / C(T), relative to 300 K."""
    def s(t):
        return bcm.bulk_properties(material, t).kappa / debye_heat_capacity(t, theta)
    return s(T) / s(300)


def table():
    rows = []
    for m in CRYSTALS:
        for T in TEMPERATURES:
            fit = bcm.bulk_properties(m, T).Lambda0 * 1e9
            rule = bcm.lambda0_crystal(m, T) * 1e9
            rows.append([m, T, f"{fit:.2f}", f"{rule:.2f}", f"{rule / fit:.3f}"])
    with open(DOCS / "lambda0_crystal_rule.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["material", "T_K", "Lambda0_fit_nm", "Lambda0_rule_nm", "rule_over_fit"])
        w.writerows(rows)
    summary("crystals", [float(r[4]) for r in rows if r[1] != 300])

    ratios = []
    for name, (a, b) in ALLOYS.items():
        for x in np.arange(1, 10) / 10:
            m = name.format(f"{x:.1f}", f"{1 - x:.1f}")
            theta = x * debye_temperature(a) + (1 - x) * debye_temperature(b)
            L_ref = bcm.bulk_properties(m, 300).Lambda0
            ratios += [L_ref * scale(m, theta, T) / bcm.bulk_properties(m, T).Lambda0
                       for T in TEMPERATURES if T != 300]
    summary("same rule applied to alloys", ratios)

    for L_c in (10, 100, 1000):
        e = [bcm.xi(float(r[3]) / L_c) / bcm.xi(float(r[2]) / L_c) - 1 for r in rows]
        print(f"kappa_eff at L_c = {L_c} nm: within {100 * np.abs(e).max():.1f}%")


def crystals_figure():
    fig, axes = plt.subplots(2, 5, figsize=(12, 5.4), sharex=True, layout="constrained")
    for ax, m in zip(axes.flat, CRYSTALS):
        fit = [bcm.bulk_properties(m, T).Lambda0 * 1e9 for T in TEMPERATURES]
        rule = [bcm.lambda0_crystal(m, T) * 1e9 for T in TEMPERATURES]
        ax.plot(TEMPERATURES, rule, color=LINE, lw=2, label="rule, from the 300 K value")
        ax.plot(TEMPERATURES, fit, "o", color=POINT, ms=6, mec="white", mew=1,
                label="fit to the raw curve or recovered table")
        ax.set_title("α-Sn" if m == "Sn" else m, loc="left", fontsize=11)
        ax.set_ylim(0, 1.12 * max(fit + rule))
        ax.set_xticks([200, 400, 600, 800])
        style(ax)
    fig.supxlabel("Temperature (K)", fontsize=11)
    fig.supylabel(r"$\Lambda_0$ (nm)", fontsize=11)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper left", ncols=2,
               frameon=False)
    fig.savefig(DOCS / "figures" / "lambda0_crystals.png", dpi=200)


def shape_figure():
    mean = (debye_temperature("AlAs") + debye_temperature("GaAs")) / 2
    panels = [("GaAs", "GaAs: the curves collapse", debye_temperature("GaAs")),
              ("Al0.5Ga0.5As", "Al$_{0.5}$Ga$_{0.5}$As: they do not", mean)]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), sharey=True, layout="constrained")
    for ax, (m, title, theta) in zip(axes, panels):
        for T, color in zip((200, 300, 500, 800), ("#9ec5f0", "#5b9fe6", "#1f6bc2", "#0c356a")):
            c = bcm.load_curve(m, T)
            ax.plot(c.mfp * 1e9 / scale(m, theta, T), c.alpha, color=color, lw=2, label=f"{T} K")
        ax.set_xscale("log")
        ax.set_xlim(1, 1e5)
        ax.set_ylim(0, 1)
        ax.set_xlabel(r"$\Lambda$ divided by $\kappa/C$ relative to 300 K (nm)")
        ax.set_title(title, loc="left", fontsize=11)
        style(ax)
        ax.legend(frameon=False, loc="upper left")
    axes[0].set_ylabel(r"Cumulative conductivity $\alpha$")
    fig.savefig(DOCS / "figures" / "lambda0_spectrum_shape.png", dpi=200)


if __name__ == "__main__":
    table()
    crystals_figure()
    shape_figure()
