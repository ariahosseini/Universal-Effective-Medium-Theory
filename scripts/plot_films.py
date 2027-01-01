"""Closed form against the exact isotropic film solution, for AlAs, GaN and Ge.

    python scripts/plot_films.py

A new calculation from the raw bulk curves of this repository. It is not the
almaBTE film calculation published in APL 2023, Fig. 2(a)-(b), which kept the
direction of each phonon MFP (Eq. 4 there). Here the MFPs are isotropic (Eq. 5).
"""

import csv
from pathlib import Path

import numpy as np
from scipy.special import expn

import bcm

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
DOCS = Path(__file__).resolve().parents[1] / "docs"
MATERIALS = {"AlAs": "#257de0", "GaN": "#f47230", "Ge": "#00b894"}
TEMPERATURES = range(300, 900, 100)
THICKNESSES = np.logspace(-8, -5, 13)  # m


def suppression_in_plane(x):
    """Exact S of a film along which heat flows, x = MFP / thickness. APL 2023, Eq. (5)."""
    x = np.asarray(x, dtype=float)
    return 1 - 0.375 * x * (1 - 4 * (expn(3, 1 / x) - expn(5, 1 / x)))


def suppression_cross_plane(x):
    """Exact S of a film across which heat flows, x = MFP / thickness. APL 2023, Eq. (5)."""
    x = np.asarray(x, dtype=float)
    small = x < 1e-2  # the closed expression loses digits there
    k = np.where(small, 1.0, x)
    exact = 3 / (8 * k**3) * (2 * k * (k - 1) + np.log1p(2 * k))
    return np.where(small, 1 - 1.5 * x + 2.4 * x**2 - 4 * x**3, exact)


FILMS = {"in-plane": (suppression_in_plane, bcm.film_in_plane),
         "cross-plane": (suppression_cross_plane, bcm.film_cross_plane)}


def exact_ratio(material, T, geometry, L):
    """kappa_film / kappa_bulk: the raw spectrum integrated with the exact S."""
    c = bcm.load_curve(material, T)
    # The same discretization as bcm.xi_spectrum.
    centres = np.r_[c.mfp[0], np.sqrt(c.mfp[1:] * c.mfp[:-1])]
    return float(np.diff(c.alpha, prepend=0) @ FILMS[geometry][0](centres / L))


def results():
    """Rows of (geometry, material, T, L in nm, exact, closed form)."""
    return [(g, m, T, L * 1e9, exact_ratio(m, T, g, L), bcm.kappa_eff(m, T, film(L)).ratio)
            for g, (_, film) in FILMS.items() for m in MATERIALS
            for T in TEMPERATURES for L in THICKNESSES]


def figure(rows):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.2), layout="constrained")
    titles = {"in-plane": "Heat along the film", "cross-plane": "Heat across the film"}
    for ax, (geometry, title) in zip(axes, titles.items()):
        ax.plot([0, 1], [0, 1], color=MUTED, lw=1.5, ls=(0, (6, 4)), zorder=1)
        for material, color in MATERIALS.items():
            x, y = zip(*(r[4:] for r in rows if r[:2] == (geometry, material)))
            ax.plot(x, y, "o", color=color, ms=6, mec="white", mew=0.8, label=material)
        ax.set(xlim=(0, 1), ylim=(0, 1), aspect="equal",
               xlabel=r"Exact isotropic film, $\kappa_{\rm film}\,/\,\kappa_{\rm bulk}$")
        ax.set_title(title, loc="left", fontsize=11)
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=0)
        ax.legend(frameon=False, loc="upper left")
    axes[0].set_ylabel(r"Closed form, $\kappa_{\rm film}\,/\,\kappa_{\rm bulk}$")
    fig.suptitle("Recalculated from bulk MFP curves, not the published almaBTE film results",
                 fontsize=11, color=MUTED)
    out = DOCS / "figures" / "films_recalculated.png"
    fig.savefig(out, dpi=200)
    print(out)


def main():
    rows = results()
    with open(DOCS / "films_recalculated.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["geometry", "material", "T_K", "thickness_nm", "exact_isotropic",
                    "closed_form", "closed_form_error_percent"])
        for g, m, T, L, exact, closed in rows:
            w.writerow([g, m, T, f"{L:.1f}", f"{exact:.4f}", f"{closed:.4f}",
                        f"{100 * (closed / exact - 1):.1f}"])
    for g in FILMS:
        for m in MATERIALS:
            for low, high in ((0, 99), (99, 999), (999, 1e5)):
                e = [100 * (r[5] / r[4] - 1) for r in rows if r[:2] == (g, m) and low < r[3] <= high]
                print(f"{g} {m} {low}-{high:g} nm: {min(e):+.0f} to {max(e):+.0f}%")
    figure(rows)


if __name__ == "__main__":
    main()
