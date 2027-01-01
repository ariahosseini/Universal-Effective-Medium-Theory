"""Figure and tables for docs/validation.md.

    python scripts/plot_validation.py
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import bcm

NM = 1e-9
INK, MUTED, GRID, BLUE, ORANGE = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"
DOCS = Path(__file__).resolve().parents[1] / "docs"
GEOMETRY = {"film in-plane": bcm.film_in_plane, "film cross-plane": bcm.film_cross_plane,
            "grains": bcm.grains}


def film(x, p):
    """In-plane film of thickness x MFPs, surfaces of specularity p (Fuchs-Sondheimer)."""
    t = np.linspace(1e-6, 1, 4001)
    decay = np.exp(-np.minimum(x / t, 700))
    return 1 - 1.5 * (1 - p) / x * np.trapezoid((t - t**3) * (1 - decay) / (1 - p * decay), t)


def grating(mfp, period):
    x = 2 * np.pi * mfp / period
    return np.where(x < 1e-3, 1 - 0.6 * x**2, 3 / x**2 * (1 - np.arctan(x) / x))


def percentiles(name, error):
    print(f"{name:42s}", *(f"{100 * p:+.0f}%" for p in np.percentile(error, [2.5, 50, 97.5])))


def read():
    with open(DOCS / "validation_data.csv", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    rows = []
    for r in read():
        length, reference = float(r["length_nm"]), float(r["kappa_over_bulk"])
        both = bcm.compare(r["material"], 300, GEOMETRY[r["geometry"]](length * NM))
        rows.append([*r.values(), *(f"{b.ratio:.3f}" for b in both),
                     *(f"{100 * (b.ratio / reference - 1):.0f}" for b in both)])
    header = ["source", "kind", "material", "geometry", "length_nm", "kappa_over_bulk",
              "closed_form", "full_spectrum", "closed_form_error_percent",
              "full_spectrum_error_percent"]
    with open(DOCS / "validation_results.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerows([header, *rows])
    for source, geometry in sorted({(r[0], r[3]) for r in rows}):
        for material in sorted({r[2] for r in rows if (r[0], r[3]) == (source, geometry)}):
            print(source, geometry, material, "closed form, full spectrum (%):",
                  [(r[4], r[8], r[9]) for r in rows if (r[0], r[3], r[2]) == (source, geometry, material)])

    # New geometries: closed form against the spectrum integral with the exact S.
    good = [m for m in bcm.phonix_materials() if m.kappa > 10]
    lam = np.array([m.Lambda0 for m in good])
    curves = [bcm.phonix_curve(m.mp_id) for m in good]
    mfp = curves[0][0]
    centres = np.r_[mfp[0], np.sqrt(mfp[1:] * mfp[:-1])]
    weights = np.diff([alpha for _, alpha in curves], prepend=0, axis=1)
    print(len(good), "compounds: 2.5, 50 and 97.5 percentiles")
    for period in (1e-6, 3e-6, 10e-6, 50e-6):
        exact = weights @ grating(centres, period)
        percentiles(f"grating, {period * 1e6:g} um",
                    bcm.xi(lam / bcm.transient_grating(period).L_c) / exact - 1)
    for p in (0, 0.25, 0.5, 0.75):
        for L in (30 * NM, 100 * NM, 1000 * NM):
            exact = weights @ np.array([film(L / c, p) for c in centres])
            percentiles(f"film, p = {p}, {L / NM:g} nm",
                        bcm.xi(lam / bcm.film_in_plane(L, p).L_c) / exact - 1)
    figure()


def figure():
    data = read()
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4), layout="constrained")
    membranes = [r for r in data if r["source"] == "Cuffe 2015"]
    d = np.geomspace(10, 3000, 80)
    runs = [bcm.compare("Si", 300, bcm.film_in_plane(x * NM)) for x in d]
    axes[0].plot(d, [c.ratio for c, _ in runs], color=BLUE, lw=2, label="closed form")
    axes[0].plot(d, [s.ratio for _, s in runs], color=BLUE, lw=2, ls=(0, (4, 2)),
                 label="full spectrum")
    axes[0].plot([float(r["length_nm"]) for r in membranes],
                 [float(r["kappa_over_bulk"]) for r in membranes], "o", color=INK, ms=8,
                 mec="white", mew=1.5, label="measured (Cuffe 2015)")
    axes[0].set(xscale="log", ylim=(0, 1), xlabel="Thickness (nm)")
    axes[0].set_title("Si membranes, heat along the film", loc="left", fontsize=11)
    for ax, geometry, title, top in ((axes[1], "film in-plane", "Along the film", 0.6),
                                     (axes[2], "film cross-plane", "Across the film", 0.3)):
        L = np.linspace(5, 50, 60)
        for material, color in (("GaAs", BLUE), ("Si", ORANGE), ("GaN", "#00b894")):
            ax.plot(L, [bcm.kappa_eff(material, 300, GEOMETRY[geometry](x * NM)).ratio for x in L],
                    color=color, lw=2, label=material)
            points = [r for r in data if r["source"] == "Xie 2025"
                      and (r["geometry"], r["material"]) == (geometry, material)]
            ax.plot([float(r["length_nm"]) for r in points],
                    [float(r["kappa_over_bulk"]) for r in points], "o", color=color, ms=8,
                    mec="white", mew=1.5)
        ax.plot([], [], "o", color=MUTED, ms=8, mec="white", label="calculated (Xie 2025)")
        ax.plot([], [], color=MUTED, lw=2, label="closed form")
        ax.set(xlim=(0, 52), ylim=(0, top), xlabel="Thickness (nm)")
        ax.set_title(title, loc="left", fontsize=11)
    axes[0].set_ylabel(r"$\kappa_{\rm eff}\,/\,\kappa_{\rm bulk}$")
    for ax in axes:
        ax.grid(color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=0, which="both")
        ax.legend(frameon=False, fontsize=10)
    out = DOCS / "figures" / "validation.png"
    fig.savefig(out, dpi=200)
    print(out)


if __name__ == "__main__":
    main()
