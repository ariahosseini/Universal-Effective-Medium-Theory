"""Figure and accuracy tables for docs/phonix.md.

    python scripts/plot_phonix.py
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter

import bcm

INK, MUTED, GRID, BLUE, ORANGE = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"
DOCS = Path(__file__).resolve().parents[1] / "docs"
PERCENTILES = [2.5, 25, 50, 75, 97.5]
# Same crystal structure in both sources, with the repository's nitrides taken as wurtzite.
SHARED = {"AlAs": "mp-2172", "AlN": "mp-661", "GaAs": "mp-2534", "GaN": "mp-804",
          "GaP": "mp-2490", "Si": "mp-149"}
# almaBTE crystals: (primitive cell volume in A^3, atoms), from textbook lattice constants in A.
CELLS = {m: (a**3 / 4, 2) for m, a in {"Si": 5.431, "Ge": 5.658, "Sn": 6.489, "GaAs": 5.653,
                                       "AlAs": 5.661, "InAs": 6.058, "GaP": 5.451,
                                       "InP": 5.869}.items()}
CELLS |= {m: (a**2 * c * 3**0.5 / 2, 4) for m, (a, c) in {"GaN": (3.189, 5.185),
                                                       "AlN": (3.112, 4.982)}.items()}


def write(name, header, rows):
    with open(DOCS / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print(name, header, *rows, sep="\n")


materials = bcm.phonix_materials()
Lambda0 = np.array([m.Lambda0 for m in materials])
kappa = np.array([m.kappa for m in materials])
ratio = np.array([m.Lambda0_over_estimate for m in materials])
resolved = np.array([m.below_1nm < 0.5 for m in materials])
curves = [bcm.phonix_curve(m.mp_id) for m in materials]

rows = []
for L_c in (10e-9, 100e-9, 1e-6):
    spectrum = np.array([bcm.xi_spectrum(mfp, alpha, L_c) for mfp, alpha in curves])
    for label, use in (("all", kappa > 0), ("kappa > 10", kappa > 10)):
        for method, lam in (("fitted", Lambda0), ("estimated", Lambda0 / ratio)):
            use_ = use if method == "fitted" else use & resolved
            error = 100 * (bcm.xi(lam[use_] / L_c) / spectrum[use_] - 1)
            rows.append([f"{L_c * 1e9:g}", label, method, use_.sum(),
                         *(f"{p:.0f}" for p in np.percentile(error, PERCENTILES))])
write("phonix_closed_form_error.csv",
      ["L_c_nm", "compounds", "Lambda0", "count", *(f"error_percentile_{p}" for p in PERCENTILES)],
      rows)

rows = []
for name, mp_id in SHARED.items():
    a, b = bcm.bulk_properties(name, 300), bcm.phonix_material(mp_id)
    L_c = 100e-9
    rows.append([name, mp_id, f"{a.Lambda0 * 1e9:.0f}", f"{b.Lambda0 * 1e9:.0f}", f"{a.kappa:.0f}",
                 f"{b.kappa:.0f}", f"{bcm.xi(a.Lambda0 / L_c):.2f}", f"{bcm.xi(b.Lambda0 / L_c):.2f}"])
write("phonix_shared_crystals.csv",
      ["material", "mp_id", "Lambda0_nm_almaBTE", "Lambda0_nm_Phonix", "kappa_almaBTE",
       "kappa_Phonix", "Xi_100nm_almaBTE", "Xi_100nm_Phonix"], rows)

alma = {m: (bcm.lambda0_estimate(bcm.bulk_properties(m, 300).kappa, V * 1e-30, n),
            bcm.bulk_properties(m, 300).Lambda0) for m, (V, n) in CELLS.items()}
factor = np.exp(np.abs(np.log(ratio[resolved])))
print("estimate, resolved compounds:", resolved.sum(), "median", np.median(ratio[resolved]),
      "factor 50/90/95%", np.percentile(factor, [50, 90, 95]), ">8:", (factor > 8).sum())
print("almaBTE crystals, fitted / estimated:", {m: round(b / a, 2) for m, (a, b) in alma.items()})

plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": GRID})
fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.6), layout="constrained")
lim = (1, 1e4)
line = np.array(lim)
blues = LinearSegmentedColormap.from_list("blues", ["#cfe1f8", BLUE, "#0d3a73"])
bins = left.hexbin((Lambda0 / ratio)[resolved] * 1e9, Lambda0[resolved] * 1e9, xscale="log",
                   yscale="log", gridsize=45, extent=(0, 4, 0, 4), mincnt=1, bins="log", cmap=blues,
                   linewidths=0.2)
left.plot(line, line, color=INK, lw=1.5)
for f in (1 / 3, 3):
    left.plot(line, f * line, color=MUTED, lw=1.2, ls=(0, (4, 3)))
left.plot(*(1e9 * np.array(list(alma.values())).T), "o", color=ORANGE, ms=8, mec="white", mew=1.5,
          label="almaBTE crystals, not used in the rule")
left.set(xlim=lim, ylim=lim, xlabel=r"Estimated $\Lambda_0$ (nm)", ylabel=r"Fitted $\Lambda_0$ (nm)")
left.set_title("Estimate from κ and the unit cell, 300 K", loc="left", fontsize=11)
left.annotate("dashed: factor of 3", (1.5e3, 2.5), color=MUTED, fontsize=10, ha="center")
left.legend(frameon=False, loc="upper left", fontsize=10, handletextpad=0.2)
bar = fig.colorbar(bins, ax=left, pad=0.01, aspect=30)
bar.set_label("Phonix compounds per cell", color=INK)
bar.ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
bar.outline.set_visible(False)

L = np.logspace(1, 4, 40) * 1e-9
use = np.flatnonzero(kappa > 10)
error = np.array([100 * (bcm.xi(Lambda0[i] / L) / bcm.xi_spectrum(*curves[i], L) - 1) for i in use])
p = np.percentile(error, PERCENTILES, axis=0)
right.fill_between(L * 1e9, p[0], p[4], color="#cfe1f8", lw=0, label="95% of compounds")
right.fill_between(L * 1e9, p[1], p[3], color="#7fb0ec", lw=0, label="middle half")
right.plot(L * 1e9, p[2], color="#0d3a73", lw=2, label="median")
right.axhline(0, color=MUTED, lw=1.2, ls=(0, (6, 4)))
right.set(xscale="log", xlim=(10, 1e4), xlabel=r"Geometric length $L_c$ (nm)",
          ylabel="Relative to the full spectrum (%)")
right.set_title(f"Closed form, {len(use)} compounds with κ > 10", loc="left",
                fontsize=11)
right.legend(frameon=False)
for ax in (left, right):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0, which="both")
out = DOCS / "figures" / "phonix.png"
fig.savefig(out, dpi=200)
print(out)
