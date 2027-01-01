# Bulk conductivity and phonon lifetimes

## Bulk conductivity of the alloys

<p align="center"><img src="../docs/figures/alloys_kappa.png" alt="Bulk conductivity of seven alloys against composition, at 200, 300, 500 and 800 K" width="900"></p>

This figure was redrawn in January 2027 from the tables in [`src/bcm/data`](../src/bcm/data). To rebuild it: `python scripts/plot_bulk.py`. All points are the repository values, `kappa_source="repo"`.

## Original figures, with lifetimes

Upper rows: conductivity at 300 K (red) and 800 K (blue). Here the pure materials at x = 0 and 1 have the full-BTE values of Table III, which are up to 20% higher than in the figure above.

Lower rows: phonon lifetimes. The numbers behind them are not in this repository, so they can't be redrawn. Two legend labels in the first figure were corrected in January 2027; the plotted points are unchanged.

Group III–V:
<p align="center"><img src="Picture1.png" alt="Bulk conductivity and phonon lifetimes, group III-V" width="850"></p>

Group IV:
<p align="center"><img src="Picture2.png" alt="Bulk conductivity and phonon lifetimes, group IV" width="850"></p>

Lifetimes for each material are in [`Phonon-Lifetime/`](../Phonon-Lifetime/README.md).
