# Characteristic mean free path of alloys

<p align="center"><img src="../docs/figures/alloys_lambda0.png" alt="Lambda_0 of seven alloys against composition, at 200, 300, 500 and 800 K" width="900"></p>

This figure was redrawn in January 2027 from the tables in [`src/bcm/data`](../src/bcm/data), which also hold 400, 600 and 700 K. The compositions are x = 0, 0.1, … 1. To rebuild it: `python scripts/plot_bulk.py`.

## Original plots

[AlGaAs](AlGaAs.png) · [AlGaN](AlGaN.png) · [AlInAs](AlInAs.png) · [GeSn](GeSn.png) · [InGaP](InGaP.png) · [SiGe](SiGe.png) · [SiSn](SiSn.png)

They cover 300 to 800 K in steps of 0.05 in x. They are kept because the numbers at x = 0.05, 0.15, … 0.95 are not in this repository. Each panel has its own axis range, and some neighbouring tick labels are equal because they are rounded to two decimals.
