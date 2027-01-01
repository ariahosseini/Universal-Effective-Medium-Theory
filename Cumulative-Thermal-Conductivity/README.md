# Cumulative thermal conductivity

Raw almaBTE output (`.kappacumul_MFP`) with a plot of each curve. Do not edit the raw files; derived tables are built from them by [`scripts/build_tables.py`](../scripts/build_tables.py).

**File names:** `Si_40_40_40_1,0,0_300K.kappacumul_MFP` is Si on a 40×40×40 q-mesh, along [100], at 300 K.

**Format:** comma-separated, one header line, then 500 log-spaced rows.

| Column | Quantity | Unit |
|---|---|---|
| 1 | Mean free path | m |
| 2 | Cumulative conductivity | W/(m K) |
| 3 | Cumulative conductivity / bulk conductivity | – |

**Plots:** red is the almaBTE curve and blue is the logistic fit with its Λ₀.

InGaP has plots only, and InP has one raw curve (800 K) with a plot at 300 K.
