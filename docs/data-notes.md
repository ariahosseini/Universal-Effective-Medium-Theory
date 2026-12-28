# Notes on the data

How the tables in [`src/bcm/data`](../src/bcm/data) were made, and what to know when using them.

## Bulk data

- **Λ₀** is the parameter of the logistic fit, by unweighted least squares on the normalized cumulative curve over its 500 log-spaced points. `bulk_from_raw_curves.csv` also lists the MFP at which each raw curve reaches half of κ_bulk, as `median_mfp_nm`. The model uses Λ₀.
- **κ_bulk** has two sources. `published_tables2_3_bulk.csv` holds full-BTE conductivities for elements and binaries. `bulk_from_raw_curves.csv` holds the last value of each raw curve, and also covers the alloys. The two can differ by up to 20%, so use one source throughout a comparison.
- **q-mesh** is in the name of each raw file and in the `q_mesh` column: 24×24×24 for AlGaAs, AlGaN and AlInAs, 40×40×40 for Si, Ge and Sn, and 30×30×30 for the rest.
- **InGaP and InP:** raw curves are included for InP at 800 K only. Their other values come from `bulk_recovered_from_history.csv`, tables restored from this repository's history. The full-spectrum method needs a raw curve, so it is not available for them.

## Geometry

- The pore table is used at its tabulated porosities, without interpolation.
- Square wires use L_c = 1.15 L.

## Names

- The folders `GaAlAs` and `GaAlN` hold AlₓGa₁₋ₓAs and AlₓGa₁₋ₓN, and `InAlAs` holds AlₓIn₁₋ₓAs. The package uses the names in the file names, such as `Al0.2Ga0.8As`.
