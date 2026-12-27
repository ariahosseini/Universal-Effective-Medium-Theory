# Notes on the data

Known gaps and inconsistencies. Where two values disagree, both are kept and labelled.

## Bulk data

- **Table III and the raw curves differ.** Table III of paper 1 comes from the full BTE (confirmed by the author, December 2026). It is above the end of the raw curve for every material: 1–4% for AlAs and Si, 2–11% for most others, 15–20% for AlN and 18–19% for GaP. [`published_vs_raw.csv`](published_vs_raw.csv) lists every pair. The raw curves are probably relaxation-time values, but the files do not say.
- **Λ₀ is a fit parameter, not the true median MFP.** The papers call it the median. The median of the raw curve is between 0.68 and 1.96 times Λ₀. For Si at 300 K the fit gives 491 nm and the median is 349 nm. Both are in `bulk_from_raw_curves.csv`. The model needs Λ₀.
- **How Λ₀ was fitted.** Unweighted least squares on the normalized cumulative curve, over its 500 log-spaced points. This reproduces the deleted tables to within 0.02%.
- **InGaP has no raw curves here, and InP has only 800 K.** Their other values come from the deleted tables and cannot be checked against raw data. The full-spectrum method is not available for them.
- **The deleted `GaAlN_kappa.out` was malformed.** Its first two values in each row had no space between them. The script splits them after the fifth decimal, and the results match the raw curves.
- **The q-meshes differ.** The papers state 30×30×30. The raw files are labelled 24×24×24 for AlGaAs, AlGaN and AlInAs, 40×40×40 for Si, Ge and Sn, and 30×30×30 for the rest.
- **Si₀.₈Ge₀.₂ has two published Λ₀ values.** This repository gives 980 nm at 300 K and 635 nm at 500 K. Nanomaterials **11**, 2591 (2021) gives 620 nm without stating the temperature beside it. The package uses the repository values.

## Pore table (paper 1, Table I)

- L_c/L falls with porosity except in two places: triangle at 0.20 (1.66, after 1.56 at 0.15), and square at 0.25 (1.58, after 1.54 at 0.20). Both are kept as printed.

## Geometry

- The 2023 paper prints 1.15 L for square wires. Combining its two 2.33 L slabs gives 1.165 L. The package uses the printed value.

## Slips in the papers

- **Paper 1, section IV:** the text gives L = 50 nm for a fitted L_c of 182 nm. With L_c = 1.82 L this means L = 100 nm, as in the caption of Fig. 3.
- **Paper 1, Fig. 3 caption:** it says GaAs at 800 K, but the quoted Λ₀ = 183 nm is the 300 K value.
- **Paper 2, Fig. 4 caption:** it lists GeSn twice. One of them is SiGe.

## Names

- The folders `GaAlAs` and `GaAlN` hold AlₓGa₁₋ₓAs and AlₓGa₁₋ₓN, and `InAlAs` holds AlₓIn₁₋ₓAs. The package uses the names in the file names, such as `Al0.2Ga0.8As`.
