# SMUD unit check (20 Nov 2026)

Compared `/Volumes/MaloneLab/Research/SMUD/Studies_and_Fluxes_cleaned.xlsx` (lab copy, Jun 2026)
with the published SMUD release (github.com/jiaw324/CH4_uptake_Database, `Studies and Fluxes.xlsx`),
matched on Paper_number + Study_number.

- Published `Annual` = µg CH4-C m-2 h-1, uptake positive (ESSD 18, 6783, 2026; per-paper conversions
  in `Studies and Fluxes-unit.xlsx` apply 12/16 only to CH4-mass units).
- Lab cleaned `Annual` = published × (−0.018) for all 1,143 matched rows (constant ratio).
- Correct conversion to mg C m-2 d-1 (emission positive) = published × (−0.024).
- So the lab copy applied the CH4→C factor (0.75) a second time: its values are 25% too small in
  magnitude, and they are neither mg C nor mg CH4 m-2 d-1.
- Check: Groffman & Pouyat 2009 rural forest, reported 1.68 mg CH4 m-2 d-1 uptake → published 52.5
  µg CH4-C m-2 h-1 → −1.26 mg C m-2 d-1. Lab copy has −0.945 (= −1.26 × 0.75).
- The lab METADATA dictionary label "mg CH4 m-2 d-1" is also wrong.

Fix applied for Fig. 3: SMUD `Annual` (lab copy) / 0.75. Affects 09_NEON_FLUXNETComparison.R
(and the published Aug/Oct versions of the figure), and `soil_sink_SMUD` in memo/sites_memo.csv
(not used in the current departure analysis, which uses MeMo).
