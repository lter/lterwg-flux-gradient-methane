# Reproducibility report: Manuscript tab (merged v3), 2026-12-17

Source text: `manuscript_accepted_2026-12-17.md` (the Manuscript tab read with all suggestions accepted). Every number in it
(790 numeric tokens, `number_inventory_raw.csv`) was traced to the step that makes it. Clean run:
`METHANE_v3b_bouchet/revision_v3_repro/outputs_clean_20261217/` (`python run_all.py`, 98 s).

## Result

- 207 of 207 numbers in `06_check_numbers.py` and 28 of 28 in `06b_check_remaining_numbers.py` match the text.
- Against the Dec-16 outputs: 40 of 49 tables identical, 8 within 1e-6 (least-squares refit of the global terms in
  `17a`/`17`), and `global_departure_classes.csv`, which on Dec-16 had been written before the precipitation fix
  reached the global points; the rerun is the corrected version (it is not cited in the manuscript).
- Figures: Fig. 1 day table identical to the one behind the published figure (same days, share of source days and
  means at every site); Fig. 2 curves and site counts match the published total-flux figure by eye; Fig. 3 input identical;
  Figs 4, 5 and Supplementary Fig. 16 are new scripts, Fig. 4b-c and 5c redrawn to the new captions.

## Where each part of the Manuscript tab comes from

| Section | Numbers | Made by | Checked |
|---|---|---|---|
| Abstract, Results, Discussion | departures, tests, models, thought experiment | revision_v3 00-20 | 06, 06b |
| Fig. 1 caption and site-class shares | ICC 0.85, 201 site-years, class shares, no site always a source or sink | figures/fig_data.py | 06b |
| Fig. 2 | hour and month source shares | figures/fig_data.py, fig2.py | by eye ("morning dip" is qualitative) |
| Fig. 3 | tower, chamber and MeMo values | 14_fig3_long_mapfix.py, figures/fig3.R | 06 (chamber IQR, MeMo range) |
| Figs 4-5 captions | n = 71, rho = 0.45, n = 67, 2,520 site-months at 68 towers, 42% | 01, 03, 07, 09 | 06b |
| Supplementary Fig. 16 | offset sensitivity | 04_gf_offset.py, figures/sfig16.py | 06 |
| Introduction | 42 GF + 29 EC = 71 sites; other numbers are literature | site table | 06b (site counts) |
| Methods, new subsections | 98.6% balanced months, 17 sites ERA5-only, 65% tower soil moisture | 01, 09 | 06, 06b |
| Methods, older subsections | thresholds, instrument and model settings | design choices, not data | n/a |

## Not reproduced from the pinned inputs

These come from products made upstream of `revision_v3` and are not recomputed by `run_all.py`:
- GF and EC data coverage (1,345 GF site-months, median 38 per site, 30-38 sites a year; 1,097 EC site-months, median 59%)
  -- from `review_stage1/remaining_checks` (Supplementary Note 11). The same definitions applied to the pinned
  half-hours give 1,323 GF site-months (median 36) and 1,293 EC site-months, so these use a different product.
- Gap-fill shares (8.9% observed, 85.0% site-month-hour, ...) and the gap-fill sensitivity (same sign at all 42 GF sites,
  same class at 41; seven of ten sink sites flip in the pooled model) -- R workflow 06 / `review_stage1/review_gapfill`.
- Storage changing the sign of the site mean at four GF sites (raw observed means give five) and EC storage <= 0.25 --
  `review_stage1/ec_storage`, based on gap-filled site means.
- WAD2M inundation at tower cells (mean 0.023; TOOL 0.49, HARV 0.33, ...) -- R workflow 20_Supp.
- Soils (60 mineral, 11 organic-rich) -- `review_stage1/site_drivers`.
- Validation towers (monthly r = 0.85) -- `review_stage1/rerun_1124/val_pairs.py` (Supplementary Note 3).
- The NEON gradient-flux processing itself (R workflow 00-09 on Bouchet) and the MODIS LAI download (19).
