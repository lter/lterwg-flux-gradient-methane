# Stage A: NEON gradient-flux CH4 products and validation towers (R)

Stage A turns the v3b NEON gradient-flux files into the CH4 products that stages B and C read
(`METHANE/SITE_DATA_FILTERED_Final_RSHP_ENSEMBLE_TotalFlux.Rdata`, `METHANE/OUTPUT/*`), and processes the
three validation towers (SE-Sto, SE-Svb, US-Uaf; Supplementary Note 3, Supp. Figs 4–7, Tables 2–5).
It takes several hours and about 160 GB of memory, so it runs on Bouchet. It has not been rerun since
the paper's products were made (Nov 2026); the scripts are unchanged apart from paths, the removal of the Google Drive login and upload (now only when `upload.drive` is TRUE), and argument handling in the validation storage step (see the end of this file).

## Run

On Bouchet, from the FluxGradient project folder:

    bash runtime_v3b/lterwg-flux-gradient-methane/bouchet/submit_stageA.sh

This writes to a new folder, `METHANE_stageA_rerun_<date>/`, never to the production `METHANE/`.
Choose another with `LOCALDIR_CH4=... bash .../submit_stageA.sh`. Progress: `<output>/logs_stageA/STATUS.txt`.

Anywhere else (one R session, all steps in order):

    Rscript workflows/stageA/run_stageA.R [--part neon|validation] [--from 05] [--only 06] [--list]

Optional steps: `--soil` runs 00 (NEON soil-moisture download; needs `NEON_TOKEN` in your `.Renviron`);
without it, `Soildata_YearMon.Rdata` is copied from the production folder. `--downloads` runs 10 and 11
(ERA5-Land and MODIS/WAD2M grids; need CDS and Earthdata credentials in `~/.cdsapirc` and `~/.netrc`).

## Configuration

`config_stageA.R` holds every path and method setting; each path can be overridden by an environment
variable (`LOCALDIR_FLUXGRADIENT`, `LOCALDIR_CH4`, `PRODUCTION_CH4`, `LOCALDIR_VAL`, `DIRREPO_EVAL`, `DIRREPO_FG`).
Two sibling repositories must sit next to this one: `lterwg-flux-gradient-eval` (filter and CCC
functions) and `lterwg-flux-gradient` (validation storage flux, step V02a).

## Steps

| Step | Script | Makes |
|---|---|---|
| 01 | `03_NEON_EnsembleNoEC.R` | CH4 filter and despike (per site, then combined) |
| 02 | `02_NEON_SensorHeightPairs.R` | CH4 height pairs = CO2 reliable pairs |
| 03 | `03_NEON_EnsembleGapfill.R` | CH4 ensemble flux |
| 04 | `04_NEON_TotalFlux.R` | + storage = total flux |
| 00 | `00_NEON_UpdateSoilMoisture.R` | (optional) NEON soil moisture |
| 05 | `05_NEON_FluxAnalysis.R` | 30-min, daily and annual products |
| 06 | `06_NEON_ERA5Gapfill.R` | ERA5-Land random-forest gap fill (Open-Meteo, cached) |
| 06c | `06c_NEON_SubsampleUncertainty.R` | subsampling uncertainty, site classes |
| 05b | `05_NEON_FluxAnalysis.R` | 05 again, with the 06c classes |
| 06b | `06b_NEON_DataCoverageFlags.R` | coverage flags |
| 07 | `07_NEON_SiteMap.R` | Fig. 6; `Val_canopy.csv` for V02 |
| 09 | `09_NEON_FLUXNETComparison.R` | MeMo class values (`OUTPUT/process_model_upland_CH4_uptake_values.csv`), read by stages B and C; needs the SMUD folder (`LOCALDIR_SMUD`) |
| V01–V07 | `Validation/` | validation towers; V07 draws Supp. Figs 4–7 |

The no-prior gap-fill check in Supplementary Note 2 is `bouchet/run_gapfill_noprior.sh` (step 06 in a sandbox).

## Sibling repositories (checked 2026-12-17)

`lterwg-flux-gradient-eval` (last commit 1ffb4dd, 2026-11-30) supplies `calc.filter_FG.R`,
`calc.SITELIST_FORMATTING.R`, `calc.One2One.CCC_testing.R` and `calc.diel.R`; `lterwg-flux-gradient`
(3b05a0b, 2026-11-30) supplies `workflows/Validation/flow.validation.storage.R`,
`VAL_StorageFlux_SinglePoint.R` and `functions/eddy4R.stor.local.R`. All parse.
`flow.validation.storage.R` was changed (uncommitted) to read `LOCALDIR_VAL` instead of `/Volumes/...`, and to
use command-line arguments only when it is run directly, because when `run_stageA.R` sources it, it would
otherwise take the runner's arguments (`--part validation`) as its data folders.
