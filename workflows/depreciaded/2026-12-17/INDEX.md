# Deprecated 2026-12-17

Moved here by the reproducibility pass (plan: "Make the whole workflow reproducible from the v3b products and deprecate unused scripts"). Each file keeps its path relative to the repo root, so `workflows/check/X.R` is now `workflows/depreciaded/2026-12-17/workflows/check/X.R`. Nothing was deleted; to restore a file, move it back to its old path.

How they were chosen: `workflows/revision_v3/repro/script_io_scan.csv` traces every script from the Manuscript and Supplement items in `repro/provenance.csv` back through the files it reads; scripts on no such path are listed below.

| Old path | Reason |
|---|---|
| `workflows/08_NEON_Figures.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/12_SourceProp_MagnitudeModels.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/12b_Model_FIGURES_RF.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/12c_GeneralizationTest.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/12d_Supp_MonthlyClassSeparability.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/13_Global_SpatialUpscalingRF.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/13alt_Global_SpatialUpscalingMonthly.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/14_Global_SpatialUpscalingFiguresRF.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/14alt_Global_SpatialUpscalingFigures.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/15_Supp_FluxJustification.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/16_Supp_GapfillUncertainty.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/17_Supp_BudgetUncertainty.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/19_Supp_NEONRepresentativeness.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/WorkFlow.R` | Random-forest source-probability upscaling and its figures/supplements (steps 08, 12-19, WorkFlow.R); the revised paper no longer uses this route. |
| `workflows/check/Compare_SourceProbability_Global_LOSO.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.ERA5.BlockedGapfillAudit.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.MonthSign_ERA5deep_test.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.MonthSign_LOSO_PermutationTest.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.MonthSign_LOSO_SitePredictors.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.MonthSign_WaterTable_LOSO.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.MonthSign_WaterTable_SiteTest.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.SourceProbability_LOSO_Audit.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.TotalFlux.GapfillSignBiasCheck.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.TotalFlux.GradientQualityAudit.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/NEON.TotalFlux.SignConventionAudit.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SNR_SE_test/analyze.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SNR_SE_test/nearzero.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SNR_SE_test/run_queue.sh` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SNR_SE_test/site_run.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SNR_SE_test/slice.py` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SourceProbability_Global_NEON_Support.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SourceProbability_MonthlyThreshold_BudgetSensitivity.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SourceProbability_NestedThreshold_LOSO.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SourceProbability_SupportedWeighted_LOSO.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/SourceProbability_ThresholdSensitivity.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/Summarize_NEON_ERA5_BlockAudit.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/Summarize_SourceProbability_Global_NEON_Support.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/check/flow.compare.CH4.old_new.R` | Diagnostic audit of the random-forest route or of the GF pipeline; no Manuscript or Supplement number uses its output. |
| `workflows/review_stage1/class_distribution/classfig.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/class_distribution/classfig2.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/daily/combined_designs.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/daily_models.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/ec_circ_null.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/ec_thinned.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/ec_to_gf.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/eval_combined.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/gf_within.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/global_coverage.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/monthly_from_daily.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/neon_daily2.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/obs_month_class.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/daily/run_all.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/ec_uplands/daily_loso.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/ec_uplands/loso_ec.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/ec_uplands/loso_ec_wtd.py` | Exploratory day/month classifiers and designs (thinned EC, circular null, combined designs, LOSO) not reported in the revised paper; outputs read by no kept script. |
| `workflows/review_stage1/fig3_soilsink_benchmarks/bench.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/figures_final/scripts/fig1_style.py` | Superseded by workflows/revision_v3/figures/ (fig1.py, fig2.py, fig3.R). |
| `workflows/review_stage1/figures_final/scripts/fig2_style.py` | Superseded by workflows/revision_v3/figures/ (fig1.py, fig2.py, fig3.R). |
| `workflows/review_stage1/figures_final/scripts/fig3_total.R` | Superseded by workflows/revision_v3/figures/ (fig1.py, fig2.py, fig3.R). |
| `workflows/review_stage1/memo_baseline/departure_stats.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/memo_baseline/departure_stats2.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/onestep/onestep.py` | Earlier upscaling routes, superseded (review_stage1 README). |
| `workflows/review_stage1/site_drivers/ec_deep_sm_device.py` | Superseded by ec_deep_sm_device2.py (same request, batched). |
| `workflows/review_stage1/soilsink_matrix/fig_total.py` | Earlier departure/class summaries and figures superseded by revision_v3 (01_departure_tables, figures/fig4.py) and edf_top20.py. |
| `workflows/review_stage1/upscaling_path/ch4_ccc.py` | Earlier upscaling routes, superseded (review_stage1 README). |
| `workflows/review_stage1/upscaling_path/val_compare.py` | Earlier upscaling routes, superseded (review_stage1 README). |
| `functions/stage1_three_class.R` | Helper shared only by the moved random-forest scripts (12, 12c, 12d, 13). |
| `workflows/01_NEON_FilterQC.R` | Pre-v3b CO2/H2O/CH4 filter; WorkFlow.R had it inside `if (FALSE)` since Oct 2026. Step 01 for CH4 is `03_NEON_EnsembleNoEC.R`. |
| `workflows/20_Supp_NEON_SiteMetadata_MODIS_Inundation_Table.R` | Site table for the random-forest models (0.5° WAD2M); Supplementary Note 7 and Table 6 use the 0.25° WAD2M values from `review_stage1/site_drivers/`. No kept script reads its output. |
| `bouchet/run_ch4_band.sh`, `bouchet/run_ch4_class3.sh`, `bouchet/run_ch4_unc.sh` | One-off Bouchet reruns of subsets of steps 05–19 for the random-forest route. |
| `bouchet/run_ch4_v3b.R`, `run_ch4_v3b.sh`, `submit_ch4_v3b.sh`, `run_ch4_step.R`, `run_ch4_downstream.sh` | Replaced by `workflows/stageA/run_stageA.R` with `bouchet/submit_stageA.sh` and `bouchet/stageA_job.sh` (same steps 01–07, one config, output to a new folder). |
| `workflows/Validation/Workflow_Validation.R` | Replaced by `run_stageA.R --part validation` (same steps V01–V07; no Google Drive login or upload). |
| `workflows/Validation/VAL_CounterGradientFilter.R` | Exploratory counter-gradient filter, marked "not part of the main validation pipeline" in Workflow_Validation.R. |
| `functions/` aggregate.averages.R, calc.mbr.R, calc_Q10.R, calc_diel_ch4.R, dry_sink_analogs.R, gapfill_block_audit.R, interp.flux.R, load_validation_pairs.R | Sourced by no kept script (only by moved ones, or by none). `functions/calc_CCC_SHP.R` stays. |

Restored 2026-12-17: `workflows/09_NEON_FLUXNETComparison.R` was moved here by mistake and is back in `workflows/`; it writes `METHANE/OUTPUT/process_model_upland_CH4_uptake_values.csv` (the MeMo class values, input MEMO_VALUES) that the paper's code reads. It is step 09 of `workflows/stageA/run_stageA.R`.
