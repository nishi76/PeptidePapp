# PeptidePapp (development)

- `run_app.R`: Yes/No question and a Browse dialog for the pooling plan (Cancel skips it), file-type filters in the dialogs on Windows, and 1/y and 1/y^2 in the weighting menu.
- By-compound workbook: first sheet "Method" (extraction, standards, LC-MS/MS, data processing), second sheet "Calibration & PRM" (curve summary and PRM evidence table), then one sheet per compound.
- Raw export: an injection or acquisition date/time column is read when present. The LC-MS analysis start and end appear on the Method sheet and in the report.
* Calibration weighting can now use the measured response as well as the nominal amount: `weighting` accepts `1/y` and
  `1/y2` (Chromeleon 1/Response and 1/Response^2) beside `1/x` and `1/x2`. The amount forms also accept the Chromeleon
  names `1/A`, `1/A2`, `1/Amount` and `1/Amount2`. Response weights use the observed response of each standard.

# PeptidePapp 1.0.0 (2026-12-10)

## New: pooled samples
* `run_pooling.R` and `run_pooling()` plan a pooled run from the protocol workbook: peptides are split into two
  calibration mixes by +4 precursor m/z (`assign_mixes()`, optional 15.995 Da oxidation split), one pool is planned per
  mix and plate row (`plan_pools()`), and `write_pool_worksheet()` writes the bench worksheet, pool summary,
  calibrator preparation, mix assignment, conflicts and a results template.
* `run_pipeline(pool_plan =)`, `run_app.R --pool-plan=` and the settings key `pool_plan` read the plan
  (`read_pool_plan()`). Injections named after a pool are mapped back to the source well of each peptide in the
  pool, and the plan's back-calculation factor (pre-dilution x pooling factor / calibrator dilution) replaces
  `dil_apical` / `dil_basal` for those wells, so the apical pre-dilution is never applied twice.
* Peaks of a peptide in a pool it was not placed in are kept as crosstalk (`pool_crosstalk.csv`, Pooling sheet).
* New outputs for pooled runs: Pooling sheet in the summary workbook, `pooled_wells.csv`, the pool and factor in
  the compound sheet comments and the formatted results, a Pooled samples section in the Word report, and the
  well-equivalent LLOQ (curve LLOQ x factor). Papp upper bounds for BLQ basal wells use the well-equivalent LLOQ.
* New run checks: pool plan given but no pool injected, pools without an injection, pooled peptide without a
  block in the raw file, plan pre-dilution different from the settings.
* `backfill_pool_results()` fills well-level results from a pool results table outside the main pipeline.
* New `pool_*` settings in `inst/extdata/settings.yml`. Steps after extraction are left out of the factor and stay
  configurable.

## Other
* Per-compound sheets show the dilution factor actually applied to each well.
* Unit tests for the pooling code (`tests/testthat`).

# PeptidePapp 0.1.0

* First version: Chromeleon peak table and protocol workbook in; calibration, quantification, Papp on area and
  concentration basis, compound and summary workbooks, formatted results, Word report, optional PRM evidence.

## TK concentration-time analysis (branch tk)
- run_tk() and run_tk.R: Chromeleon raw data plus LIMS manifest give a sponsor-layout concentration workbook (Concentration, Method, Information, Summary), time statistics, NCA, calibration, sample detail and plots. Raw peak area, one curve per calibrator set with interpolation by injection order, DIL tags and per-subject dilution overrides, blank-based LLOQ check.
