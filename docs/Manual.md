---
title: "PeptidePapp User Manual"
subtitle: "Version 1.0.0"
author: "Nishikant Wase, PhD"
---

# 1. Purpose

PeptidePapp turns a Chromeleon peak table and a client protocol workbook into a complete apparent permeability (Papp) analysis for an apical to basal transwell assay. It maps each well to its peptide, builds a calibration curve per peptide, back-calculates the apical and basal wells, calculates Papp, runs quality checks, and writes a per-compound workbook, a summary workbook and a Word report. A second launcher, `run_tk.R`, analyses toxicokinetic (TK) plasma concentration-time data from a dosed study (section 12).

The assay design it assumes: 96-well format, one peptide per plate column, rows A to D apical (plate 1) and rows E to H basal (plate 2), apical well n paired with basal well n (A with E, B with F, C with G, D with H), standards prepared in mixes, one global internal standard.

# 2. Installation and starting

**Requirements.** R 4.1 or later, plus dplyr, tidyr, ggplot2, ggpubr, ggrepel, readxl, openxlsx, yaml, officer, flextable, scales and tibble. The Word report needs officer and flextable only; no Pandoc or rmarkdown is used.

**Three ways to run**

1. *run_app.R (recommended).* `source("run_app.R")` in R or RStudio with the working directory set to the package folder. The script sources every file in `R/`, asks for the two input files and the options, and runs the pipeline.
2. *Command line.* `Rscript run_app.R raw.txt protocol.xlsx [output_folder]`. No questions are asked.
3. *As an R package.* Install with `R CMD INSTALL PeptidePapp`, then

```r
library(PeptidePapp)
res <- run_pipeline("raw.txt", "protocol.xlsx", out_dir = "out",
                    response = "area", model = "bilinear", weighting = "1/x")
```

Any setting in section 5 can be passed this way. `res` holds every table (`res$papp$summary`, `res$curve_tbl`, `res$quant`, `res$checks`) for further work in R.

**Other launchers.** `run_pooling.R` plans pooled samples (section 11). `run_tk.R` analyses TK concentration-time data (section 12). Both source the files in `R/` in the same way as `run_app.R`.

# 3. Input files

## 3.1 Measured-compound file

A Chromeleon peak table in txt (tab-delimited), csv or xlsx. Each peptide is one block. A block starts at a cell that reads `Inj.` and has the columns Inj., Injection Name, Type, Level, Vial, Volume, RT, Expected RT, Quant Ion, Area, Amount, Theo. Amt, Concentration, RF, ISTD Amount, ISTD Area and Comment. A units row, a `MS Quantitation Peak` row and the peptide name row follow, then one row per injection. Blocks can be stacked, side by side, or on separate sheets.

Injection names decide the role of each row:

| Name | Role |
|---|---|
| `RB`, `MB`, `MB/IS` | reagent blank, matrix blank, zero (matrix with internal standard) |
| starts with `blank` or `CB` | blank |
| `Mix1_CAL 3`, type "Calibration Standard" | calibration standard (mix 1, level 3) |
| a Custom ID such as `1_3493269_0.33_Plate 1_1A` | assay well |
| ends in `_reinj` | re-injection of the same well |

Calibration standards must carry their nominal amount in `Theo. Amt`. A peptide uses the standards of the one mix that carries `Theo. Amt` for it.

A long table (one row per peptide and injection) is accepted as a fallback. It needs the columns `analyte`, `injection name`, `area` and `ISTD area`; `inj_no`, `type`, `level`, `theo` and `comment` are optional.

## 3.2 Protocol workbook

| Sheet (name matched after trimming spaces) | Used for |
|---|---|
| `Final Protocol` | Group, peptide name, number of samples, LSN, dose concentration and volume |
| `Plate Map` | Grids for plate 1 and plate 2 with labels such as `GG-427 (apical)`. The title gives the volume ("Plate 1 - 100uL apical"). |
| `Manifest Concentration` | Custom ID, plate and well of every sample |
| `Compound List for Quantitation` | Molecular weight and lot per peptide (optional) |

Plate 3 (stocks) is read but not analyzed.

## 3.3 Optional files

- `settings.yml` next to `run_app.R`: overrides the defaults (section 5). Pass another file with `run_pipeline(settings_file = ...)`.
- `excluded_points.csv` next to the raw file: switches off calibration standards for one peptide (section 8).
- `method_details.yml`: the LC, MS and extraction text of the report. The package ships the nanoflow Vanquish Neo and Exploris 240 version. Point `method_file` in the settings to your own copy. Any item left blank prints as TBD.

# 4. How the analysis works

## 4.1 Mapping

For each assay well the Custom ID is looked up in the manifest. The LSN identifies the peptide through `Final Protocol`. The plate map gives the side from its "(apical)" or "(basal)" label and a second check of the peptide. If the manifest has no row for a sample, the name is parsed as `group_LSN_time_Plate n_wellname`. Every disagreement is listed on the Notes sheet.

Each peptide block in the raw file contains every well of the plates. Only the wells that belong to that peptide are used for its results. The other wells serve the off-target background check.

## 4.2 Calibration

Per peptide, using the standards of its mix.

- **Response.** `ratio` is analyte area divided by internal standard area. `area` is the analyte peak area alone and does not use the internal standard.
- **Model.** `linear`, `quadratic`, `bilinear` or `auto`. Auto keeps the quadratic term when its p value is below 0.05 and at least 6 levels exist, and uses linear otherwise. Bilinear fits two straight segments with a breakpoint chosen from the standard levels (at least 3 levels per segment, at least 6 levels in total). The breakpoint minimizes the weighted residual sum of squares.
- **Weighting.** `none`, `1/x`, `1/x2`, `1/y` or `1/y2`. The x forms weight by the nominal amount, as Chromeleon does with 1/Amount and 1/Amount² (1/A, 1/A2 also work). The y forms weight by the measured response of each standard, as Chromeleon does with 1/Response and 1/Response² (1/R, 1/R2 also work).
- **Acceptance.** A standard passes when its back-calculated amount is within `tol_std` of nominal (`tol_lloq` at the lowest level). Failing standards are dropped one at a time, worst first, while at least `min_levels` levels and `min_frac` of the standards remain. A curve passes when it keeps at least `min_levels` levels and `min_frac` of its standards, both end levels pass, and the %CV between replicate standards of each level is within `tol_cv`. Curves with fewer than `thin_levels` levels are flagged THIN_CURVE.
- **Quadratic inverse prediction** picks the root nearest to the linear estimate. For the bilinear model the segment is chosen from the response at the breakpoint.

Standards switched off by the analyst never enter the fit and do not count in the 75% rule.

## 4.3 Quantification and flags

Each well is back-calculated with its peptide's curve and multiplied by its dilution factor (apical 100, basal 1).

| Flag | Meaning |
|---|---|
| OK | inside the curve range |
| BLQ | below the lowest standard |
| ALOQ | above the highest standard |
| OUT_OF_CURVE | response cannot be inverted (quadratic or bilinear) |
| NOT_FOUND | no response (no peak or no internal standard) |
| NO_CURVE | the peptide has no usable curve |
| CURVE_FAIL | added when the curve failed acceptance |
| THIN_CURVE | added when the curve has fewer than `thin_levels` levels |

Wells with a flag that matches `drop_flags` (default BLQ, NO_CURVE, OUT_OF_CURVE, NOT_FOUND) stay out of Papp. ALOQ and CURVE_FAIL values are kept and marked.

A well injected twice (`_reinj`) is averaged over the injections that have a response.

## 4.4 Papp

With R the dilution-corrected response, C the dilution-corrected concentration, Va and Vb the apical and basal volumes (mL), t the incubation time (s), A the insert area (cm²) and C0 the dose concentration.

- **Area basis.** Fraction transported = Rb·Vb / (Rb·Vb + Ra·Va). Papp = fraction · Va / (t · A). This assumes the sum of the two end-point amounts equals the dose.
- **Concentration basis.** Papp = (Cb · Vb / t) / (A · C0). C0 comes from `c0_mode`: the nominal dose (default, 30 µM = 30000 nM), the mass-balance estimate (Ca·Va + Cb·Vb) / Va, or the measured apical concentration.
- **Recovery** = (Ca·Va + Cb·Vb) / (C0·Va) · 100, from the nominal dose.
- **Papp upper limit.** When a basal well is below the LLOQ, the Papp that the LLOQ would give is reported as an upper bound.

Papp is reported in 10⁻⁶ cm/s. Both bases are always written. `papp_basis` selects the headline columns and the report figure. The class column reads Low (< 1), Moderate (1 to 10), High (≥ 10), "Basal below LLOQ" or "No result".

## 4.5 Run checks

- **Internal standard.** Every injection is compared with the run median. Injections outside `istd_low` and `istd_high` (0.5 and 1.5 of the median) are flagged. The MB/IS zero sample is excluded from the plot and the limits.
- **Blanks.** The largest peak in RB, MB, MB/IS and blank injections is compared with the mean area of the lowest standard. Above `blank_frac` (20%) is flagged.
- **Off-target background.** Peak areas of a peptide in wells that hold other peptides, compared with its own basal median. A ratio below 3 is noted.
- **Empty well.** A sample whose internal standard area is missing or below `empty_istd_frac` of the peptide's median is marked "Empty Well" in the Comment column.
- **Mapping.** Unlinked samples, plate-map disagreements, sample counts that differ from the protocol, re-injections, and standards whose exported nominal differs from `std_levels_nM`.

# 5. Settings reference

Defaults are in `inst/extdata/settings.yml`. Copy the lines you want to change into a `settings.yml` next to `run_app.R`.

| Setting | Default | Meaning |
|---|---|---|
| `incubation_min` | 120 | incubation time, minutes |
| `insert_area_cm2` | 0.143 | insert area |
| `vol_apical_mL`, `vol_basal_mL` | empty | empty reads the plate map titles; fallback 0.1 and 0.2 |
| `dil_apical`, `dil_basal` | 100, 1 | dilution before extraction |
| `dose_conc_uM` | empty | empty reads the protocol (30 µM) |
| `plate_side` | 1 apical, 2 basal | used when the plate map has no label |
| `response` | ratio | `ratio` or `area` |
| `model` | auto | `auto`, `linear`, `quadratic`, `bilinear` |
| `weighting` | 1/x2 | `none`, `1/x`, `1/x2` (amount), `1/y`, `1/y2` (response) |
| `tol_std`, `tol_lloq` | 0.30, 0.30 | deviation from nominal, fraction |
| `tol_cv` | 0.30 | %CV between replicate standards of a level; empty disables |
| `min_levels` | 3 | minimum levels in the curve |
| `min_frac` | 0.75 | minimum fraction of standards present |
| `thin_levels` | 6 | fewer levels triggers THIN_CURVE |
| `auto_drop` | true | drop failing standards one at a time |
| `theo_source` | export | `export` uses Theo. Amt; `protocol` uses `std_levels_nM` |
| `std_levels_nM` | 2 to 1600 | protocol levels 1 to 10 |
| `exclude_file` | excluded_points.csv | analyst exclusions |
| `papp_basis` | area | headline basis, `area` or `conc` |
| `formatted_output` | true | also writes `<study>_results_format.xlsx` |
| `c0_mode` | nominal | `nominal`, `mass_balance`, `apical_end` |
| `drop_flags` | BLQ\|NO_CURVE\|OUT_OF_CURVE\|NOT_FOUND | flags removed from Papp |
| `istd_name` | TG_463_IS | label on the plots |
| `istd_low`, `istd_high` | 0.5, 1.5 | internal standard limits |
| `blank_frac` | 0.2 | blank limit against the lowest standard |
| `empty_istd_frac` | 0.05 | empty-well limit |
| `sheet_plots` | all | figures on each compound sheet: `all`, `none`, or any of `calibration`, `bias`, `istd` |
| `evidence_ppm` | 10 | PRM evidence: fragment mass tolerance |
| `evidence_n_fragments` | 4 | fragments per peptide when no list is given |
| `evidence_prec_tol_mz` | 0.6 | precursor m/z tolerance for finding a target's MS2 scans (each scan goes to the nearest target) |
| `evidence_charge` | 4 | charge used to turn the protocol molecular weight into a precursor m/z |
| `istd_mz`, `istd_charge` | 1183.6235, 4 | precursor of the internal standard, the same in every batch |
| `control_prefix` | GG- | peptides whose name starts with this are controls in every batch |
| `evidence_rt_window_min` | 1.0 | half width of the retention time window shown |
| `evidence_smooth_points` | 7 | Gaussian smoothing window in points for the XIC plots (display only; detection, area and FWHM use the raw points); 0 or 1 turns it off |
| `evidence_detect_ratio` | 3 | apex over median needed to call a target detected |
| `evidence_targets_file` | empty | csv analyte, precursor_mz, charge (overrides the protocol molecular weight for those peptides) |
| `evidence_fragments_file` | empty | csv analyte, fragment_mz, label |
| `evidence_map` | empty | csv raw_file, role, label |
| `method_file` | empty | path to a method_details.yml |
| `make_report` | true | write the Word report |
| `study_id` | from file names | study label used in file names (add this line to override) |

# 6. Outputs

## 6.1 By-compound workbook

The first sheet is **Method**, built from `method_details.yml` and the run (extraction, LC-MS/MS conditions, regression, acceptance limits, dilutions, gradient table). When the raw export has an injection time column, the sheet gives the LC-MS analysis start, end and span; the end is the start of the last injection plus the method run time. The second sheet is **Calibration & PRM**: the calibration summary of every peptide, then the PRM evidence table when raw files were given. One sheet per peptide follows, in protocol order. The columns are: Inj. No., Injection Name, Type, Level, Well Location (the Vial position exactly as exported, for example R:A10), Plate, Injection Volume, RT, Area, ISTD Area, Area Ratio (Area / ISTD Area), Theo. Amt, DIL factor, Calc. Conc. (before dilution), Final Conc. (after dilution), Rel. Dev. %, Status and Comment. Theo. Amt is the exported value for calibration standards; samples have none. Calc. Conc. and Final Conc. come from the curve fitted by this package. Rel. Dev. % = 100 * (Final Conc. - Theo. Amt) / Theo. Amt, for calibration standards only. The Chromeleon Amount, Concentration and RF columns are not reported, so they cannot be mistaken for the results of this package. Status holds the flag for wells and Accepted, Failed retained or Excluded for standards.

To the right of the table: the model, equation, weighted R², LLOQ and ULOQ, standards used, the calibration and bias plots, and the internal standard plot of that sheet.

## 6.2 Summary workbook

- **Summary.** One row per peptide: group, LSN, MW, valid pairs, mean apical and basal concentration, % transported, recovery, Papp (area and concentration: mean, SD, %CV), upper limit and class. The headline basis is shaded. The formulas and parameters are written below the table.
- **Replicates.** Four rows per peptide with apical and basal well, response, dilution, concentration, flags, % transported, Papp and recovery. Mean, SD and %CV rows follow each peptide.
- **Calibration.** Model, intercept, slope, quadratic term, breakpoint and second slope (bilinear), weighted R², standards used and excluded, levels, maximum level %CV, LLOQ, ULOQ, pass or fail and the equation.
- **Standards.** Every standard with area, response, back-calculation, bias and status.
- **Run checks.** Internal standard summary, blank carry-over, off-target background.
- **Well map.** Every assay well with peptide, plate, well, side, replicate, injection number and response.
- **Notes.** All checks (red for errors, yellow for warnings), the calculation text, the calibration criteria and the analyst exclusions.

## 6.3 Report and extras

The Word report holds the summary table and figures, methods, calibration tables and plots, replicate table, run quality figures, notes and the peptide appendix. The output folder also holds CSV copies (`papp_by_replicate.csv`, `papp_summary.csv`, `curve_summary.csv`, `checks.csv`) and a `figures` folder with the PNG files.

# 7. Choosing the calibration settings

- Look at the internal standard plot first. A step change between standard sets, or standards far from the samples, makes the ratio unreliable. Run again with `response = "area"` and compare the number of curves that pass.
- Use `bilinear` when the high end flattens (detector or surface saturation). Check that the breakpoint is not placed at the lowest allowed position for every peptide.
- Weighting 1/x² suits a range of three orders of magnitude. Use 1/x or none if the low standards are noisy.
- Do not loosen `tol_std` to rescue a curve without a reason you can state in the report. Exclude a specific standard instead and give the reason in `excluded_points.csv`.

# 8. Excluding standards for one peptide

Columns: `analyte`, `inj_no`, `sample_name`, `reason`. Match by injection number, or by name (every injection with that name for that peptide). Excluded standards remain in plots and tables as red crosses. A row that matches nothing triggers a warning. The list prints in the console, in the Notes sheet and in the report. Chromeleon is not affected, so other peptides keep the same injection.

# 9. Troubleshooting

| Problem | Cause and fix |
|---|---|
| "No block with an 'Inj.' header" | The file is not a peak table in the expected layout. Export from Chromeleon again, or use the long-table fallback. |
| "Sheet 'Final Protocol' not found" | The workbook lacks the sheet, or its name differs. Sheet names are matched without trailing spaces and ignoring case. |
| Wells not matched, "No assay wells" | Sample names differ from the manifest Custom IDs. The Notes sheet lists the unmatched names. |
| Many curves fail | See section 7. Also check the nominal amounts: the Notes sheet lists standards whose Theo. Amt differs from `std_levels_nM`. |
| Basal wells all BLQ | Papp cannot be calculated. Read the upper limit column. A lower LLOQ or larger injection volume is needed. |
| Excel offers to repair a workbook | The package removes dangling references that some openxlsx builds write. If it still appears, send the file for inspection. |
| `Report not written` | officer or flextable is missing or too old. Install or update them. |
| `source("run_app.R")` cannot find `R/` | Set the working directory to the PeptidePapp folder. |

# 10. PRM evidence from Thermo .raw files (optional)

Give one or more Thermo .raw files with the PRM acquisitions and the package adds the peak and MS2 evidence. The files are read directly; no mzML conversion. Nothing in this section changes the quantitation.

**Set-up (once).** The module uses the Bioconductor package rawrr, which calls Thermo's RawFileReader.

```r
install.packages("BiocManager"); BiocManager::install("rawrr")
rawrr::installRawFileReaderDLLs()     # accepts Thermo's licence; needs internet once
rawrr::installRawrrExe()                  # builds rawrr.exe, needed on Windows; run once
```
Windows uses the installed .NET Framework. Linux and macOS also need Mono. The raw files are read where R runs.

**Giving the files.** `run_app.R` asks for them after the two input files (a file dialog on Windows, Cancel to skip). Without a dialog: `Rscript run_app.R raw.txt protocol.xlsx out_folder file1.raw file2.raw`. In R: `run_pipeline(raw, protocol, evidence_files = c("file1.raw", "file2.raw"))`.

**Targets.** The precursor m/z of each peptide is calculated from the molecular weight in the protocol workbook (Compound List for Quantitation): m/z = (MW + 4 × 1.00728) / 4. The internal standard is the same in every batch, so its precursor comes from `istd_mz`. Peptides whose name starts with `control_prefix` (GG-) are marked as controls, and the evidence table has a `type` column (control, test or internal standard). The average molecular weight puts the calculated m/z about 0.25 to 0.30 above the monoisotopic precursor that the method isolates, so the tolerance is 0.6 and each MS2 scan is assigned to the nearest target. `evidence_targets_file` overrides the calculated value for any peptide. A peptide with no molecular weight is reported in the console and gets no target. Precursors found in the raw files that match no target are written to `evidence_targets_template.csv` with a suggestion based on the average molecular weight.

**Mixtures.** Peptides with the same or nearly the same mass are kept in different mixtures (Mix1 and Mix2), so a raw file needs only the targets of its own mixture. The package reads which peptides belong to which mixture from the Mix1_CAL and Mix2_CAL standards in the export. The mixture of a raw file comes from its name (Mix1, Mix2), from the `mix` column of `evidence_map`, or, when neither is given, from the mixture whose precursors are found in the file. Each file then gets its own peptides plus the internal standard, and the console reports the choice. The evidence table has a `mix` column.

**Fragments.** The fragment m/z values come from the `Quant Ion` column of the Chromeleon export, one list per peptide. `evidence_fragments_file` (analyte, fragment_mz[, label]) overrides the list for a peptide. The internal standard has no block in the export, so its fragments are the most intense product ions of the standard injection.

**Roles.** A file whose name contains std, stand, cal or mix is treated as a standard injection, any other file as a sample. Override with `evidence_map` (columns raw_file, role, label). Standard files are processed first. They define the fragment list and the reference spectrum used for the other files.

**What is calculated, per target and file.**

1. The MS2 scans whose precursor is within `evidence_prec_tol_mz` of the target.
2. Fragments: the analyst list (`evidence_fragments_file`), else the list from the standard injection, else the most intense fragments of the apex scan (at least 1.2 m/z apart, 5% of the largest peak or more).
3. A trace of each fragment (largest peak within `evidence_ppm`) and their sum. The apex is the scan with the largest sum. The shaded window runs to 5% of the apex.
4. Apex retention time, FWHM, points across the peak, summed area, and for sample files the cosine similarity of the fragment pattern against the standard. A target is called detected when the apex is at least `evidence_detect_ratio` times the median of the trace and spans 3 or more points. The area is a descriptive number and is not used for quantitation.

**Outputs.** `<study>_PRM_evidence.pdf` has one page per target and file (trace on top, apex MS2 spectrum below, mirrored against the standard for sample files). `PRM_evidence_table.csv` and the sheet `PRM evidence` in the summary workbook carry the table. The report gets a PRM evidence section. Each compound sheet gets the trace and the MS2 spectrum when `sheet_plots` includes `xic` and `ms2` (both are part of `all`). The sheet shows the sample file when the peptide is detected there, otherwise the standard.

**Limits.** The module reads whatever scan filter the method used; PRM targets are found by precursor m/z, not by the filter text. Fragments are labelled by observed m/z. Sequence-based b and y annotation is not included. If a PRM scan holds profile data only, peaks are picked as local maxima.

# 11. Pooled samples (optional)

Pooling cuts the injections of a run. Wells of different peptides are combined before extraction, one well per peptide in each pool, and the analysis maps every pooled result back to its source well.

## 11.1 Planning the pools

Run `source("run_pooling.R")` or `Rscript run_pooling.R protocol.xlsx [output_folder]`. It reads the Final Protocol, Compound List, Manifest and Plate Map sheets and:

- computes the +4 precursor m/z of each peptide, (MW + 4 x 1.007276) / 4, from the protocol molecular weight;
- splits the peptides into Mix1 and Mix2 so that no two peptides in one mix are closer than `pool_tol_mz` (2 m/z by default). With `pool_shift_da: 15.995` it also keeps pairs that differ by one oxidation apart;
- plans one pool per mix per plate row: `Pool_<plate>_<row>`, rows A to D apical and E to H basal;
- writes `<study>_pooling/<study>_pooling_plan.xlsx` with the sheets Bench_Worksheet (one row per well, with tube, volume and initials columns), Pool_Summary, Calibrator_Prep, Mix_Assignment, Conflicts, Results_Template and Notes.

The pilot plan: 50 uL of each well (apical after the 100x pre-dilution, basal neat) gives a 450 uL pool of 9 wells, extracted whole in 2 x 225 uL loads. Each calibrator level is 50 uL of mix plus 400 uL of 50:50 PAPP buffer:plasma (9x), with the curve entered at the undiluted nominal values.

## 11.2 Analysing a pooled run

Name each pool injection after its pool (for example `Pool_1_A`; a `_reinj` suffix works as for wells) and the calibrators `Mix1_CAL1` ... `Mix2_CAL10`. Then run `Rscript run_app.R raw.txt protocol.xlsx --pool-plan=<study>_pooling_plan.xlsx`, answer Yes when `run_app.R` asks whether the wells were pooled and browse for the plan, set `pool_plan` in settings.yml, or call `run_pipeline(..., pool_plan = "plan.xlsx")`.

In each peptide block, a pool injection that holds that peptide is mapped to the peptide's source plate and well and becomes an assay well. Its result is multiplied by the back-calculation factor of the plan:

    factor = pre-dilution x pooling factor / calibrator dilution

For the pilot plan that is 100 x 9 / 9 = 100 for apical wells and 1 x 9 / 9 = 1 for basal wells. The factor replaces `dil_apical` and `dil_basal` for pooled wells, so the apical pre-dilution is applied once. A run check warns when the plan pre-dilution differs from the settings; the plan value is used. Steps after extraction (elution, dry-down, reconstitution) are the same for pools and calibrators and are not part of the factor.

A peak of a peptide in a pool it was not placed in is kept as crosstalk, like a well of another peptide. The area-basis Papp is unaffected by pooling, because the common pooling factor cancels in Rb*Vb / (Rb*Vb + Ra*Va).

## 11.3 Pooled outputs

- Summary workbook: a Pooling sheet with pool, peptide, side, plate, well, factor, pool concentration, well concentration, curve LLOQ, well-equivalent LLOQ (curve LLOQ x factor) and flag, and a crosstalk table. The Notes sheet explains the factor.
- By-compound workbook: the DIL column shows the factor applied, and the comment names the pool.
- Results in the client layout: the comment reads "pooled in Pool_1_A, pool result x 100".
- Report: a Pooled samples section with the well-equivalent LLOQ table.
- `pooled_wells.csv` and, when present, `pool_crosstalk.csv`.

## 11.4 Pooling settings

| setting | default | meaning |
|---|---|---|
| `pool_plan` | empty | path of the pooling plan for the analysis |
| `pool_charge` | 4 | precursor charge used to compare peptides |
| `pool_tol_mz` | 2 | peptides closer than this go to different mixes |
| `pool_shift_da` | 15.995 | also split pairs that differ by this mass; empty to skip |
| `pool_vol_apical_uL`, `pool_vol_basal_uL` | 50 | volume of each well added to its pool |
| `pool_extract_uL` | empty | pool volume extracted; empty means the whole pool |
| `pool_n_loads` | 2 | loads used to extract it |
| `pool_calibrator_uL` | 50 | calibrator volume per level |
| `pool_calibrator_dilution` | 9 | calibrator dilution matching the pools |
| `pool_calibrator_diluent` | 50:50 PAPP buffer:plasma | written on the Calibrator_Prep sheet |

# 12. Toxicokinetic (TK) concentration-time analysis

`run_tk.R` turns one Chromeleon raw-data workbook and the LIMS shipping manifest into a concentration workbook for plasma samples from a dosed study. It uses the same calibration code as the permeability analysis and writes the workbook in the sponsor layout.

## 12.1 Starting it

- `source("run_tk.R")` opens two Browse dialogs: the raw-data workbook, then the manifest.
- `Rscript run_tk.R RawData.xlsx Manifest.xlsx [--response=area|ratio] [--model=linear|quadratic] [--weighting=1/x2|1/y2] [--tol=35] [--cv-action=flag|exclude] [--curve=average|interpolate|A|B|combined] [--dil=3502:50,3503:50] [--lloq=10] [--species=Rat]`. Without these options the dialog version asks for the response, regression, weighting and tolerance; Enter keeps the default.
- As a function: `run_tk(raw_file, manifest_file, dil_overrides = c("3502" = 50), response = "area", model = "linear", weighting = "1/x2", tolerance = 0.35)`. It returns the concentration table, the time statistics, the NCA tables, the curves, the per-injection detail, the dilution table and the file paths.

The output folder is `<study>_TK/` next to the raw file. The study is the Study ID of the manifest.

## 12.2 Input files

**Raw-data workbook.** The Chromeleon export, one analyte per file, read as in section 3.1. Calibrators are named `CAL<n>-<set>`, for example `CAL1-A` to `CAL12-A` run before the samples and `CAL1-B` to `CAL12-B` run after them. A calibrator whose Theo. Amt is missing (Chromeleon types a standard as Unknown when it is not recognised as one) takes the nominal of its level from the other set. Samples are named `<subject>_<hour>h`, with an optional suffix ` DIL50` or ` DIL100` for a sample that was diluted 50 or 100 times before analysis. Other injections (blanks, washes, matrix blanks) are ignored, apart from the blank check in 12.3. If a raw file holds more than one analyte, the first is used.

**Manifest.** The first sheet of the LIMS shipping manifest. Header cells may contain line breaks. Samples are joined to the manifest by Subject and Hour Nominal. The columns used include Subject, Subject Alias, Subject Group, Dose, Dose Units, Route, Hour Nominal, Biological Matrix, Custom ID, Treatment ID and Time Text. A sample that is not in the manifest is reported and left out. A manifest row without a result prints "No result" in Comments.

**Dilution.** The factor comes from the sample name. `dil_overrides` (or `--dil=`) supplies the factor for subjects whose names carry no tag. The Information sheet lists the factor of every animal and whether it came from a tag. When the animals of one dose group do not share one factor, the console says so.

## 12.3 How the concentrations are calculated

1. **Response.** Peak area only (`area`, default) or the analyte to internal standard area ratio (`ratio`). The internal standard area often drifts across a TK sequence; the Plots sheet shows it against injection number when its CV over calibrators and samples exceeds `is_cv_limit` (default 20%).
2. **Curve.** The responses of the replicate standards (calibrator sets A and B) are averaged at each level, and one regression is fitted to the level means. The regression is linear or quadratic. The weighting is 1/amount² (`1/x2`, default) or 1/response² (`1/y2`) of the level mean. A level whose back-calculated value is more than the tolerance (default 35%) from nominal is dropped, worst first, while at least 3 levels remain; the same limit applies at the LLOQ. The replicate %CV of a level is the CV of the responses that were averaged. When a used level has a %CV above the tolerance the curve is marked as not accepted and every sample carries "Calibration not accepted" in Comments (`cv_action = "flag"`, default). With `cv_action = "exclude"` such levels leave the fit instead. The calibration plot shows the level means, the replicate standards, the fitted line, the equation and the weighted R², in a linear and a log-log view. The Calibration sheet lists every level with the response of each set, the mean, the %CV, the back-calculated value and the deviation. Other curve modes: `interpolate` (each set fitted on its own and the two sample results interpolated by injection order), `A`, `B` (one set) and `combined` (all standards in one regression).
3. **LLOQ and blank check.** The LLOQ is the lowest accepted level, or `lloq` when given. The reference blank of each set is the median area of the blank injections within 8 injections of the set (names starting MB, Blank or BLK, not the injection after the top standard). When the blank is above 20% of the response at the LLOQ, the console says which level would keep it below 20%, and the Calibration sheet shows the blank check. The LLOQ is not changed automatically.
4. **Dilution and BLQ.** The back-calculated value is multiplied by the dilution factor. A result below the LLOQ multiplied by the factor is BLQ.
5. **Re-injections.** When a sample was injected more than once, the last injection with a peak is reported, and Comments reads "Re-injected".
6. **Flags.** ALOQ and CURVE_FAIL are carried into Comments as "Above ULOQ" and "Calibration not accepted". All flags are in the Sample detail sheet.

## 12.4 The workbook

`<study>_TK_concentrations.xlsx` has the four sheets of the sponsor layout and five more.

| Sheet | Contents |
|---|---|
| Concentration | One row per manifest sample in the 57-column layout. Concentration (ng/mL) holds the dilution-corrected result or BLQ. Comments carry "BLQ < x ng/mL", "Diluted nX", "Re-injected", "Above ULOQ", "Calibration not accepted" and "No result". |
| Method | The extraction and LC-MS/MS text from `method_details.yml` (the same file as the permeability workbook), the analysis start, end and span from the injection times, and the TK data-processing rules. Steps that belong to the permeability preparation are left out, and the sample and standard transfer prints TBD until it is entered. |
| Information | Analytical location, injection dates, curve range, LLOQ and the dilution factor of every animal. |
| Summary | Each animal by nominal time, then per group the Average, SD, %CV and N, and one concentration-time plot per group. BLQ and missing results are left out of the statistics. |
| Time statistics | n, mean, SD, %CV, geometric mean, minimum and maximum by group and nominal time. |
| NCA | Per animal and per dose group (below). |
| Calibration | The curve (model, weighting, intercept, slope, quadratic term, weighted R², levels, LLOQ, ULOQ, accepted), every level with the response of each calibrator set, the mean, the %CV, the back-calculated value and the deviation, the blank check and the calibration plot with equation and R². |
| Sample detail | Every sample injection with area, internal standard area, the result from each curve, the weight, the ratio of the two results, the flag and the acquisition time. |
| Plots | Mean and SD curves (log and linear), dose-normalised mean curves, individual animals, the calibration curves and, when the internal standard varies, the internal standard area against injection number. |

The figures are also written to `<study>_TK/` as PNG files.

## 12.5 Non-compartmental analysis

- AUC uses the linear-up, log-down trapezoid on nominal times. For extravascular routes the profile starts from zero at time 0. For intravenous routes the concentration at time 0 is extrapolated back from the first two points.
- BLQ before the first quantifiable result counts as zero; later BLQ results are left out.
- Cmax and Tmax are observed. Clast and Tlast belong to the last quantifiable result.
- The terminal rate lambda_z comes from the best fit (largest adjusted R^2) of the last 3 to 6 points after Cmax, with a negative slope and an adjusted R^2 of at least `min_r2` (default 0.8). Half-life is ln 2 / lambda_z. AUCinf is AUClast + Clast / lambda_z, and the percentage extrapolated is reported.
- CL (intravenous) or CL/F (other routes) is Dose x 10^6 / AUCinf in mL/h/kg, and Vz or Vz/F is that value divided by lambda_z in mL/kg. Both are given only when the dose unit starts with mg/kg.
- Where no terminal slope qualifies, half-life, AUCinf, clearance and volume print NE (not estimable).
- Cmax/Dose and AUClast/Dose are given for every animal. The group table gives the mean and SD of Cmax and AUClast, the median Tmax, the number of animals with a half-life and the group means of the other parameters.

## 12.6 Arguments

| Argument | Default | Meaning |
|---|---|---|
| `response` | area | area or ratio |
| `model` | linear | linear or quadratic |
| `weighting` | 1/x2 | 1/x2 (1/amount²) or 1/y2 (1/response²) |
| `tolerance` | 0.35 | Limit for the deviation from nominal, the LLOQ and the replicate %CV |
| `cv_action` | flag | flag (a high replicate %CV fails the curve) or exclude (those levels leave the fit) |
| `curve_mode` | average | average, interpolate, A, B or combined |
| `dil_overrides` | none | Named numeric, dilution factor by subject, for samples without a DIL tag |
| `lloq` | lowest accepted level | LLOQ in ng/mL |
| `is_cv_limit` | 20 | The internal standard plot is added above this CV (%) |
| `min_r2` | 0.8 | Minimum adjusted R² of the terminal slope |
| `species`, `location` | empty | Text for the Species column and the Information sheet |
| `out_dir` | `<study>_TK` | Output folder |

## 12.7 Limits

- One analyte per raw file, and one study per run.
- Times are the nominal hours of the manifest. The actual sampling date and time stay in the manifest and are not used in the NCA.
- Averaging the calibrator sets assumes that the two sets are replicates of one curve. When the sets differ systematically (a sensitivity change between them), the replicate %CV is high, the curve fails the %CV limit and the average describes neither set. Use `curve_mode = "interpolate"` to bracket the samples with the two sets.
- No QC samples are evaluated. Add the acceptance of QCs before the numbers are reported.
- The NCA is for a sparse, serial profile per animal. Composite or sparse designs need a different method.

# 13. Notes on scope

- The package analyzes plates 1 and 2 of one study at a time.
- One internal standard is assumed for all peptides.
- Concentrations are in the unit of the standards (nM). Doses given in µM are converted.
- Papp values are only as good as the curve behind them. Read the flags before reporting.


## Sample names with stray characters

A sample name can pick up characters that are not part of the Custom ID (a "?" from a failed character conversion, a zero-width space copied from Excel). The app maps such a sample in three steps and always calculates it: the exact name, the name with the stray characters removed, and finally the plate and well read from the end of the name ("..._Plate 1_10A"), which identify a Manifest row on their own. Every well mapped this way appears as a warning in the run checks and in the Comments column of the results workbook. The peptide comes from the Manifest row, so a damaged LSN in the name does not matter.

## Results workbook in the client layout

`<study>_results_format.xlsx` holds one row per Manifest well, sorted by LSN, plate and well. The columns follow the Manifest sheet, then DIL (written when it is not 1), Concentrations (nM) in a yellow column, Avg, SD, %CV and Comments. Concentrations are corrected for the dilution. A well without a result shows its flag (NOT_FOUND, OUT_OF_CURVE, NO_CURVE) in the yellow column. Avg, SD (n - 1) and %CV sit on the first row of each peptide and side and use the wells that `drop_flags` keeps, with at least two values.

# Author, disclosure, license and citation

**Author.** Nishikant Wase, PhD, author and developer. Research Scientist, Thermo Fisher Scientific. ORCID 0000-0002-8955-3300. Contact: nishikant.wase@gmail.com.

**Disclosure and disclaimer.** The author is employed by Thermo Fisher Scientific. PeptidePapp is an independent personal project. It is not a Thermo Fisher Scientific product, and it was not supplied, reviewed, endorsed or approved by Thermo Fisher Scientific or any other company. Instrument and software names (Orbitrap, Vanquish, Chromeleon and others) appear only to describe the data formats the tool reads. The software comes with no warranty.

**Research use only.** Verify every result under your own validated procedures before it supports a regulated decision. The standardized Word report carries no personal-project credit, so it can be issued under your own organization's template.

**License.** MIT, Copyright (c) 2026 Nishikant Wase. See the `LICENSE` file.

**Citation.** If this software contributes to work you publish, please cite it as:

> Wase N (2026). PeptidePapp: Peptide Permeability (Papp) Data Analysis from LC-MS/MS Peak Areas. R package version 1.0.0.

In R, `citation("PeptidePapp")` prints the entry and `peptidepapp_about()` prints the author, disclosure and citation notice. The same notice appears in the console when `run_app.R` starts.

**Vignette.** A Bioconductor-style vignette ships in `vignettes/PeptidePapp.Rmd`; after installation `browseVignettes("PeptidePapp")` opens it.
