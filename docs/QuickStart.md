---
title: "PeptidePapp Quick Start"
subtitle: "Peptide permeability (Papp) analysis from an LC-MS/MS peak table"
author: "Nishikant Wase, PhD"
---

# What you need

Two files. Nothing else is required.

1. **Measured-compound file.** The Chromeleon peak table with one block per peptide (txt, csv or xlsx). Each block starts at a cell that reads `Inj.`.
2. **Protocol workbook.** The client's Protocol Alternative xlsx with the sheets `Final Protocol`, `Plate Map` and `Manifest Concentration`.

R 4.1 or later with these packages: dplyr, tidyr, ggplot2, ggpubr, ggrepel, readxl, openxlsx, yaml, officer, flextable, scales, tibble. `run_app.R` offers to install any that are missing.

# Run it in five steps

1. Unzip `PeptidePapp.zip` to any folder.
2. Open R or RStudio and set the working directory to the `PeptidePapp` folder.
3. Run `source("run_app.R")`.
4. Pick the two files in the dialogs. Press Enter at each option to keep the default, or type a number to change it. The options are the curve response (ratio or peak area only), the model (auto, linear, quadratic, bilinear), the weighting (1/x², 1/x, 1/y², 1/y, none), the headline Papp basis, the acceptance limits and the output folder.
5. Open the files in `<study>_output/`.

Without a dialog, from a terminal: `Rscript run_app.R raw.txt protocol.xlsx my_output_folder`. This run uses the settings in `settings.yml` (or the defaults) and asks nothing.

# What you get

| File | Contents |
|---|---|
| `<study>_by_compound.xlsx` | One sheet per peptide: RB, MB, MB/IS, blanks, calibration standards and the peptide's own apical and basal wells. The calibration curve, the bias plot and the internal standard plot sit to the right of the data. |
| `<study>_Papp_summary.xlsx` | Summary, Replicates (4 apical and 4 basal wells with dilution, mean, SD, %CV and Papp), Calibration, Standards, Run checks, Well map and Notes. |
| `<study>_results_format.xlsx` | The Manifest layout with one row per well: DIL, Concentrations (nM) in yellow (dilution corrected), Avg, SD, %CV on the first row of each peptide and side, and Comments (NOT_FOUND wells read "need reinjection/reextraction"). |
| `<study>_report.docx` | Standardized report: summary, methods, calibration, replicate results, run quality, notes. |

The by-compound workbook goes to the client. Read the **Notes** sheet of the summary workbook first; it lists every warning the analysis raised.

# Optional: peak and MS2 evidence from Thermo raw files

After the two input files, `run_app.R` asks for Thermo .raw files with the PRM acquisitions. Select them, or Cancel to skip. One-time set-up: `BiocManager::install("rawrr")`, then `rawrr::installRawFileReaderDLLs()` and `rawrr::installRawrrExe()`. The result is `<study>_PRM_evidence.pdf` (trace and MS2 spectrum for every peptide), a PRM evidence sheet in the summary workbook, and the figures on the compound sheets. File names containing "std" or "cal" are treated as standards; see the Manual, section 10.

# Optional: pooled samples

1. Before the bench work, run `Rscript run_pooling.R protocol.xlsx`. It splits the peptides into Mix1 and Mix2 by +4 precursor m/z and writes `<study>_pooling_plan.xlsx`, with a bench worksheet of which wells go into which pool.
2. Inject each pool under its pool name (for example `Pool_1_A`).
3. Run `Rscript run_app.R raw.txt protocol.xlsx --pool-plan=<study>_pooling_plan.xlsx`, or give the plan when the app asks. Pooled results are mapped back to their wells and multiplied by the plan's back-calculation factor (pilot: apical 100x, basal 1x). See Manual section 11.

# Optional: toxicokinetic (TK) concentration-time analysis

Plasma samples from a dosed study (for example three dose groups with five time points per animal) have their own launcher. It needs two files.

1. **Chromeleon raw-data workbook.** Calibrators named `CAL1-A` to `CAL12-A` and `CAL1-B` to `CAL12-B` (set A before the samples, set B after), and samples named `<subject>_<hour>h`. A suffix ` DIL50` or ` DIL100` in a sample name means that sample was diluted 50 or 100 times.
2. **LIMS shipping manifest.** The Watson manifest workbook with Subject, Subject Group, Dose, Route and Hour Nominal.

Run it:

1. Run `source("run_tk.R")` and pick the two files, or use `Rscript run_tk.R RawData.xlsx Manifest.xlsx`.
2. The script asks for the response (peak area or peak area ratio), the regression (linear or quadratic), the weighting (1/amount² or 1/response²) and the tolerance (default 35%). Press Enter to keep a default. Add `--dil=3502:50` for animals whose sample names carry no DIL tag, and `--lloq=10` to set the LLOQ yourself (ng/mL).
3. Open `<study>_TK/<study>_TK_concentrations.xlsx`.

The workbook follows the sponsor layout: **Concentration** (one row per sample, BLQ and dilution noted in Comments), **Method** (extraction and LC-MS/MS text from `method_details.yml`), **Information** (injection dates, curve range, LLOQ and the dilution factor for every animal) and **Summary** (each animal by time, then group average, SD, %CV and N, with one plot per group). Added sheets are **Time statistics**, **NCA** (Cmax, Tmax, AUClast, half-life, AUCinf, CL/F, Vz/F and dose-normalised values), **Calibration**, **Sample detail** and **Plots**. The Plots sheet holds the mean concentration-time curves (log and linear), the dose-normalised curves, the individual animals, the calibration curves and, when the internal standard varies by more than 20% CV, the internal standard area against injection order.

What to check first:

- **Response.** Peak area only or the analyte to internal standard ratio. The internal standard plot on the Plots sheet (added when its CV exceeds 20%) shows which one the run supports.
- **Calibration curve.** The responses of the two calibrator sets are averaged at each level and one regression is fitted to the level means. A level whose replicate %CV exceeds the tolerance fails the curve, and every sample then reads "Calibration not accepted" in Comments. `--cv-action=exclude` removes those levels from the fit instead. The calibration plot shows the equation and R².
- **LLOQ.** The lowest accepted level. The Calibration sheet shows a blank check; a console message appears when the blank is above 20% of the LLOQ response.
- **Dilution.** The Information sheet lists the dilution factor of every animal. A group with mixed factors gets a message in the console.
- **Method sheet.** The sample transfer step prints TBD until it is entered in `method_details.yml`.

# The three decisions that matter most

- **Response.** Use `ratio` when the internal standard is stable. Switch to `area` when it is not. The Run quality plot and the internal standard plot on each compound sheet show which case you are in.
- **Model and weighting.** `auto` with 1/x² is the default. Use `bilinear` when the top of the curve flattens.
- **Failed curves.** A curve that fails acceptance still produces numbers, flagged `CURVE_FAIL`. Fix the curve, or exclude single standards (next section), before you report values.

# Switching off one standard for one peptide

Create `excluded_points.csv` next to the raw file:

```
analyte,inj_no,sample_name,reason
AMY5284,71,,Carry-over from previous injection
```

Use `inj_no` when a standard name appears twice. The standard stays in the plots as a red cross and leaves the fit. Chromeleon is not touched, so other peptides keep their points.

# If something looks wrong

| Message or symptom | Do this |
|---|---|
| "Sample not linked to a peptide" | The LSN in the sample name is missing from `Final Protocol`. Check the protocol sheet. |
| "LSN peptide differs from the plate-map peptide" | The plate map and the manifest disagree for that well. Ask the client which is right. |
| "No Papp result" for a peptide | Basal wells are below the LLOQ or the curve failed. See the Summary sheet column `Papp upper limit`. |
| Report not written | Run `install.packages(c("officer","flextable"))` and rerun. The workbooks are written regardless. |

The full reference is in `Manual.pdf` or `Manual.md` in the same folder.

# About this tool

PeptidePapp is an independent personal project by Nishikant Wase, PhD (ORCID 0000-0002-8955-3300), Research Scientist at Thermo Fisher Scientific. It is not a Thermo Fisher Scientific product, and it was not supplied, reviewed, endorsed or approved by Thermo Fisher Scientific or any other company. Research use only. MIT license, Copyright (c) 2026 Nishikant Wase. In R, `peptidepapp_about()` prints the notice and `citation("PeptidePapp")` prints the citation.
