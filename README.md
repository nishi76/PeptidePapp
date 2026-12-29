# PeptidePapp

Peptide permeability (Papp, apical to basal) analysis from an LC-MS/MS peak table.

## Use

```r
source("run_app.R")                        # opens file dialogs, asks for options, writes everything
```
or `Rscript run_app.R raw.txt protocol.xlsx [output_folder]`.

Inputs (only two):
1. Measured-compound file: Chromeleon peak table, one block per peptide (txt, csv or xlsx). A long table with the columns analyte, injection name, area, ISTD area also works.
2. Protocol workbook with the sheets `Final Protocol`, `Plate Map` (plates 1 and 2), `Manifest Concentration` (Custom ID per well); `Compound List for Quantitation` is used for MW and lot.

Outputs in `<study>_output/`:
- `<study>_by_compound.xlsx`: one sheet per peptide (RB, MB, MB/IS, blanks, standards, own apical and basal wells), calibration curve with bias plot and internal standard plot on every sheet.
- `<study>_Papp_summary.xlsx`: Summary, Replicates (4 apical and 4 basal wells with DIL, mean, SD, %CV, Papp), Calibration, Standards, Run checks, Well map, Notes.
- `<study>_results_format.xlsx`: the Manifest layout with calculated concentration, Avg, SD, %CV and Comments, one row per well
- `<study>_report.docx`: standardized report (summary, methods from `method_details.yml`, calibration, replicates, run quality, notes).
- CSV copies of the main tables and PNG figures.

## Pooled samples (optional, new in 1.0.0)
Pooling cuts the number of injections. Two steps:
1. Before the bench work: `source("run_pooling.R")` or `Rscript run_pooling.R protocol.xlsx`. It splits the peptides into Mix1 and Mix2 so no two peptides in a mix have +4 precursors within `pool_tol_mz` (and, if set, no 15.995 Da oxidation pair), plans one pool per mix per plate row (`Pool_<plate>_<row>`), and writes `<study>_pooling/<study>_pooling_plan.xlsx` (bench worksheet, pool summary, calibrator prep, mixes, conflicts, back-fill template).
2. After the run: inject each pool under its pool name and run `Rscript run_app.R raw.txt protocol.xlsx --pool-plan=<study>_pooling_plan.xlsx` (or answer Yes when `run_app.R` asks about pooling and browse for the plan, or set `pool_plan` in settings.yml).

Each pooled result is mapped back to the source well of every peptide in the pool and multiplied by the plan's back-calculation factor, pre-dilution x pooling factor / calibrator dilution (pilot plan: apical 100 x 9 / 9 = 100, basal 1 x 9 / 9 = 1). That factor replaces `dil_apical` / `dil_basal` for pooled wells, so the apical pre-dilution is applied once. A peak of a peptide in a pool it was not placed in is kept as crosstalk. The summary workbook gets a Pooling sheet (pool, well, factor, pool and well concentration, well-equivalent LLOQ, crosstalk) and the report a Pooled samples section. Volumes and dilutions are the `pool_*` keys in settings.yml.

## PRM evidence (optional)
Give Thermo .raw files (`run_app.R` asks, or `evidence_files =`) to add the PRM trace, apex MS2 spectrum and an evidence PDF. Needs the Bioconductor package rawrr (see docs/Manual.md, section 10). No mzML conversion.

## How wells are mapped
Sample name = Custom ID (`1_3493269_0.33_Plate 1_1A`). The manifest gives LSN, plate and well. The LSN gives the peptide (Final Protocol). The plate map gives the side ("(apical)" or "(basal)") and a second check of the peptide. Apical well n pairs with basal well n (A-E, B-F, C-G, D-H). A `_reinj` suffix marks a re-injection of the same well; valid injections are averaged.

## Calibration options (settings.yml or the prompts in run_app.R)
| setting | values |
|---|---|
| response | `ratio` (analyte / internal standard) or `area` (peak area only, internal standard not used) |
| model | `auto`, `linear`, `quadratic`, `bilinear` |
| weighting | `none`, `1/x`, `1/x2` (amount), `1/y`, `1/y2` (response) |
| tol_std, tol_lloq | 0.30 and 0.30: % deviation from theoretical, all levels |
| tol_cv | 0.30: %CV between replicate standards of a level (empty disables) |
| min_levels, min_frac | 3 levels, 75% of the standards present |
| auto_drop | drop failing standards one at a time while min_levels and min_frac hold |

Analyst exclusions for single peptides: `excluded_points.csv` (analyte, inj_no, sample_name, reason) next to the raw file.

## Papp
- Area basis: fraction = Rb*Vb / (Rb*Vb + Ra*Va), Papp = fraction * Va / (t * A).
- Concentration basis: Papp = (Cb * Vb / t) / (A * C0), C0 from the nominal dose (30 uM), mass balance or apical end point (`c0_mode`).
Volumes come from the plate map titles, time 120 min and insert area 0.143 cm2 are settings. Both bases are always written; `papp_basis` picks the headline.

## Files
One function group per file in `R/`: `utils`, `settings`, `read_raw`, `read_protocol`, `map_wells`, `calibration`, `quantify`, `papp`, `checks`, `plots`, `write_compound_workbook`, `write_summary_workbook`, `write_report`, `run_pipeline`; TK in `tk` (launcher `run_tk.R`); pooling in `pool_inputs`, `assign_mixes`, `plan_pools`, `backfill_pool_results` and `pooling_pipeline`. `run_app.R` and `run_pooling.R` source them. The folder also installs as an R package (`R CMD INSTALL .`).

## Author
Nishikant Wase, PhD, author and developer. Research Scientist, Thermo Fisher Scientific. ORCID [0000-0002-8955-3300](https://orcid.org/0000-0002-8955-3300). Contact: nishikant.wase@gmail.com.

## Disclosure and disclaimer
The author is employed by Thermo Fisher Scientific. PeptidePapp is an independent personal project. It is not a Thermo Fisher Scientific product, and it was not supplied, reviewed, endorsed or approved by Thermo Fisher Scientific or any other company. Names of instruments and software (Orbitrap, Vanquish, Chromeleon and others) appear only to describe the data formats the tool reads. The software comes with no warranty.

## Research use only
The outputs support research work. Verify every result under your own validated procedures before it supports a regulated decision. The standardized report carries no personal-project credit, so you can issue it under your own organization's template.

## License
MIT, Copyright (c) 2026 Nishikant Wase. See `LICENSE`.

## Citation
If this software contributes to work you publish, please cite it as:

> Wase N (2026). PeptidePapp: Peptide Permeability (Papp) Data Analysis from LC-MS/MS Peak Areas. R package version 1.0.0.

In R, `citation("PeptidePapp")` prints the same entry, and `peptidepapp_about()` prints the author, disclosure and citation notice.

## Documentation
- `vignettes/PeptidePapp.Rmd`: Bioconductor-style vignette (`browseVignettes("PeptidePapp")` after installation).
- `docs/QuickStart` (md, docx, pdf): one-page start.
- `docs/Manual` (md, docx, pdf): full user manual.

## Known limitations
- Built for the apical to basal 96-well transwell design described in the Manual. Other plate layouts need changes in `read_protocol.R` and `map_wells.R`.
- PRM evidence needs the Bioconductor package rawrr and its .NET reader; it has been exercised with a simulated backend and needs checking on your instrument files.
- A PK assay type is planned and not part of this version.

### Toxicokinetic (TK) concentration-time analysis
`source("run_tk.R")` (two Browse dialogs) or `Rscript run_tk.R RawData.xlsx Manifest.xlsx --dil=3502:50 --response=area --model=linear --weighting=1/x2 --tol=35`. Input: a Chromeleon raw-data workbook (calibrators `CAL1-A` to `CAL12-B`, samples `<subject>_<hour>h` with an optional ` DIL50` or ` DIL100` suffix) and the LIMS shipping manifest. The Method sheet takes the extraction and LC-MS/MS text from `method_details.yml` (steps specific to the permeability preparation are left out and the sample transfer prints TBD). Output in `<study>_TK/`: `<study>_TK_concentrations.xlsx` in the sponsor layout (Concentration, Method, Information, Summary) with Time statistics, NCA, Calibration, Sample detail and Plots sheets, plus the figures as PNG. The script asks for the response (peak area or peak area ratio), the regression (linear or quadratic), the weighting (1/amount^2 or 1/response^2) and the tolerance (default 35% for the deviation from nominal, the LLOQ and the replicate %CV). The responses of the replicate standards (calibrator sets A and B) are averaged at each level and one regression is fitted to the level means; a replicate %CV above the tolerance fails the curve (`--cv-action=exclude` removes those levels instead; `--curve=interpolate|A|B|combined` are the alternatives). The calibration plot shows the equation and the weighted R^2, and the Plots sheet adds an internal-standard plot when the IS area CV exceeds 20% (`is_cv_limit`). The LLOQ is the lowest accepted level unless `--lloq=` is given.
