# PeptidePapp

Peptide permeability (Papp, apical to basal) analysis from an LC-MS/MS peak table and the client protocol workbook.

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
- `<study>_results_format.xlsx`: the Manifest layout with calculated concentration (yellow), Avg, SD, %CV and Comments, one row per well
- `<study>_report.docx`: standardized report (summary, methods from `method_details.yml`, calibration, replicates, run quality, notes).
- CSV copies of the main tables and PNG figures.

## PRM evidence (optional)
Give Thermo .raw files (`run_app.R` asks, or `evidence_files =`) to add the PRM trace, apex MS2 spectrum and an evidence PDF. Needs the Bioconductor package rawrr (see docs/Manual.md, section 10). No mzML conversion.

## How wells are mapped
Sample name = Custom ID (`1_3493269_0.33_Plate 1_1A`). The manifest gives LSN, plate and well. The LSN gives the peptide (Final Protocol). The plate map gives the side ("(apical)" or "(basal)") and a second check of the peptide. Apical well n pairs with basal well n (A-E, B-F, C-G, D-H). A `_reinj` suffix marks a re-injection of the same well; valid injections are averaged.

## Calibration options (settings.yml or the prompts in run_app.R)
| setting | values |
|---|---|
| response | `ratio` (analyte / internal standard) or `area` (peak area only, internal standard not used) |
| model | `auto`, `linear`, `quadratic`, `bilinear` |
| weighting | `none`, `1/x`, `1/x2` |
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
One function group per file in `R/`: `utils`, `settings`, `read_raw`, `read_protocol`, `map_wells`, `calibration`, `quantify`, `papp`, `checks`, `plots`, `write_compound_workbook`, `write_summary_workbook`, `write_report`, `run_pipeline`. `run_app.R` sources them. The folder also installs as an R package (`R CMD INSTALL .`).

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

> Wase N (2026). PeptidePapp: Peptide Permeability (Papp) Data Analysis from LC-MS/MS Peak Areas. R package version 0.1.0.

In R, `citation("PeptidePapp")` prints the same entry, and `peptidepapp_about()` prints the author, disclosure and citation notice.

## Documentation
- `vignettes/PeptidePapp.Rmd`: Bioconductor-style vignette (`browseVignettes("PeptidePapp")` after installation).
- `docs/QuickStart` (md, docx, pdf): one-page start.
- `docs/Manual` (md, docx, pdf): full user manual.

## Known limitations
- Built for the apical to basal 96-well transwell design described in the Manual. Other plate layouts need changes in `read_protocol.R` and `map_wells.R`.
- PRM evidence needs the Bioconductor package rawrr and its .NET reader; it has been exercised with a simulated backend and needs checking on your instrument files.
- A PK assay type is planned and not part of this version.
