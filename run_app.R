###############################################################################
# Peptide permeability analysis: run this file.
#
#   source("run_app.R")                       # asks for the two files in a dialog or at the prompt
#   Rscript run_app.R raw.txt protocol.xlsx   # or give the two files on the command line
#   Rscript run_app.R raw.txt protocol.xlsx --pool-plan=JC_82026_pooling_plan.xlsx   # pooled samples
#
# Pooled samples: make the plan first with run_pooling.R (Mix1/Mix2 split and Pool_<plate>_<row> pools),
# inject the pools under those names, then give the plan here. Each pooled result is mapped back to its
# source well and multiplied by the plan's back-calculation factor (it replaces dil_apical / dil_basal).
#
# What you provide
#   1. the measured-compound file (Chromeleon peak table: txt, csv or xlsx)
#   2. the protocol workbook (Final Protocol, Plate Map, Manifest Concentration sheets)
# What you get (in <study>_output/)
#   <study>_by_compound.xlsx   one sheet per peptide: data, calibration curve, internal standard plot
#   <study>_Papp_summary.xlsx  summary, 4 apical and 4 basal replicates, calibration, checks
#   <study>_results_format.xlsx  Manifest layout with Concentrations (nM), Avg, SD, %CV, Comments
#   <study>_report.docx        standardized report
#
# Author: Nishikant Wase, PhD (ORCID 0000-0002-8955-3300). Independent personal project; not a
# Thermo Fisher Scientific product. Research use only. MIT license, see LICENSE.
#
# Every function lives in its own file under R/. This script sources them.
# Optional: settings.yml next to this file overrides the defaults (see inst/extdata/settings.yml),
# excluded_points.csv next to the raw file switches off calibrators of single peptides.
###############################################################################

app_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  p <- if (length(a)) dirname(sub("^--file=", "", a[1])) else tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) || !nzchar(p) || !file.exists(file.path(p, "R"))) p <- getwd()
  normalizePath(p)
})
options(PeptidePapp.root = app_dir)

need <- c("dplyr", "tidyr", "ggplot2", "ggpubr", "ggrepel", "readxl", "openxlsx", "yaml", "officer", "flextable", "scales", "tibble")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  message("Installing missing packages: ", paste(miss, collapse = ", "))
  install.packages(miss)
}
suppressPackageStartupMessages(for (p in c("dplyr", "tidyr", "ggplot2", "ggpubr")) library(p, character.only = TRUE))
for (f in sort(list.files(file.path(app_dir, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

pp_banner()

## ---- ask for the inputs ------------------------------------------------------------------------
args <- commandArgs(TRUE)
pool_arg <- grep("^--pool-plan=", args, value = TRUE)
args <- args[!grepl("^--pool-plan=", args)]
pool_plan <- if (length(pool_arg)) sub("^--pool-plan=", "", pool_arg[1]) else NULL
interactive_ok <- interactive()

ask_file <- function(prompt, filetypes) {
  cat(prompt, "\n")
  if (interactive_ok) {
    f <- tryCatch(file.choose(), error = function(e) "")
    if (nzchar(f)) return(normalizePath(f))
  }
  f <- trimws(gsub("^['\"]|['\"]$", "", readline("  path: ")))
  if (!file.exists(f)) stop("File not found: ", f)
  normalizePath(f)
}
ask_choice <- function(prompt, choices, default = 1) {
  if (!interactive_ok) return(choices[default])
  cat("\n", prompt, "\n", sep = "")
  for (i in seq_along(choices)) cat("  ", i, ") ", names(choices)[i] %||% choices[i], if (i == default) "   [default]" else "", "\n", sep = "")
  a <- trimws(readline("  choice (Enter for default): "))
  k <- suppressWarnings(as.integer(a))
  unname(choices[if (is.na(k) || k < 1 || k > length(choices)) default else k])
}

raw_file <- if (length(args) >= 1) args[1] else ask_file("Step 1 of 2: select the measured-compound file (txt, csv or xlsx)", "raw")
protocol_file <- if (length(args) >= 2) args[2] else ask_file("Step 2 of 2: select the protocol workbook (xlsx)", "protocol")

## optional pooling plan (written by run_pooling.R): from --pool-plan=, the settings, or asked here
if (is.null(pool_plan) && interactive_ok && length(args) < 3) {
  cat("\nOptional: the pooling plan (xlsx from run_pooling.R) if the wells were pooled before injection.\n")
  a <- trimws(gsub("^['\"]|['\"]$", "", readline("  path of the pooling plan (Enter if the samples were not pooled): ")))
  if (nzchar(a)) { if (!file.exists(a)) stop("File not found: ", a); pool_plan <- normalizePath(a) }
}

## optional PRM raw files (Thermo .raw): from the command line (4th argument on) or asked here
ev_files <- NULL
if (length(args) >= 4) ev_files <- args[4:length(args)] else if (interactive_ok) {
  cat("\nOptional: Thermo .raw files with the PRM acquisitions, for the peak and MS2 evidence.\n")
  if (.Platform$OS.type == "windows") {
    ev_files <- tryCatch(utils::choose.files(caption = "Select the Thermo .raw files (Cancel to skip)", filters = cbind("Thermo raw (*.raw)", "*.raw"), multi = TRUE), error = function(e) character())
  } else {
    a <- trimws(readline("  paths of .raw files separated by commas (Enter to skip): "))
    ev_files <- if (nzchar(a)) trimws(strsplit(a, ",")[[1]]) else character()
  }
  if (length(ev_files) == 0) ev_files <- NULL
}

settings_file <- file.path(app_dir, "settings.yml")
if (!file.exists(settings_file)) settings_file <- NULL
base <- load_settings(settings_file)

ov <- list()
if (interactive_ok && length(args) < 3) {
  cat("\nCalibration options (press Enter to keep the defaults from the settings)\n")
  ov$response <- ask_choice("Response used for the curve:",
                            c("Analyte / internal standard area ratio" = "ratio", "Peak area only (internal standard not used)" = "area"),
                            default = match(base$response, c("ratio", "area")))
  ov$model <- ask_choice("Regression model:",
                         c("Auto (linear, quadratic if justified)" = "auto", "Linear" = "linear", "Quadratic" = "quadratic", "Bilinear (two segments)" = "bilinear"),
                         default = match(base$model, c("auto", "linear", "quadratic", "bilinear")))
  wchoices <- c("1/x^2" = "1/x2", "1/x" = "1/x", "None" = "none")
  ov$weighting <- ask_choice("Weighting:", wchoices,
                             default = match(c("1/x2", "1/x", "none")[match(base$weight_pow, c(2, 1, 0))], unname(wchoices)))
  ov$papp_basis <- ask_choice("Headline Papp basis (both are always written):",
                              c("Peak area (mass balance)" = "area", "Concentration (dose C0)" = "conc"),
                              default = match(base$papp_basis, c("area", "conc")))
  ov$sheet_plots <- ask_choice("Figures on each compound sheet:",
                               c("Calibration curve, bias plot and internal standard plot" = "all", "Calibration curve and bias plot only" = "calibration,bias",
                                 "Calibration curve only" = "calibration", "Internal standard plot only" = "istd", "None (data only)" = "none"), default = 1)
  ov$sheet_plots <- strsplit(ov$sheet_plots, ",")[[1]]
  ask_num <- function(prompt, default) { a <- suppressWarnings(as.numeric(trimws(readline(paste0("  ", prompt, " [", default, "]: "))))); if (is.na(a)) default else a }
  cat("\nAcceptance criteria (Enter keeps the value in brackets)\n")
  ov$tol_std  <- ask_num("Tolerance, % deviation from theoretical, all levels", 100 * base$tol_std) / 100
  ov$tol_lloq <- ask_num("Tolerance at the lowest level (%)", 100 * base$tol_lloq) / 100
  ov$tol_cv   <- ask_num("%CV limit between replicate standards of a level", 100 * (base$tol_cv %||% 0.30)) / 100
  ov$min_levels <- ask_num("Minimum number of levels in the curve", base$min_levels)
  ov$min_frac   <- ask_num("Minimum % of standards present in the curve", 100 * base$min_frac) / 100
  d <- trimws(readline(paste0("\nOutput folder (Enter for ", file.path(getwd(), "<study>_output"), "): ")))
  out_dir <- if (nzchar(d)) d else NULL
} else out_dir <- if (length(args) >= 3) args[3] else NULL
if (!is.null(ev_files) && !exists("out_dir")) out_dir <- NULL

res <- do.call(run_pipeline, c(list(raw_file = raw_file, protocol_file = protocol_file, out_dir = out_dir,
                                    settings_file = settings_file, evidence_files = ev_files, pool_plan = pool_plan), ov))
