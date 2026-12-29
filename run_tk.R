###############################################################################
# Toxicokinetic concentration-time analysis.
#
#   source("run_tk.R")                                        # two Browse dialogs
#   Rscript run_tk.R RawData.xlsx Manifest.xlsx               # or give the two files
#   Rscript run_tk.R RawData.xlsx Manifest.xlsx --dil=3502:50 --response=area --model=linear --weighting=1/x2 --tol=35
#
# Inputs: the Chromeleon raw-data workbook (calibrators CAL1-A ... CAL12-B, samples named <subject>_<hour>h with an optional
# " DIL50" or " DIL100" suffix) and the LIMS shipping manifest.
# --response=  area (default) or ratio (analyte area over internal standard area)
# --model=     linear (default) or quadratic
# --weighting= 1/x2 (1/amount squared, default) or 1/y2 (1/response squared)
# --tol=       acceptance limit for the deviation from nominal, the LLOQ and the replicate %CV (default 35, in percent)
# --cv-action= flag (default: a replicate %CV above the limit fails the curve) or exclude (those levels leave the fit)
# --curve=     average (default: responses of the replicate standards averaged per level, one regression), interpolate, A, B or combined
# --dil=       dilution factors by subject for samples whose name carries no DIL tag
# --lloq=      LLOQ in ng/mL (default: the lowest accepted level)
# Without these options the script asks for response, model, weighting and tolerance (Enter keeps the default).
# Output (in <study>_TK/): <study>_TK_concentrations.xlsx (Concentration, Method, Information, Summary, Time statistics, NCA,
# Calibration, Sample detail, Plots) and the figures as PNG.
#
# Author: Nishikant Wase, PhD (ORCID 0000-0002-8955-3300). Independent personal project. Research use only. MIT license.
###############################################################################

app_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  p <- if (length(a)) dirname(sub("^--file=", "", a[1])) else tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) || !nzchar(p) || !file.exists(file.path(p, "R"))) p <- getwd()
  normalizePath(p)
})
options(PeptidePapp.root = app_dir)
need <- c("dplyr", "tidyr", "ggplot2", "readxl", "openxlsx", "tibble", "scales", "stringr", "purrr", "yaml", "ggpubr")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { message("Installing missing packages: ", paste(miss, collapse = ", ")); install.packages(miss) }
suppressPackageStartupMessages(for (p in c("dplyr", "tidyr", "ggplot2", "openxlsx")) library(p, character.only = TRUE))
for (f in sort(list.files(file.path(app_dir, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

args <- commandArgs(TRUE)
opt <- function(k) { x <- grep(paste0("^--", k, "="), args, value = TRUE); if (length(x)) sub(paste0("^--", k, "="), "", x[1]) else NULL }
dil <- opt("dil"); lloq <- opt("lloq"); curve <- opt("curve"); resp <- opt("response"); species <- opt("species")
model <- opt("model"); wt <- opt("weighting"); tol <- opt("tol"); cva <- opt("cv-action")
args <- args[!grepl("^--", args)]
ask_file <- function(prompt) {
  cat(prompt, "\n"); f <- ""
  flt <- rbind(c("Excel workbook (*.xlsx)", "*.xlsx;*.xlsm;*.xls"), c("All files (*.*)", "*.*"))
  if (interactive()) f <- tryCatch({
    if (.Platform$OS.type == "windows") { r <- utils::choose.files(caption = sub("^Step [0-9] of [0-9]: ", "", prompt), filters = flt, multi = FALSE); if (length(r) && !is.na(r[1])) r[1] else "" }
    else file.choose()
  }, error = function(e) "")
  if (!nzchar(f)) f <- trimws(gsub("^['\"]|['\"]$", "", readline("  path: ")))
  if (!nzchar(f) || !file.exists(f)) stop("File not found: ", f)
  normalizePath(f)
}
raw_file <- if (length(args) >= 1) args[1] else ask_file("Step 1 of 2: select the Chromeleon raw-data workbook")
man_file <- if (length(args) >= 2) args[2] else ask_file("Step 2 of 2: select the LIMS shipping manifest")
ask_choice <- function(title, choices, default = 1) {
  cat("\n", title, "\n", sep = ""); for (i in seq_along(choices)) cat("  ", i, ". ", names(choices)[i], if (i == default) "  [default]" else "", "\n", sep = "")
  x <- trimws(readline("  choice (Enter = default): ")); k <- suppressWarnings(as.integer(x))
  unname(choices[if (is.na(k) || k < 1 || k > length(choices)) default else k])
}
interactive_opts <- interactive() && length(args) < 3
if (interactive_opts) {
  if (is.null(resp))  resp  <- ask_choice("Response for the calibration curve", c("Peak area only" = "area", "Peak area ratio (analyte / internal standard)" = "ratio"))
  if (is.null(model)) model <- ask_choice("Regression", c("Linear" = "linear", "Quadratic" = "quadratic"))
  if (is.null(wt))    wt    <- ask_choice("Weighting", c("1/amount^2 (1/x2)" = "1/x2", "1/response^2 (1/y2)" = "1/y2"))
  if (is.null(tol)) { x <- suppressWarnings(as.numeric(trimws(readline("\nTolerance for deviation from nominal and replicate %CV, in percent (Enter = 35): ")))); tol <- if (is.na(x)) 35 else x }
}
ov <- NULL
if (!is.null(dil)) { kv <- strsplit(strsplit(dil, ",")[[1]], ":"); ov <- setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1)) }
res <- run_tk(raw_file, man_file, dil_overrides = ov, curve_mode = if (is.null(curve)) "average" else curve, response = if (is.null(resp)) "area" else resp,
              model = if (is.null(model)) "linear" else model, weighting = if (is.null(wt)) "1/x2" else wt, tolerance = if (is.null(tol)) 0.35 else as.numeric(tol) / 100,
              cv_action = if (is.null(cva)) "flag" else cva,
              species = if (is.null(species)) NA_character_ else species, lloq = if (is.null(lloq)) NULL else as.numeric(lloq))
cat("\nWritten:\n  ", res$files[["workbook"]], "\n", sep = "")
