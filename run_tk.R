###############################################################################
# Toxicokinetic concentration-time analysis.
#
#   source("run_tk.R")                                        # two Browse dialogs
#   Rscript run_tk.R RawData.xlsx Manifest.xlsx               # or give the two files
#   Rscript run_tk.R RawData.xlsx Manifest.xlsx --dil=3502:50,3503:50 --lloq=10 --curve=interpolate --response=area --species=Rat
#
# Inputs: the Chromeleon raw-data workbook (calibrators CAL1-A ... CAL12-B, samples named <subject>_<hour>h with an optional
# " DIL50" or " DIL100" suffix) and the LIMS shipping manifest.
# --dil=      dilution factors by subject for samples whose name carries no DIL tag
# --lloq=     LLOQ in ng/mL (default: the level that keeps the blank at or below 20% of the standard)
# --curve=    interpolate (default), A, B or combined
# --response= area (default) or ratio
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
need <- c("dplyr", "tidyr", "ggplot2", "readxl", "openxlsx", "tibble", "scales", "stringr", "purrr", "yaml")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { message("Installing missing packages: ", paste(miss, collapse = ", ")); install.packages(miss) }
suppressPackageStartupMessages(for (p in c("dplyr", "tidyr", "ggplot2", "openxlsx")) library(p, character.only = TRUE))
for (f in sort(list.files(file.path(app_dir, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

args <- commandArgs(TRUE)
opt <- function(k) { x <- grep(paste0("^--", k, "="), args, value = TRUE); if (length(x)) sub(paste0("^--", k, "="), "", x[1]) else NULL }
dil <- opt("dil"); lloq <- opt("lloq"); curve <- opt("curve"); resp <- opt("response"); species <- opt("species")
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
ov <- NULL
if (!is.null(dil)) { kv <- strsplit(strsplit(dil, ",")[[1]], ":"); ov <- setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1)) }
res <- run_tk(raw_file, man_file, dil_overrides = ov, curve_mode = if (is.null(curve)) "interpolate" else curve, response = if (is.null(resp)) "area" else resp,
              species = if (is.null(species)) NA_character_ else species, lloq = if (is.null(lloq)) NULL else as.numeric(lloq))
cat("\nWritten:\n  ", res$files[["workbook"]], "\n", sep = "")
