###############################################################################
# Pooling plan for a pooled Papp run: run this file before the bench work.
#
#   source("run_pooling.R")                          # asks for the protocol workbook
#   Rscript run_pooling.R protocol.xlsx [out_dir]    # or give it on the command line
#
# What it does
#   1. splits the peptides into Mix1 and Mix2 so that no two peptides in a mix have +4 precursors
#      inside the m/z window (and, if set, no +15.995 Da oxidation overlap)
#   2. plans one pool per mix per plate row (Pool_<plate>_<row>, rows A-D apical, E-H basal)
#   3. writes <study>_pooling/<study>_pooling_plan.xlsx: bench worksheet, pool summary, calibrators,
#      mixes, and a back-fill template
# Inject each pool under its pool name (for example Pool_1_A), then run run_app.R with
#   --pool-plan=<study>_pooling_plan.xlsx  (or answer Yes at the pooling question and browse for the plan).
#
# Volumes, pre-dilutions and the calibrator dilution come from settings.yml (pool_* keys, dil_apical,
# dil_basal) and can be changed at the prompts. Steps after extraction are not fixed by the plan.
###############################################################################

app_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  p <- if (length(a)) dirname(sub("^--file=", "", a[1])) else tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(p) || !nzchar(p) || !file.exists(file.path(p, "R"))) p <- getwd()
  normalizePath(p)
})
options(PeptidePapp.root = app_dir)

need <- c("dplyr", "tidyr", "readxl", "openxlsx", "yaml", "tibble")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  message("Installing missing packages: ", paste(miss, collapse = ", "))
  install.packages(miss)
}
suppressPackageStartupMessages(library(dplyr))
for (f in sort(list.files(file.path(app_dir, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

args <- commandArgs(TRUE)
interactive_ok <- interactive()

protocol_file <- if (length(args) >= 1) normalizePath(args[1]) else {
  cat("Select the protocol workbook (xlsx)\n")
  f <- if (interactive_ok) tryCatch(file.choose(), error = function(e) "") else ""
  if (!nzchar(f)) f <- trimws(gsub("^['\"]|['\"]$", "", readline("  path: ")))
  if (!file.exists(f)) stop("File not found: ", f)
  normalizePath(f)
}

settings_file <- file.path(app_dir, "settings.yml")
if (!file.exists(settings_file)) settings_file <- NULL
base <- load_settings(settings_file)

ov <- list()
out_dir <- if (length(args) >= 2) args[2] else NULL
if (interactive_ok && length(args) < 2) {
  ask_num <- function(prompt, default) {
    a <- suppressWarnings(as.numeric(trimws(readline(paste0("  ", prompt, " [", default, "]: ")))))
    if (is.na(a)) default else a
  }
  cat("\nPooling options (Enter keeps the value in brackets)\n")
  ov$pool_charge        <- ask_num("Precursor charge used to compare peptides", base$pool_charge %||% 4)
  ov$pool_tol_mz        <- ask_num("m/z window: peptides closer than this go to different mixes", base$pool_tol_mz %||% 2)
  ov$dil_apical         <- ask_num("Apical pre-dilution before pooling (x)", base$dil_apical %||% 100)
  ov$dil_basal          <- ask_num("Basal pre-dilution before pooling (x)", base$dil_basal %||% 1)
  ov$pool_vol_apical_uL <- ask_num("Volume per apical well into the pool (uL)", base$pool_vol_apical_uL %||% 50)
  ov$pool_vol_basal_uL  <- ask_num("Volume per basal well into the pool (uL)", base$pool_vol_basal_uL %||% 50)
  ov$pool_n_loads       <- ask_num("Number of loads to extract the whole pool", base$pool_n_loads %||% 1)
  ov$pool_calibrator_uL <- ask_num("Calibrator volume per point (uL)", base$pool_calibrator_uL %||% 50)
  ov$pool_calibrator_dilution <- ask_num("Calibrator dilution to match the pools (x)", base$pool_calibrator_dilution %||% 1)
  d <- trimws(readline("\nOutput folder (Enter for <study>_pooling): "))
  if (nzchar(d)) out_dir <- d
}

res <- do.call(run_pooling, c(list(protocol_file = protocol_file, out_dir = out_dir, settings_file = settings_file), ov))
