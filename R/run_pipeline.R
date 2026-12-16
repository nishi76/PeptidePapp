# Whole pipeline in one call -----------------------------------------------------------------------

#' Run the permeability analysis
#' @param raw_file measured compounds (Chromeleon peak table: txt, csv or xlsx)
#' @param protocol_file client protocol workbook (Final Protocol, Plate Map, Manifest Concentration)
#' @param out_dir output folder (created)
#' @param settings_file optional YAML with settings (see inst/extdata/settings.yml)
#' @param evidence_files optional Thermo .raw files with the PRM acquisitions; adds the PRM trace, MS2 spectrum and evidence PDF
#' @param pool_plan optional pooling plan (the xlsx written by run_pooling(), or its bench table). When given, injections
#'   named after a pool (Pool_1_A ...) are mapped back to the source well of every peptide in the pool and multiplied by
#'   the plan's back-calculation factor, which replaces dil_apical and dil_basal for those wells. Also read from
#'   settings key pool_plan.
#' @param ... settings overrides, e.g. response = "area", model = "bilinear", weighting = "1/x"
#' @return invisible list with all result tables and the paths of the files written
#' @export
run_pipeline <- function(raw_file, protocol_file, out_dir = NULL, settings_file = NULL, evidence_files = NULL, pool_plan = NULL, ...) {
  s <- load_settings(settings_file, ...)
  pool_src <- pool_plan %||% s$pool_plan
  if (is.character(pool_src) && (!nzchar(pool_src) || is.na(pool_src))) pool_src <- NULL
  pp <- if (!is.null(pool_src)) read_pool_plan(pool_src) else NULL
  s$pool_plan_tbl <- pp
  study <- s$study_id %||% guess_study_id(protocol_file, raw_file)
  if (is.null(out_dir)) out_dir <- paste0(study, "_output")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out <- function(f) file.path(out_dir, f)
  if (is.null(s$exclude_file) || !file.exists(s$exclude_file)) {         # also look next to the raw file
    alt <- file.path(dirname(raw_file), basename(s$exclude_file %||% "excluded_points.csv"))
    s$exclude_file <- if (file.exists(alt)) alt else NA_character_
  }

  if (!is.null(pp)) pp_msg("   pooling plan: ", length(unique(pp$pool)), " pools, ", nrow(pp), " wells")
  pp_msg("1/7 reading files")
  raw <- read_raw_peaks(raw_file)
  s$conc_unit <- raw$unit
  prot <- read_protocol(protocol_file)

  pp_msg("2/7 mapping injections to wells and peptides")
  mp <- map_injections(raw$data, prot, s)
  s$pooling <- pooling_summary(mp$dat, pp)
  if (isTRUE(s$pooling$used)) pp_msg("   pooled run: ", s$pooling$n_injected, " of ", s$pooling$n_pools, " pools injected, factors apical ",
                                     s$pooling$factor_apical, "x, basal ", s$pooling$factor_basal, "x")
  dat <- prepare_responses(mp$dat, s)
  ex <- apply_exclusions(dat, s$exclude_file); dat <- ex$dat

  pp_msg("3/7 calibration (", s$model, ", weighting ", weight_label(s), ", response ", s$response, ")")
  curves <- build_curves(dat %>% filter(cls == "STD", is.finite(nominal)), s)
  curve_tbl <- curve_table(curves, s)
  if (!length(curves)) warning("No calibration curve could be built. Injections by class: ",
                               paste(names(table(dat$cls)), table(dat$cls), sep = " = ", collapse = ", "),
                               ". Check the standard names (CAL n, Mix1_CAL n, CAL n-r) and the Level and Theo. Amt columns.", call. = FALSE)

  pp_msg("4/7 quantifying wells and calculating Papp")
  quant <- quantify_all(dat, curves)
  if (!nrow(quant)) stop("No assay wells were matched to peptides. Check the Manifest and Plate Map sheets against the sample names.")
  papp <- compute_papp(quant, curves, prot, s)

  pp_msg("5/7 run checks")
  istd <- istd_check(dat, s); blank <- blank_check(dat, curves, s); off <- offtarget_check(dat, quant)
  checks <- collect_checks(mp$checks, curve_tbl, istd, blank, off, quant, papp, curves)

  ev <- NULL
  if (length(evidence_files)) {
    pp_msg("5b/7 PRM evidence from Thermo raw files")
    plot_dir0 <- file.path(out_dir, "figures"); dir.create(plot_dir0, showWarnings = FALSE)
    ev <- tryCatch(withCallingHandlers(evidence_run(evidence_files, prot, s, out_dir, plot_dir0, study = study, raw_data = raw$data),
                     error = function(e) options(PeptidePapp.last_stack = paste(utils::head(rev(vapply(sys.calls(), function(cl) substr(paste(deparse(cl, nlines = 1L), collapse = ""), 1, 90), "")), 7), collapse = "\n   "))),
                   error = function(e) {
                     m <- conditionMessage(e)
                     if (grepl("rawrr.exe", m, fixed = TRUE)) m <- paste0(m, "\nRun rawrr::installRawrrExe() once (accept the licence), then run the app again. The report was written without the PRM evidence.")
                     st <- getOption("PeptidePapp.last_stack"); if (!is.null(st)) m <- paste0(m, "\nWhere it failed (innermost first):\n   ", st)
                     warning("PRM evidence not written: ", m, call. = FALSE); NULL })
  }

  pp_msg("6/7 writing workbooks")
  f_comp <- out(paste0(study, "_by_compound.xlsx")); f_sum <- out(paste0(study, "_Papp_summary.xlsx")); f_rep <- out(paste0(study, "_report.docx"))
  plot_dir <- file.path(out_dir, "figures"); dir.create(plot_dir, showWarnings = FALSE)
  write_compound_workbook(dat, quant, curves, prot, s, f_comp, plot_dir = plot_dir, evidence_plots = ev$sheet_plots,
                          curve_tbl = curve_tbl, evidence = ev)
  write_summary_workbook(papp, curves, curve_tbl, prot, dat, checks, istd, blank, off, s, f_sum, study = study, excl_used = ex$used, evidence = ev)
  f_fmt <- out(paste0(study, "_results_format.xlsx"))
  if (!isFALSE(s$formatted_output)) tryCatch(write_formatted_results(papp, dat, prot, s, f_fmt), error = function(e) { warning("Formatted results workbook not written: ", conditionMessage(e), call. = FALSE); f_fmt <<- NULL })
  utils::write.csv(papp$reps, out("papp_by_replicate.csv"), row.names = FALSE)
  utils::write.csv(papp$summary, out("papp_summary.csv"), row.names = FALSE)
  utils::write.csv(curve_tbl, out("curve_summary.csv"), row.names = FALSE)
  utils::write.csv(checks, out("checks.csv"), row.names = FALSE)
  if (isTRUE(s$pooling$used)) { pt <- pooling_tables(papp, dat, curves)
    utils::write.csv(pt$wells, out("pooled_wells.csv"), row.names = FALSE)
    if (nrow(pt$crosstalk)) utils::write.csv(pt$crosstalk, out("pool_crosstalk.csv"), row.names = FALSE) }
  save_png(plot_papp_bar(papp, s), file.path(plot_dir, "papp_summary.png"), 6, 4.5)
  save_png(plot_calibration_grid(curves, s, "curve"), file.path(plot_dir, "calibration_curves.png"), 10, 7)
  save_png(plot_istd(istd, s), file.path(plot_dir, "istd_signal.png"), 9, 4)

  files <- c(by_compound = f_comp, summary = f_sum)
  if (!is.null(f_fmt) && file.exists(f_fmt)) files <- c(files, results_format = f_fmt)
  if (!is.null(ev)) files <- c(files, prm_evidence = ev$pdf)
  if (isTRUE(s$make_report)) {
    pp_msg("7/7 writing the Word report")
    ok <- tryCatch({ write_report(f_rep, papp, curves, curve_tbl, prot, dat, checks, istd, blank, off, s, study = study,
                                  excl_used = ex$used, plot_dir = plot_dir, raw_file = raw_file, protocol_file = protocol_file, evidence = ev); TRUE },
                   error = function(e) { warning("Report not written: ", conditionMessage(e)); FALSE })
    if (ok) files <- c(files, report = f_rep)
  }
  cat("\nPapp summary (10^-6 cm/s, ", if (identical(s$papp_basis, "conc")) "concentration" else "peak-area", " basis)\n", sep = "")
  print(as.data.frame(papp$summary %>% transmute(analyte, valid = if (identical(s$papp_basis, "conc")) n_valid_conc else n_valid_area,
                                                 Papp = signif(Papp_mean, 3), SD = signif(Papp_SD, 3), CV_pct = round(Papp_CV, 1), class)), row.names = FALSE)
  cat("\nChecks: ", sum(checks$severity == "error"), " errors, ", sum(checks$severity == "warning"), " warnings, ", sum(checks$severity == "note"), " notes (see Notes sheet)\n", sep = "")
  cat("\nFiles written to ", normalizePath(out_dir), ":\n", paste0("  ", basename(files), collapse = "\n"), "\n", sep = "")
  invisible(list(settings = s, raw = raw, protocol = prot, dat = dat, curves = curves, curve_tbl = curve_tbl, quant = quant,
                 papp = papp, checks = checks, evidence = ev, files = files))
}
