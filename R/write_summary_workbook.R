# Summary workbook ---------------------------------------------------------------------------------
# Sheets: Summary (one row per peptide), Replicates (4 apical and 4 basal wells per peptide with
# dilutions, mean, SD, %CV and Papp), Calibration, Standards, Run checks, Well map, Pooling (pooled runs only), Notes.

#' @noRd
papp_formula_text <- function(P, settings) {
  c(sprintf("Area basis: fraction transported = Rb*Vb / (Rb*Vb + Ra*Va); Papp = fraction * Va / (t * A)"),
    sprintf("Concentration basis: Papp = (Cb * Vb / t) / (A * C0)"),
    "R = analyte / internal standard peak-area ratio multiplied by the dilution factor; C = back-calculated concentration multiplied by the dilution factor.",
    sprintf("Va = %s mL (apical), Vb = %s mL (basal), t = %s s (%s min), A = %s cm2, C0 = %s nM (%s uM nominal dose, mode '%s').",
            P$Va, P$Vb, P$t_s, settings$incubation_min, P$area, P$C0_nominal_nM, P$dose_uM, settings$c0_mode),
    sprintf("Dilution factors: apical %sx, basal %sx%s. Apical well n is paired with basal well n (A-E, B-F, C-G, D-H).", P$dil_apical, P$dil_basal,
            if (isTRUE(P$pooled)) " (back-calculation factors of the pool plan)" else ""),
    pooling_text(P$pooling),
    sprintf("Wells with flag matching '%s' are left out of the Papp calculation. Papp is reported in 1e-6 cm/s.", settings$drop_flags))
}

#' @noRd
write_summary_workbook <- function(papp, curves, curve_tbl, protocol, dat, checks, istd_tbl, blank_tbl, off_tbl,
                                   settings, file, study = "", excl_used = tibble::tibble(), evidence = NULL) {
  library(openxlsx)
  wb <- createWorkbook()
  st_h  <- createStyle(textDecoration = "bold", fgFill = "#1F4E78", fontColour = "white", wrapText = TRUE, valign = "center", halign = "center", border = "bottom")
  st_m  <- createStyle(textDecoration = "bold", fgFill = "#DDEBF7")
  st_t  <- createStyle(textDecoration = "bold", fontSize = 13)
  st_w  <- createStyle(wrapText = TRUE, valign = "top")
  st_err <- createStyle(fgFill = "#F8CBAD"); st_warn <- createStyle(fgFill = "#FFE699")
  P <- papp$params; pep <- protocol$peptides
  rp <- papp$reps; sm <- papp$summary
  basis_lab <- if (identical(settings$papp_basis, "conc")) "concentration" else "peak-area"

  ## ---- Summary
  S <- sm %>% left_join(pep %>% select(group, analyte, lsn, MW_Da), by = "analyte") %>% arrange(group)
  Sout <- S %>% transmute(
    Group = group, Peptide = analyte, LSN = lsn, `MW (Da)` = MW_Da,
    `Pairs` = n_pairs, `Valid (area)` = n_valid_area, `Valid (conc)` = n_valid_conc, `Basal < LLOQ` = n_BLQ_basal,
    `Apical conc, mean (nM)` = apical_conc_mean, `Basal conc, mean (nM)` = basal_conc_mean,
    `% transported` = pct_transported, `Recovery (%)` = recovery_pct,
    `Papp area, mean` = Papp_area_mean, `Papp area, SD` = Papp_area_SD, `Papp area, %CV` = Papp_area_CV,
    `Papp conc, mean` = Papp_conc_mean, `Papp conc, SD` = Papp_conc_SD, `Papp conc, %CV` = Papp_conc_CV,
    `Papp upper limit (basal < LLOQ)` = Papp_upper, Class = class)
  addWorksheet(wb, "Summary")
  writeData(wb, "Summary", paste0(study, "  Peptide permeability, apical to basal. Papp in 1e-6 cm/s. Headline basis: ", basis_lab, "."), startRow = 1)
  addStyle(wb, "Summary", st_t, rows = 1, cols = 1)
  writeData(wb, "Summary", Sout, startRow = 3, headerStyle = st_h)
  n <- nrow(Sout)
  numfmt <- function(cols, f) addStyle(wb, "Summary", createStyle(numFmt = f), rows = 4:(3 + n), cols = cols, gridExpand = TRUE, stack = TRUE)
  numfmt(9:10, "#,##0.0"); numfmt(11, "0.000"); numfmt(12, "0.0"); numfmt(c(13, 14, 16, 17, 19), "0.000"); numfmt(c(15, 18), "0.0")
  hl <- if (identical(settings$papp_basis, "conc")) 16:18 else 13:15
  addStyle(wb, "Summary", st_m, rows = 4:(3 + n), cols = hl, gridExpand = TRUE, stack = TRUE)
  setColWidths(wb, "Summary", cols = 1:ncol(Sout), widths = c(7, 11, 10, 10, 7, 9, 9, 9, 14, 14, 12, 11, 11, 11, 11, 11, 11, 11, 16, 18))
  setRowHeights(wb, "Summary", rows = 3, heights = 48)
  freezePane(wb, "Summary", firstActiveRow = 4, firstActiveCol = 3)
  writeData(wb, "Summary", rbind(papp_formula_text(P, settings)), startRow = 5 + n, colNames = FALSE)
  for (i in seq_along(papp_formula_text(P, settings))) writeData(wb, "Summary", papp_formula_text(P, settings)[i], startRow = 5 + n + i - 1, colNames = FALSE)

  ## ---- Replicates
  hdr <- c("Group", "Peptide", "Rep", "Apical well", "Basal well", "Apical response (A/IS)", "Apical DIL", "Apical conc (nM, DIL-corrected)",
           "Basal response (A/IS)", "Basal DIL", "Basal conc (nM)", "Apical flag", "Basal flag", "% transported",
           "Papp area (1e-6 cm/s)", "Papp conc (1e-6 cm/s)", "Recovery (%)", "Notes")
  rows <- list(); style_rows <- list(); r <- 2
  msd <- function(x, f) { x <- x[is.finite(x)]; if (length(x) == 0) NA_real_ else if (f == "m") mean(x) else if (f == "s") (if (length(x) > 1) sd(x) else NA_real_) else NA_real_ }
  for (an in S$analyte) {
    z <- rp %>% filter(analyte == an) %>% arrange(rep)
    g <- pep$group[match(an, pep$analyte)]
    body <- tibble::tibble(g, an, z$rep, z$well_APICAL, z$well_BASAL, z$response_APICAL, z$dil_APICAL, z$conc_APICAL,
                           z$response_BASAL, z$dil_BASAL, z$conc_BASAL, z$flag_APICAL, z$flag_BASAL, z$pct_transported,
                           z$Papp_area_cm_s * 1e6, z$Papp_conc_cm_s * 1e6, z$recovery_pct,
                           trimws(paste(ifelse(is.na(z$note_APICAL) | !nzchar(z$note_APICAL), "", paste0("Apical: ", z$note_APICAL)), ifelse(is.na(z$note_BASAL) | !nzchar(z$note_BASAL), "", paste0("Basal: ", z$note_BASAL)))))
    names(body) <- hdr
    nc <- c(6, 8, 9, 11, 14, 15, 16, 17)
    mk <- function(lab, f) { x <- as.list(rep(NA, length(hdr))); names(x) <- hdr; x[[1]] <- g; x[[2]] <- an; x[[3]] <- lab
      for (k in nc) { v <- body[[k]]; x[[k]] <- if (f == "cv") { m <- msd(v, "m"); s <- msd(v, "s"); if (is.finite(m) && is.finite(s) && m != 0) 100 * s / m else NA_real_ } else msd(v, f) }
      tibble::as_tibble(lapply(x, function(u) if (length(u) == 0) NA else u)) }
    stat <- dplyr::bind_rows(mk("Mean", "m"), mk("SD", "s"), mk("%CV", "cv"))
    stat[] <- lapply(stat, function(col) if (is.logical(col)) as.numeric(col) else col)
    body[] <- lapply(body, function(col) if (is.logical(col)) as.numeric(col) else col)
    body[[18]][!nzchar(body[[18]])] <- NA
    # keep column types aligned
    stat[[3]] <- as.character(stat[[3]]); body[[3]] <- as.character(body[[3]])
    for (k in c(4, 5, 12, 13, 18)) { stat[[k]] <- as.character(stat[[k]]); body[[k]] <- as.character(body[[k]]) }
    blk <- dplyr::bind_rows(body, stat)
    rows[[length(rows) + 1]] <- blk
    style_rows[[length(style_rows) + 1]] <- list(start = r, n = nrow(body))
    r <- r + nrow(blk)
  }
  R <- dplyr::bind_rows(rows)
  addWorksheet(wb, "Replicates")
  writeData(wb, "Replicates", R, startRow = 1, headerStyle = st_h)
  setRowHeights(wb, "Replicates", rows = 1, heights = 48)
  for (sr in style_rows) {
    stat_rows <- (sr$start + sr$n):(sr$start + sr$n + 2)
    addStyle(wb, "Replicates", st_m, rows = stat_rows, cols = 1:length(hdr), gridExpand = TRUE, stack = TRUE)
    if (sr$n > 0) {
      bd <- createStyle(border = "bottom", borderStyle = "thin")
      addStyle(wb, "Replicates", bd, rows = sr$start + sr$n + 2, cols = 1:length(hdr), gridExpand = TRUE, stack = TRUE)
    }
    # percent CV row: one decimal
    addStyle(wb, "Replicates", createStyle(numFmt = "0.0"), rows = sr$start + sr$n + 2, cols = c(6, 8, 9, 11, 14, 15, 16, 17), gridExpand = TRUE, stack = TRUE)
  }
  tot <- nrow(R)
  addStyle(wb, "Replicates", createStyle(numFmt = "0.0000"), rows = 2:(tot + 1), cols = c(6, 9), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "Replicates", createStyle(numFmt = "#,##0.00"), rows = 2:(tot + 1), cols = c(8, 11), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "Replicates", createStyle(numFmt = "0.0000"), rows = 2:(tot + 1), cols = c(14, 15, 16), gridExpand = TRUE, stack = TRUE)
  addStyle(wb, "Replicates", createStyle(numFmt = "0.0"), rows = 2:(tot + 1), cols = 17, gridExpand = TRUE, stack = TRUE)
  # re-apply one-decimal format on the %CV rows (stacked styles apply in order)
  for (sr in style_rows) addStyle(wb, "Replicates", createStyle(numFmt = "0.0"), rows = sr$start + sr$n + 2, cols = c(6, 8, 9, 11, 14, 15, 16, 17), gridExpand = TRUE, stack = FALSE)
  setColWidths(wb, "Replicates", cols = 1:length(hdr), widths = c(7, 11, 6, 9, 9, 13, 8, 16, 13, 8, 12, 14, 14, 12, 13, 13, 11, 40))
  freezePane(wb, "Replicates", firstActiveRow = 2, firstActiveCol = 4)

  ## ---- Calibration, Standards
  addWorksheet(wb, "Calibration")
  ct <- curve_tbl %>% transmute(Peptide = analyte, Model = model, Intercept = intercept, Slope = slope, Quadratic = quad,
                                `Weighted R2` = weighted_R2, `Standards` = n_std, `Excluded` = n_excluded, `Analyst excluded` = n_user_excluded,
                                Levels = n_levels, `Thin curve` = thin, `Max level %CV` = max_level_CV, LLOQ, ULOQ, Unit = unit, `Curve passed` = curve_ok, Equation = equation)
  writeData(wb, "Calibration", ct, headerStyle = st_h); setColWidths(wb, "Calibration", cols = 1:ncol(ct), widths = c(11, 10, 11, 11, 11, 11, 9, 9, 10, 8, 9, 11, 8, 8, 6, 10, 46))
  freezePane(wb, "Calibration", firstActiveRow = 2, firstActiveCol = 2)
  addWorksheet(wb, "Standards")
  sd_ <- std_status(dplyr::bind_rows(lapply(curves, `[[`, "data")))
  st <- sd_ %>% transmute(Peptide = analyte, `Inj.` = inj_no, Name = name, Nominal = nominal, Area = area, `ISTD area` = istd_area,
                          Response = response, `Back-calc` = backcalc, `Bias (%)` = bias_pct, Status = as.character(status), `Analyst reason` = excl_reason) %>%
    arrange(factor(Peptide, levels = S$analyte), `Inj.`)
  writeData(wb, "Standards", st, headerStyle = st_h); setColWidths(wb, "Standards", cols = 1:ncol(st), widths = c(11, 7, 16, 9, 11, 11, 11, 11, 10, 18, 24))
  freezePane(wb, "Standards", firstActiveRow = 2)

  ## ---- Run checks
  addWorksheet(wb, "Run checks")
  writeData(wb, "Run checks", "Internal standard", startRow = 1); addStyle(wb, "Run checks", st_t, rows = 1, cols = 1)
  isum <- tibble::tibble(Item = c("Median internal standard area", "Injections outside limits", "Lower limit (fraction of median)", "Upper limit (fraction of median)"),
                         Value = c(round(istd_tbl$median_istd[1]), sum(istd_tbl$istd_flag), settings$istd_low, settings$istd_high))
  writeData(wb, "Run checks", isum, startRow = 2, headerStyle = st_h)
  r1 <- 8
  writeData(wb, "Run checks", "Blank carry-over", startRow = r1); addStyle(wb, "Run checks", st_t, rows = r1, cols = 1)
  writeData(wb, "Run checks", blank_tbl %>% transmute(Peptide = analyte, `Blank peaks` = n_blank_peaks, `Largest blank area` = max_blank_area, `Injection` = worst_blank,
                                                       `Lowest standard area` = lloq_area, `Blank / lowest standard (%)` = blank_pct_of_lloq, Flag = blank_flag), startRow = r1 + 1, headerStyle = st_h)
  r2 <- r1 + nrow(blank_tbl) + 4
  writeData(wb, "Run checks", "Background in other peptides' wells", startRow = r2); addStyle(wb, "Run checks", st_t, rows = r2, cols = 1)
  writeData(wb, "Run checks", off_tbl %>% transmute(Peptide = analyte, Wells = n_wells, `With peak` = n_peak, `Median area` = offtarget_median_area, `Max area` = offtarget_max_area,
                                                     `Own apical median` = own_median_area_APICAL, `Own basal median` = own_median_area_BASAL, `Basal / background` = basal_over_offtarget, Flag = offtarget_flag),
            startRow = r2 + 1, headerStyle = st_h)
  setColWidths(wb, "Run checks", cols = 1:9, widths = c(30, 16, 18, 26, 20, 22, 20, 18, 8))

  ## ---- Well map
  addWorksheet(wb, "Well map")
  wm <- dat %>% filter(cls == "SAMPLE", own_row) %>% arrange(group, plate, well_col, well_row, inj_no) %>%
    transmute(Group = group, Peptide = analyte, LSN = lsn, Plate = plate, Well = well, Side = side, Replicate = rep, `Custom ID / sample name` = name,
              `Inj.` = inj_no, `DIL` = dil, Area = area, `ISTD area` = istd_area, Response = response)
  writeData(wb, "Well map", wm, headerStyle = st_h); setColWidths(wb, "Well map", cols = 1:ncol(wm), widths = c(7, 11, 10, 7, 7, 9, 9, 38, 7, 6, 10, 11, 11))
  freezePane(wb, "Well map", firstActiveRow = 2)

  ## ---- PRM evidence (only when raw files were given)
  if (!is.null(evidence) && nrow(evidence$table)) {
    addWorksheet(wb, "PRM evidence")
    ev <- evidence$table %>% transmute(Peptide = analyte, `Raw file` = raw_file, Role = role, `Precursor m/z` = precursor_mz, z = charge,
                                       `MS2 scans` = n_scans, Detected = detected, `Apex scan` = apex_scan, `Apex RT (min)` = apex_rt_min,
                                       `FWHM (min)` = fwhm_min, `Points across peak` = points_across_peak, `Apex intensity (sum)` = apex_sum_intensity,
                                       `Area (sum, counts*min)` = area_sum, `Fragments (m/z)` = fragments, `Cosine vs standard` = cosine_vs_standard)
    writeData(wb, "PRM evidence", ev, headerStyle = st_h)
    setColWidths(wb, "PRM evidence", cols = 1:ncol(ev), widths = c(11, 28, 9, 12, 5, 9, 9, 9, 11, 10, 10, 14, 14, 50, 12))
    addStyle(wb, "PRM evidence", createStyle(numFmt = "0.0000"), rows = 2:(nrow(ev) + 1), cols = 4, gridExpand = TRUE)
    addStyle(wb, "PRM evidence", createStyle(numFmt = "0.00"), rows = 2:(nrow(ev) + 1), cols = c(9, 10), gridExpand = TRUE)
    addStyle(wb, "PRM evidence", createStyle(numFmt = "0.000"), rows = 2:(nrow(ev) + 1), cols = 15, gridExpand = TRUE)
    freezePane(wb, "PRM evidence", firstActiveRow = 2, firstActiveCol = 2)
  }

  ## ---- Pooling (only when the samples were pooled)
  if (isTRUE(P$pooled)) {
    pt <- pooling_tables(papp, dat, curves)
    addWorksheet(wb, "Pooling")
    writeData(wb, "Pooling", "Pooled samples: pool result x factor = well result", startRow = 1); addStyle(wb, "Pooling", st_t, rows = 1, cols = 1)
    tx <- pooling_text(P$pooling)
    for (i in seq_along(tx)) writeData(wb, "Pooling", tx[i], startRow = 1 + i, colNames = FALSE)
    r0 <- length(tx) + 3
    writeData(wb, "Pooling", pt$wells, startRow = r0, headerStyle = st_h)
    if (nrow(pt$wells)) addStyle(wb, "Pooling", createStyle(numFmt = "0.000"), rows = r0 + seq_len(nrow(pt$wells)), cols = c(7, 8, 9, 10), gridExpand = TRUE)
    r1 <- r0 + nrow(pt$wells) + 3
    writeData(wb, "Pooling", "Crosstalk: peaks of a peptide in a pool where it was not placed", startRow = r1); addStyle(wb, "Pooling", st_t, rows = r1, cols = 1)
    if (nrow(pt$crosstalk)) writeData(wb, "Pooling", pt$crosstalk, startRow = r1 + 1, headerStyle = st_h)
    else writeData(wb, "Pooling", "None: no peptide gave a peak in a pool it was not placed in.", startRow = r1 + 1)
    setColWidths(wb, "Pooling", cols = 1:11, widths = c(12, 12, 9, 7, 7, 8, 14, 14, 14, 18, 16))
    freezePane(wb, "Pooling", firstActiveRow = r0 + 1)
  }

  ## ---- Notes
  addWorksheet(wb, "Notes")
  writeData(wb, "Notes", "Checks and notes from the analysis", startRow = 1); addStyle(wb, "Notes", st_t, rows = 1, cols = 1)
  ck <- checks %>% transmute(Severity = severity, Check = check, Peptide = analyte, Detail = detail)
  writeData(wb, "Notes", ck, startRow = 2, headerStyle = st_h)
  if (nrow(ck)) {
    addStyle(wb, "Notes", st_err,  rows = 2 + which(ck$Severity == "error"),   cols = 1:4, gridExpand = TRUE)
    addStyle(wb, "Notes", st_warn, rows = 2 + which(ck$Severity == "warning"), cols = 1:4, gridExpand = TRUE)
    addStyle(wb, "Notes", st_w, rows = 3:(2 + nrow(ck)), cols = 4, stack = TRUE)
  }
  rr <- 5 + nrow(ck)
  writeData(wb, "Notes", "Calculation", startRow = rr); addStyle(wb, "Notes", st_t, rows = rr, cols = 1)
  for (i in seq_along(papp_formula_text(P, settings))) writeData(wb, "Notes", papp_formula_text(P, settings)[i], startRow = rr + i, colNames = FALSE)
  rr <- rr + length(papp_formula_text(P, settings)) + 2
  writeData(wb, "Notes", "Calibration", startRow = rr); addStyle(wb, "Notes", st_t, rows = rr, cols = 1)
  cal_lines <- c(sprintf("Model '%s', weighting %s, response = %s.", settings$model, weight_label(settings), if (identical(settings$response, "area")) "peak area" else "analyte / internal standard area ratio"),
                 sprintf("Standards accepted within +/-%s%% of theoretical (+/-%s%% at the lowest standard); replicate standards of a level within %s%% CV. Failing standards are dropped one at a time while at least %s levels and %s%% of the standards remain; a curve passes with at least that many levels and fraction.",
                         100 * settings$tol_std, 100 * settings$tol_lloq, if (is.na(settings$tol_cv %||% NA)) "no" else 100 * settings$tol_cv, settings$min_levels, 100 * settings$min_frac),
                 sprintf("Nominal amounts from the '%s' (%s).", if (identical(settings$theo_source, "protocol")) "protocol level list" else "Theo. Amt column of the export", settings$conc_unit))
  for (i in seq_along(cal_lines)) writeData(wb, "Notes", cal_lines[i], startRow = rr + i, colNames = FALSE)
  if (nrow(excl_used)) {
    rr <- rr + length(cal_lines) + 2
    writeData(wb, "Notes", "Calibrators excluded by the analyst", startRow = rr); addStyle(wb, "Notes", st_t, rows = rr, cols = 1)
    writeData(wb, "Notes", excl_used, startRow = rr + 1, headerStyle = st_h)
  }
  setColWidths(wb, "Notes", cols = 1:4, widths = c(11, 52, 14, 110))

  saveWorkbook(wb, file, overwrite = TRUE)
  if (drop_missing_parts(file)) pp_msg("Removed references to missing package parts from ", basename(file))
  invisible(file)
}
