# Workbook with one sheet per peptide -------------------------------------------------------------
# Layout follows the Chromeleon view: header row, units row, "MS Quantitation Peak" row, peptide
# row, then data from row 5. Rows are RB, MB, MB/IS, blanks, the calibration standards of the peptide's mix and the apical and
# basal wells of that peptide. Columns A-L come from the raw export (injection, name, type, level, vial position, plate, volume, RT, areas,
# theoretical amount), the rest is calculated here: area ratio, dilution, concentration from our curve before and after the
# dilution, relative deviation, status and comment. The Chromeleon Amount, Concentration and RF columns are not reported.
# The calibration curve and the internal standard plot sit to the right of the data.

#' @noRd
sheet_rows <- function(dat, quant, curves, an, settings, protocol = NULL) {
  d <- dat %>% filter(analyte == an, own_row) %>% arrange(inj_no)
  cv <- curves[[an]]
  d$calc <- NA_real_; d$calc_final <- NA_real_; d$status <- NA_character_
  if (!is.null(quant)) {
    q <- quant %>% filter(analyte == an)
    j <- match(paste(d$inj_no, d$name), paste(q$inj_no, q$name))
    ok <- !is.na(j)
    d$calc[ok] <- q$conc_meas[j[ok]]; d$calc_final[ok] <- q$conc[j[ok]]; d$status[ok] <- q$flag[j[ok]]
  }
  if (!is.null(cv)) {
    s <- std_status(cv$data); j <- match(d$inj_no, s$inj_no)
    is_std <- d$cls == "STD" & !is.na(j)
    d$calc[is_std] <- s$backcalc[j[is_std]]; d$calc_final[is_std] <- s$backcalc[j[is_std]]
    d$status[is_std] <- as.character(s$status[j[is_std]])
    d$status[is_std & !is.na(s$excl_reason[j]) ] <- paste0("Excluded: ", s$excl_reason[j[is_std & !is.na(s$excl_reason[j])]])
  }
  # theoretical amount and relative deviation: calibration standards only (samples have no theoretical amount)
  d$theo_sheet <- ifelse(d$cls == "STD", d$theo, NA_real_)
  d$reldev <- ifelse(d$cls == "STD" & is.finite(d$calc_final) & is.finite(d$theo_sheet) & d$theo_sheet > 0,
                     100 * (d$calc_final - d$theo_sheet) / d$theo_sheet, NA_real_)
  d$dil_sheet <- ifelse(d$cls == "SAMPLE", ifelse(d$side %in% "APICAL", settings$dil_apical, settings$dil_basal), NA_real_)
  if ("dil" %in% names(d)) d$dil_sheet <- ifelse(d$cls == "SAMPLE" & is.finite(d$dil), d$dil, d$dil_sheet)   # pooled wells carry the plan factor
  d$ratio <- ifelse(is.finite(d$area) & is.finite(d$istd_area) & d$istd_area > 0, d$area / d$istd_area, NA_real_)
  # well location exactly as in the raw export (Vial column, for example R:A10 or B:E1)
  d$well_loc <- ifelse(!is.na(d$vial) & nzchar(d$vial), d$vial, NA_character_)
  d$plate_sheet <- ifelse(d$cls == "SAMPLE", d$plate, NA_integer_)
  d$comment <- vapply(seq_len(nrow(d)), function(i)
    paste(c(if (isTRUE(d$empty_well[i])) "Empty Well", if (isTRUE(d$reinj[i])) "Re-injection",
            if ("pool" %in% names(d) && !is.na(d$pool[i])) paste0(if (isTRUE(d$pool_other[i])) "Pool crosstalk " else "Pooled in ", d$pool[i]),
            if (!is.na(d$raw_comment[i]) && nzchar(d$raw_comment[i])) d$raw_comment[i]), collapse = "; "), character(1))
  d$comment[d$comment == ""] <- NA_character_
  d
}


# Method sheet ------------------------------------------------------------------------------------
# One long table (Section, Item, Value) built from method_details.yml plus what the run itself knows
# (regression, weighting, acceptance limits, dilutions). Blank items print as "TBD".

#' @noRd
method_table <- function(settings, protocol = NULL, curve_tbl = NULL, dat = NULL) {
  mf <- settings$method_file %||% pp_extdata("method_details.yml")
  md <- if (!is.null(mf) && nzchar(mf) && file.exists(mf)) yaml::read_yaml(mf) else list()
  txt <- function(x) {
    if (is.null(x) || !length(x)) return("TBD")
    x <- paste(unlist(x), collapse = "; "); x <- trimws(x)
    if (!nzchar(x) || is.na(x) || grepl("^\\[", x)) "TBD" else x
  }
  rows <- list(); sec <- NULL
  S <- function(name) { sec <<- name; rows[[length(rows) + 1]] <<- data.frame(Section = name, Item = "", Value = "", kind = "head", stringsAsFactors = FALSE) }
  R <- function(item, value) rows[[length(rows) + 1]] <<- data.frame(Section = sec, Item = item, Value = txt(value), kind = "row", stringsAsFactors = FALSE)
  st <- md$study %||% list(); sp <- md$sample_prep %||% list(); lc <- md$lcms %||% list(); ld <- md$lcms_detail %||% list()
  sd <- md$standards %||% list(); ep <- md$extraction_protocol %||% list(); as_ <- md$assay %||% list()

  S("Study")
  R("Study", settings$study_id %||% st$study_id); R("Analyst", st$analyst); R("Assay", paste0("Peptide permeability, ", as_$direction %||% "apical to basolateral"))
  R("Transport buffer", as_$transport_buffer); R("Peptides", if (!is.null(protocol)) paste(protocol$peptides$analyte, collapse = ", ") else "")

  S("Sample extraction")
  R("Calibrator matrix", sp$calibrator_matrix); R("Apical diluent", sp$apical_diluent)
  R("Internal standard", sp$internal_standard); R("Extraction", sp$quench_or_extraction)
  R("Centrifugation", sp$centrifugation); R("Injection plate", sp$injection_plate)
  R("Reconstitution", sp$reconstitution); R("Injection volume (uL)", sp$injection_volume_uL)
  R("Calibration standards", sd$mix_procedure)
  if (length(sd$levels_nM)) R("Calibration levels (nM)", paste(paste0(names(sd$levels_nM), " = ", unlist(sd$levels_nM)), collapse = ", "))
  for (i in seq_along(sd$dilution_scheme)) R(paste0("Dilution step ", i), sd$dilution_scheme[[i]])
  if (length(ep$reagents)) R("Reagents", ep$reagents)
  for (i in seq_along(ep$steps)) R(paste0("Step ", i), ep$steps[[i]])

  S("LC-MS/MS")
  R("LC system", lc$lc_system); R("Column", lc$column); R("Column temperature", lc$column_temp_C)
  R("Mobile phase A", lc$mobile_phase_A); R("Mobile phase B", lc$mobile_phase_B); R("Flow", lc$flow_mL_min)
  R("Gradient", lc$gradient); R("Injection volume", lc$injection_uL); R("Autosampler temperature", lc$autosampler_temp_C)
  R("Workflow", ld$workflow)
  if (length(ld$loading)) R("Sample loading", paste0(names(ld$loading), " = ", unlist(ld$loading), collapse = ", "))
  if (length(ld$trap_wash)) R("Trap wash", paste0(names(ld$trap_wash), " = ", unlist(ld$trap_wash), collapse = ", "))
  if (length(ld$needle_wash)) R("Needle wash", paste0(names(ld$needle_wash), " = ", unlist(ld$needle_wash), collapse = ", "))
  R("Equilibration", ld$equilibration)
  R("Mass spectrometer", lc$ms_instrument); R("Ion source", lc$ion_source); R("Polarity", lc$polarity)
  R("Acquisition mode", lc$acquisition_mode); R("Source settings", lc$source_settings)
  if (length(ld$ms)) for (k in names(ld$ms)) R(gsub("_", " ", k), ld$ms[[k]])
  R("Acquisition software", lc$acquisition_software); R("Processing software", lc$processing_software)
  w <- fmt_window(lcms_window(if (is.null(dat)) data.frame() else dat, suppressWarnings(as.numeric(ld$run_time_min))))
  if (!is.null(w)) {
    R("LC-MS analysis start", w[["start"]]); R("LC-MS analysis end", paste0(w[["end"]], " (last injection start plus the ", ld$run_time_min, " min run)"))
    R("LC-MS analysis span", w[["span"]])
  } else R("LC-MS analysis dates", st$lcms_run_dates)

  S("Data processing")
  R("Response", lc$response_definition %||% settings$response)
  R("Regression", paste0(settings$model, ", weighting ", weight_label(settings)))
  R("Acceptance", paste0("standards within ", 100 * settings$tol_std, "% of nominal (LLOQ ", 100 * (settings$tol_lloq %||% settings$tol_std), "%), level CV within ",
                         100 * settings$tol_cv, "%, at least ", settings$min_levels, " levels and ", 100 * settings$min_frac, "% of standards retained"))
  R("Dilution factors", paste0("apical ", settings$dil_apical, "x, basolateral ", settings$dil_basal, "x"))
  do.call(rbind, rows)
}

#' @noRd
write_method_sheet <- function(wb, settings, protocol, curve_tbl, dat = NULL, sheet = "Method", mt = NULL) {
  if (is.null(mt)) mt <- method_table(settings, protocol, curve_tbl, dat)
  addWorksheet(wb, sheet)
  writeData(wb, sheet, "Method", startRow = 1, startCol = 1)
  addStyle(wb, sheet, createStyle(textDecoration = "bold", fontSize = 14), rows = 1, cols = 1)
  r <- 3; wrap <- createStyle(wrapText = TRUE, valign = "top"); hd <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9")
  for (i in seq_len(nrow(mt))) {
    if (mt$kind[i] == "head") {
      if (i > 1) r <- r + 1
      writeData(wb, sheet, mt$Section[i], startRow = r, startCol = 1); addStyle(wb, sheet, hd, rows = r, cols = 1:3, gridExpand = TRUE)
    } else {
      writeData(wb, sheet, mt$Item[i], startRow = r, startCol = 2); writeData(wb, sheet, mt$Value[i], startRow = r, startCol = 3)
      addStyle(wb, sheet, wrap, rows = r, cols = 2:3, gridExpand = TRUE)
    }
    r <- r + 1
  }
  # gradient table
  mf <- settings$method_file %||% pp_extdata("method_details.yml")
  md <- if (!is.null(mf) && nzchar(mf) && file.exists(mf)) yaml::read_yaml(mf) else list()
  g <- md$lcms_detail$gradient
  if (length(g)) {
    gd <- do.call(rbind, lapply(g, function(z) data.frame(`Time (min)` = z$time_min, `Flow (uL/min)` = z$flow_uL_min, `% B` = z$percent_B, check.names = FALSE)))
    r <- r + 1
    writeData(wb, sheet, "Gradient table", startRow = r, startCol = 1); addStyle(wb, sheet, hd, rows = r, cols = 1:3, gridExpand = TRUE)
    writeData(wb, sheet, gd, startRow = r + 1, startCol = 2, headerStyle = createStyle(textDecoration = "bold"))
  }
  setColWidths(wb, sheet, cols = 1:3, widths = c(20, 28, 120))
  freezePane(wb, sheet, firstActiveRow = 3)
  pageSetup(wb, sheet, orientation = "landscape", fitToWidth = 1, fitToHeight = 0)
  invisible(wb)
}

# Calibration summary and PRM evidence on one sheet ---------------------------------------------------

#' @noRd
prm_evidence_df <- function(evidence) {
  if (is.null(evidence) || is.null(evidence$table) || !nrow(evidence$table)) return(NULL)
  evidence$table %>% transmute(Peptide = analyte, `Raw file` = raw_file, Role = role, `Precursor m/z` = precursor_mz, z = charge,
                               `MS2 scans` = n_scans, Detected = detected, `Apex scan` = apex_scan, `Apex RT (min)` = apex_rt_min,
                               `FWHM (min)` = fwhm_min, `Points across peak` = points_across_peak, `Apex intensity (sum)` = apex_sum_intensity,
                               `Area (sum, counts*min)` = area_sum, `Fragments (m/z)` = fragments, `Cosine vs standard` = cosine_vs_standard)
}

#' @noRd
write_calibration_sheet <- function(wb, curve_tbl, evidence, settings, sheet = "Calibration & PRM") {
  addWorksheet(wb, sheet)
  hd <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "bottom"); ttl <- createStyle(textDecoration = "bold", fontSize = 12)
  writeData(wb, sheet, "Calibration curve summary", startRow = 1, startCol = 1); addStyle(wb, sheet, ttl, rows = 1, cols = 1)
  r <- 2
  if (!is.null(curve_tbl) && nrow(curve_tbl)) {
    ct <- curve_tbl %>% transmute(Peptide = analyte, Model = model, Weighting = weighting, Equation = equation, `Weighted R2` = weighted_R2,
                                  `Standards injected` = n_std, `Standards excluded` = n_excluded, Levels = n_levels,
                                  `Max level CV %` = max_level_CV, LLOQ = LLOQ, ULOQ = ULOQ, Unit = unit,
                                  Acceptance = ifelse(curve_ok, "Passed", "Failed"))
    writeData(wb, sheet, ct, startRow = r, headerStyle = hd)
    addStyle(wb, sheet, createStyle(numFmt = "0.0000"), rows = (r + 1):(r + nrow(ct)), cols = 5, gridExpand = TRUE, stack = TRUE)
    addStyle(wb, sheet, createStyle(numFmt = "0.0"), rows = (r + 1):(r + nrow(ct)), cols = 9, gridExpand = TRUE, stack = TRUE)
    r <- r + nrow(ct) + 2
  } else { writeData(wb, sheet, "No calibration curve could be built.", startRow = r); r <- r + 2 }
  writeData(wb, sheet, "PRM evidence", startRow = r, startCol = 1); addStyle(wb, sheet, ttl, rows = r, cols = 1)
  ev <- prm_evidence_df(evidence)
  if (!is.null(ev)) {
    writeData(wb, sheet, ev, startRow = r + 1, headerStyle = hd)
    rr <- (r + 2):(r + 1 + nrow(ev))
    addStyle(wb, sheet, createStyle(numFmt = "0.0000"), rows = rr, cols = 4, gridExpand = TRUE, stack = TRUE)
    addStyle(wb, sheet, createStyle(numFmt = "0.00"), rows = rr, cols = c(9, 10), gridExpand = TRUE, stack = TRUE)
    addStyle(wb, sheet, createStyle(numFmt = "0.000"), rows = rr, cols = 15, gridExpand = TRUE, stack = TRUE)
  } else writeData(wb, sheet, "Not generated: no Thermo .raw files were supplied for this run.", startRow = r + 1)
  setColWidths(wb, sheet, cols = 1:15, widths = c(12, 28, 20, 44, 12, 11, 11, 10, 12, 10, 10, 14, 14, 50, 12))
  pageSetup(wb, sheet, orientation = "landscape", fitToWidth = 1, fitToHeight = 0)
  invisible(wb)
}

#' @noRd
write_compound_workbook <- function(dat, quant, curves, protocol, settings, file, plot_dir = tempfile("plots"), evidence_plots = NULL,
                                    unit = settings$conc_unit, na_text = "n.a.", curve_tbl = NULL, evidence = NULL) {
  library(openxlsx)
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  wb <- createWorkbook()
  st_head <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "bottom")
  st_unit <- createStyle(fgFill = "#EDEDED")
  st_bold <- createStyle(textDecoration = "bold")
  fmt <- c(rt = "0.00", area = "0", istd_area = "0", ratio = "0.0000", theo_sheet = "General", dil_sheet = "0",
           calc = "0.00", calc_final = "0.00", reldev = "0.00")
  heads <- c("Inj. No.", "Injection Name", "Type", "Level", "Well Location", "Plate", "Injection Volume", "RT", "Area", "ISTD Area",
             "Area Ratio", "Theo. Amt", "DIL factor", "Calc. Conc. (before dilution)", "Final Conc. (after dilution)",
             "Rel. Dev. %", "Status", "Comment")
  unitrow <- c("No.", "Selected Peak:", "", "", "Pos'n", "", "\u00b5L", "min", "counts*min", "counts*min", "", unit, "", unit, unit, "%", "", "")
  ncol_ <- length(heads)
  order_ <- unique(c(protocol$peptides$analyte[protocol$peptides$analyte %in% dat$analyte], setdiff(unique(dat$analyte), protocol$peptides$analyte)))
  summary_rows <- list()

  # first two sheets: the method, then the calibration summary and PRM evidence
  if (is.null(curve_tbl)) curve_tbl <- curve_table(curves, settings)
  write_method_sheet(wb, settings, protocol, curve_tbl, dat)
  write_calibration_sheet(wb, curve_tbl, evidence, settings)

  for (an in order_) {
    d <- sheet_rows(dat, quant, curves, an, settings, protocol); n <- nrow(d); r0 <- 5
    addWorksheet(wb, an)
    out <- data.frame(d$inj_no, d$name, d$type, d$level, d$well_loc, d$plate_sheet, d$inj_vol, d$rt, d$area, d$istd_area, d$ratio,
                      d$theo_sheet, d$dil_sheet, d$calc, d$calc_final, d$reldev, d$status, d$comment, stringsAsFactors = FALSE)
    writeData(wb, an, rbind(heads), startRow = 1, colNames = FALSE)
    writeData(wb, an, rbind(unitrow), startRow = 2, colNames = FALSE)
    writeData(wb, an, rbind(c(rep("", 7), rep("MS Quantitation Peak", 4), rep("", ncol_ - 11))), startRow = 3, colNames = FALSE)
    writeData(wb, an, rbind(c(rep("", 7), rep(an, 4), rep("", ncol_ - 11))), startRow = 4, colNames = FALSE)
    if (n) {
      writeData(wb, an, out, startRow = r0, colNames = FALSE)
      nacols <- c(rt = 8, area = 9, istd_area = 10)
      for (k in names(nacols)) for (i in which(is.na(d[[k]])))
        writeData(wb, an, na_text, startCol = nacols[[k]], startRow = r0 + i - 1, colNames = FALSE)
      colmap <- c(rt = 8, area = 9, istd_area = 10, ratio = 11, theo_sheet = 12, dil_sheet = 13, calc = 14, calc_final = 15, reldev = 16)
      for (k in names(fmt)) addStyle(wb, an, createStyle(numFmt = fmt[[k]]), rows = r0:(r0 + n - 1), cols = colmap[[k]], stack = TRUE)
    }
    addStyle(wb, an, st_head, rows = 1, cols = 1:ncol_, gridExpand = TRUE)
    addStyle(wb, an, st_unit, rows = 2:4, cols = 1:ncol_, gridExpand = TRUE, stack = TRUE)
    setColWidths(wb, an, cols = 1:ncol_, widths = c(8, 34, 20, 7, 12, 7, 11, 8, 12, 12, 11, 11, 10, 18, 18, 11, 26, 24))
    freezePane(wb, an, firstActiveRow = r0, firstActiveCol = 3)

    # curve summary and plots
    pc <- ncol_ + 2
    cv <- curves[[an]]
    lab <- c("Calibration model", "Equation", "Weighted R2", "LLOQ / ULOQ", "Standards used / injected", "Curve acceptance")
    val <- if (is.null(cv)) c("No curve", "", "", "", "", "") else c(
      paste0(cv$model, ", weighting ", weight_label(settings)), curve_equation(cv),
      formatC(fit_r2(cv$fit), digits = 4, format = "f"),
      paste0(cv$lloq, " / ", cv$uloq, " ", unit),
      paste0(sum(!cv$data$excluded), " / ", nrow(cv$data)),
      if (cv$ok) "Passed" else "Failed (see Status column)")
    writeData(wb, an, data.frame(lab, val), startCol = pc, startRow = 1, colNames = FALSE)
    addStyle(wb, an, st_bold, rows = 1:6, cols = pc, stack = TRUE)
    setColWidths(wb, an, cols = pc:(pc + 1), widths = c(26, 34))
    sp <- settings$sheet_plots
    row_next <- 8
    panels <- intersect(c("curve", "bias"), c(calibration = "curve", bias = "bias")[sp])
    if (!is.null(cv) && length(panels)) {
      f1 <- file.path(plot_dir, paste0("cal_", gsub("[^A-Za-z0-9]", "_", an), ".png"))
      w1 <- if (length(panels) == 2) 8 else 4.5
      save_png(plot_calibration_one(cv, settings, panels = if (length(panels) == 2) c("curve", "bias") else panels), f1, width = w1, height = 3.6)
      insertImage(wb, an, f1, startCol = pc, startRow = row_next, width = w1, height = 3.6)
      row_next <- row_next + 20
    }
    if ("istd" %in% sp) {
      f2 <- file.path(plot_dir, paste0("istd_", gsub("[^A-Za-z0-9]", "_", an), ".png"))
      save_png(plot_istd(d, settings, title = paste0(an, ": internal standard signal")), f2, width = 8, height = 3.4)
      insertImage(wb, an, f2, startCol = pc, startRow = row_next, width = 8, height = 3.4)
      row_next <- row_next + 19
    }
    ev <- evidence_plots[[an]]
    if (!is.null(ev)) for (k in intersect(c("xic", "ms2"), sp)) {
      insertImage(wb, an, ev[[k]], startCol = pc, startRow = row_next, width = 8, height = if (k == "xic") 3.4 else 3.6)
      row_next <- row_next + 19
    }
  }
  saveWorkbook(wb, file, overwrite = TRUE)
  if (drop_missing_parts(file)) pp_msg("Removed references to missing package parts from ", basename(file))
  invisible(file)
}

# Some openxlsx builds list package parts that they never write, which can make Excel offer to
# repair the file. This removes only references to missing parts and leaves a complete file alone.
#' @noRd
drop_missing_parts <- function(path) {
  td <- tempfile("xlsxfix"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
  utils::unzip(path, exdir = td)
  read1 <- function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  changed <- FALSE
  for (f in list.files(td, pattern = "\\.rels$", recursive = TRUE, all.files = TRUE, full.names = TRUE)) {
    x <- read1(f); base <- dirname(dirname(f))
    for (e in regmatches(x, gregexpr("<Relationship [^>]*/>", x))[[1]]) {
      tg <- sub('.*Target="([^"]*)".*', "\\1", e)
      if (grepl('TargetMode="External"', e, fixed = TRUE)) next
      p <- if (startsWith(tg, "/")) file.path(td, sub("^/", "", tg)) else file.path(base, tg)
      if (!file.exists(p)) { x <- sub(e, "", x, fixed = TRUE); changed <- TRUE }
    }
    writeLines(x, f, useBytes = TRUE)
  }
  ct <- file.path(td, "[Content_Types].xml"); x <- read1(ct)
  for (e in regmatches(x, gregexpr("<Override [^>]*/>", x))[[1]]) {
    p <- file.path(td, sub("^/", "", sub('.*PartName="([^"]*)".*', "\\1", e)))
    if (!file.exists(p)) { x <- sub(e, "", x, fixed = TRUE); changed <- TRUE }
  }
  writeLines(x, ct, useBytes = TRUE)
  if (changed) {
    out <- normalizePath(path); old <- setwd(td); on.exit(setwd(old), add = TRUE)
    unlink(out)
    files <- c("[Content_Types].xml", setdiff(list.files(".", recursive = TRUE, all.files = TRUE), "[Content_Types].xml"))
    utils::zip(out, files, flags = "-r9Xq")
  }
  invisible(changed)
}
