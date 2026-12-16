# Word report ---------------------------------------------------------------------------------------
# Built with officer and flextable. The method text comes from method_details.yml (shipped in
# inst/extdata, or the file named in settings$method_file); everything the analysis knows is filled in
# automatically.

# Table with column widths worked out from the content: a column is never narrower than its longest word (so "Peptide" and
# "AMY5421" do not break), the remaining width goes to the columns that want it, and the font shrinks when the minimum widths
# do not fit on the page. `size` is the starting font size in points, `width` the table width in inches.
#' @noRd
ft_std <- function(df, size = 8, width = 6.5) {
  df[] <- lapply(df, as.character)
  df[] <- lapply(df, function(x) { x[is.na(x)] <- ""; x })
  words <- function(x) unlist(strsplit(x, "[ /]+"))
  longest_word <- function(x) { w <- nchar(words(x)); if (length(w)) max(w) else 0 }
  need <- function(sz) {
    cw <- sz * 0.0082; pad <- 0.11
    mn <- vapply(seq_along(df), function(j) max(longest_word(names(df)[j]) * 1.08, longest_word(df[[j]]), 2) * cw + pad, 0)
    dm <- vapply(seq_along(df), function(j) max(longest_word(names(df)[j]) * 1.08, min(max(nchar(df[[j]]), 0), 38), 2) * cw + pad, 0)
    list(mn = mn, dm = pmax(dm, mn))
  }
  sz <- size; nd <- need(sz)
  while (sum(nd$mn) > width && sz > 5.5) { sz <- sz - 0.5; nd <- need(sz) }
  if (sum(nd$dm) <= width) {
    w <- nd$dm + (width - sum(nd$dm)) * nd$dm / sum(nd$dm)
  } else if (sum(nd$mn) <= width) {
    extra <- nd$dm - nd$mn; w <- nd$mn + (width - sum(nd$mn)) * extra / max(sum(extra), 1e-9)
  } else w <- nd$mn / sum(nd$mn) * width
  ft <- flextable::flextable(df)
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::fontsize(ft, size = sz, part = "all")
  ft <- flextable::padding(ft, padding.left = 2.5, padding.right = 2.5, padding.top = 2, padding.bottom = 2, part = "all")
  ft <- flextable::set_table_properties(ft, layout = "fixed")
  ft <- flextable::width(ft, j = seq_along(df), width = w)
  ft <- flextable::align(ft, align = "left", part = "all")
  flextable::valign(ft, valign = "top", part = "body")
}

#' @noRd
fmt_num <- function(x, d = 3) ifelse(is.finite(x), formatC(x, digits = d, format = "g"), "")
#' @noRd
fmt_fix <- function(x, d = 1) ifelse(is.finite(x), formatC(x, digits = d, format = "f"), "")

#' @noRd
write_report <- function(file, papp, curves, curve_tbl, protocol, dat, checks, istd_tbl, blank_tbl, off_tbl,
                         settings, study = "STUDY", excl_used = tibble::tibble(), plot_dir = tempfile("rplots"),
                         raw_file = "", protocol_file = "", evidence = NULL) {
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  mf <- settings$method_file %||% pp_extdata("method_details.yml")
  md <- if (nzchar(mf) && file.exists(mf)) yaml::read_yaml(mf) else list()
  P <- papp$params; sm <- papp$summary; pep <- protocol$peptides
  nz <- function(x, alt = "TBD") if (is.null(x) || length(x) == 0 || is.na(x[1]) || !nzchar(as.character(x[1]))) alt else as.character(x[1])
  basis_lab <- if (identical(settings$papp_basis, "conc")) "concentration basis" else "peak-area basis"

  doc <- officer::read_docx()
  H1 <- function(t) doc <<- officer::body_add_par(doc, t, style = "heading 1")
  H2 <- function(t) doc <<- officer::body_add_par(doc, t, style = "heading 2")
  PAR <- function(t) doc <<- officer::body_add_par(doc, t, style = "Normal")
  TAB <- function(df, ...) { doc <<- flextable::body_add_flextable(doc, ft_std(df, ...)); doc <<- officer::body_add_par(doc, "", style = "Normal") }
  IMG <- function(p, name, w = 6.5, h = 4) {
    f <- file.path(plot_dir, name); save_png(p, f, width = w, height = h)
    doc <<- officer::body_add_img(doc, f, width = w, height = h)
  }
  CAP <- function(t) doc <<- officer::body_add_par(doc, t, style = "Normal")

  ## ---- cover page, approval page, table of contents
  rp <- md$report %||% list()
  CTR <- function(t, size = 11, bold = FALSE, color = "#000000", before = 0, after = 0) {
    doc <<- officer::body_add_fpar(doc, officer::fpar(officer::ftext(t, officer::fp_text(font.size = size, bold = bold, color = color, font.family = "Times New Roman")),
                                                      fp_p = officer::fp_par(text.align = "center", padding.top = before, padding.bottom = after)))
  }
  LEFT <- function(t, size = 11, bold = FALSE, color = "#000000", before = 0, after = 0) {
    doc <<- officer::body_add_fpar(doc, officer::fpar(officer::ftext(t, officer::fp_text(font.size = size, bold = bold, color = color, font.family = "Times New Roman")),
                                                      fp_p = officer::fp_par(text.align = "left", padding.top = before, padding.bottom = after)))
  }
  BRK <- function() doc <<- officer::body_add_break(doc)
  doc_title <- nz(rp$title, "Peptide Permeability Assay (Papp) by LC-MS/MS")
  logo <- settings$logo_file %||% rp$logo_file
  if (!is.null(logo) && !is.na(logo) && nzchar(logo) && !file.exists(logo) && file.exists(pp_extdata(logo))) logo <- pp_extdata(logo)
  if (!is.null(logo) && !is.na(logo) && nzchar(logo) && file.exists(logo)) {
    lw <- as.numeric(rp$logo_width_in %||% 2.2); ratio <- 0.5
    if (grepl("\\.png$", logo, ignore.case = TRUE)) { b <- readBin(logo, "raw", 24); ratio <- sum(as.integer(b[21:24]) * 256^(3:0)) / sum(as.integer(b[17:20]) * 256^(3:0)) }
    doc <- officer::body_add_img(doc, logo, width = lw, height = lw * ratio)
  } else LEFT(nz(rp$company, "Thermo Fisher Scientific"), size = 18, bold = TRUE, color = "#C8102E")
  for (i in 1:6) CTR("")
  CTR("Data Report", 11, TRUE)
  if (nzchar(nz(rp$report_number, ""))) CTR(rp$report_number, 11, TRUE, before = 4)
  CTR(doc_title, 11, TRUE, before = 18)
  CTR(paste0("Study ", study, if (nzchar(nz(md$study$client, ""))) paste0(" for ", md$study$client) else ""), 11, TRUE, before = 4)
  for (i in 1:5) CTR("")
  CTR(paste0("by ", nz(rp$company, "Thermo Fisher Scientific")), 10, TRUE)
  for (ln in unlist(rp$lab_lines)) CTR(ln, 10, TRUE, before = 4)
  for (i in 1:4) CTR("")
  CTR(paste0("Document Date:  ", format(Sys.Date(), "%d %b %Y")), 10, TRUE)
  for (i in 1:2) CTR("")
  CTR("Confidentiality Statement", 8, TRUE, before = 12, after = 4)
  doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(nz(rp$confidentiality,
      paste0("The information in this document contains trade secrets and commercial information that are privileged or confidential and may not be disclosed unless such disclosure is required by applicable law or regulations. In any event, persons to whom the information is disclosed must be informed that the information is privileged or confidential and may not be further disclosed by them. These restrictions on disclosure will apply equally to all future information supplied to you which is indicated as privileged or confidential.")),
      officer::fp_text(font.size = 8, font.family = "Times New Roman")), fp_p = officer::fp_par(text.align = "justify")))
  BRK()

  CTR("Approval", 11, TRUE, after = 24)
  ap <- data.frame(a = c("Client:", "Project:", "Report Title:"),
                   b = c(nz(md$study$client, ""), study, doc_title), stringsAsFactors = FALSE)
  ft <- flextable::flextable(ap); ft <- flextable::delete_part(ft, part = "header"); ft <- flextable::border_remove(ft)
  ft <- flextable::bold(ft, j = 1); ft <- flextable::fontsize(ft, size = 10); ft <- flextable::font(ft, fontname = "Times New Roman")
  ft <- flextable::width(ft, j = 1, width = 1.6); ft <- flextable::width(ft, j = 2, width = 4.9)
  doc <- flextable::body_add_flextable(doc, ft)
  for (i in 1:2) CTR("")
  LEFT("This report has been reviewed and approved by the undersigned.", 10, after = 10)
  sg <- rp$signatories
  if (is.null(sg) || !length(sg)) sg <- list(list(name = nz(md$study$analyst, "Principal Investigator"), role = "Principal Investigator"))
  sgdf <- data.frame(`Name and title` = vapply(sg, function(z) paste(c(z$name, unlist(z$role)), collapse = "\n"), ""),
                     Signature = "", Date = "", check.names = FALSE, stringsAsFactors = FALSE)
  ft <- flextable::flextable(sgdf)
  ft <- flextable::font(ft, fontname = "Times New Roman", part = "all"); ft <- flextable::fontsize(ft, size = 9, part = "all")
  ft <- flextable::bold(ft, part = "header"); ft <- flextable::align(ft, align = "left", part = "all")
  ft <- flextable::border_remove(ft)
  bd <- officer::fp_border(color = "#000000", width = 0.75)
  ft <- flextable::border_outer(ft, border = bd, part = "all"); ft <- flextable::border_inner(ft, border = bd, part = "all")
  ft <- flextable::set_table_properties(ft, layout = "fixed")
  ft <- flextable::width(ft, j = 1, width = 2.8); ft <- flextable::width(ft, j = 2, width = 2.5); ft <- flextable::width(ft, j = 3, width = 1.2)
  ft <- flextable::height(ft, i = seq_len(nrow(sgdf)), height = 0.95, part = "body"); ft <- flextable::hrule(ft, i = seq_len(nrow(sgdf)), rule = "atleast", part = "body")
  doc <- flextable::body_add_flextable(doc, ft)
  BRK()

  CTR("Table of Contents", 11, TRUE, after = 12)
  doc <- officer::body_add_toc(doc, level = 2)
  BRK()

  ## ---- background
  H1("Background")
  hrs <- settings$incubation_min / 60
  tlab <- if (abs(hrs - round(hrs)) < 1e-9) paste0(round(hrs), if (round(hrs) == 1) " hour" else " hours") else paste0(settings$incubation_min, " minutes")
  cell_model <- nz(md$cells$model, "[cell model to be added]")
  PAR(paste0("Permeability assays estimate how readily a peptide crosses a cell monolayer, which serves as a laboratory model of a tissue barrier. In this study the monolayer is ", cell_model,
             ". A peptide that crosses poorly is unlikely to reach the circulation after dosing, so the measurement helps rank candidates early in a program."))
  PAR(paste0("Each peptide is added to the apical chamber of a 96-well insert plate. The monolayer sits on a porous membrane between the apical and basal chambers (Figure 1). After ", tlab,
             ", samples from both chambers are analyzed by LC-MS/MS against a calibration curve, and an internal standard corrects for injection-to-injection variability."))
  PAR("The apparent permeability, Papp, is the rate at which peptide appears in the basal chamber, divided by the insert area and the starting apical concentration. It is reported in units of 10\u207b\u2076 cm/s. Peptides below 1 are classed as Low, those at or above 10 as High, and those in between as Moderate. These cut-offs are specific to this assay, so values from other cell models are not directly comparable.")
  PAR("Recovery is the total peptide found in both chambers at the end, expressed as a percentage of the amount dosed. A peptide that sticks to plastic or cells shows low recovery, which makes its Papp less certain. Papp and recovery are therefore read together.")
  IMG(plot_transwell(P, settings), "transwell.png", 6, 3.7)
  CAP("Figure 1. Apical-to-basal transport across a cell monolayer in a transwell insert. Peptide is dosed in the apical chamber and appears in the basal chamber over time.")
  BRK()

  H1("Study information")
  info <- c(Study = study, Client = nz(md$study$client, ""), Analyst = nz(md$study$analyst, ""),
            `Sequence` = nz(md$study$sequence_name, ""), `Raw data` = basename(raw_file), `Protocol` = basename(protocol_file),
            `Report date` = format(Sys.Date(), "%d %B %Y"))
  w <- fmt_window(lcms_window(dat, suppressWarnings(as.numeric(md$lcms_detail$run_time_min))))
  if (!is.null(w)) info <- c(info[names(info) != "Report date"], `LC-MS analysis start` = w[["start"]], `LC-MS analysis end` = w[["end"]], info["Report date"])
  else if (nzchar(nz(md$study$lcms_run_dates, ""))) info <- c(info[names(info) != "Report date"], `LC-MS run dates` = nz(md$study$lcms_run_dates, ""), info["Report date"])
  info <- info[nzchar(info)]
  TAB(data.frame(Item = names(info), Value = unname(info), stringsAsFactors = FALSE), size = 9)

  ## ---- 1 summary
  H1("Summary")
  n_ok <- sum(is.finite(sm$Papp_mean)); n_bl <- sum(sm$class == "Basal below LLOQ")
  PAR(paste0(nrow(pep), " peptides were dosed on the apical side at ", P$dose_uM, " uM (", P$Va * 1000, " uL apical, ", P$Vb * 1000,
             " uL basal, ", settings$incubation_min, " min). Four apical and four basal wells per peptide were analysed by LC-MS/MS against a calibration curve prepared for each peptide. ",
             "Papp could be reported for ", n_ok, " peptides", if (n_bl) paste0(" (", n_bl, " had basal wells below the LLOQ)") else "", ". The headline basis is the ", basis_lab, "; both bases are listed."))
  S <- sm %>% left_join(pep %>% select(group, analyte), by = "analyte") %>% arrange(group)
  TAB(S %>% transmute(Peptide = analyte, `Valid pairs` = ifelse(identical(settings$papp_basis, "conc"), n_valid_conc, n_valid_area),
                      `Papp area` = fmt_num(Papp_area_mean), `SD` = fmt_num(Papp_area_SD), `%CV` = fmt_fix(Papp_area_CV),
                      `Papp conc` = fmt_num(Papp_conc_mean), `SD ` = fmt_num(Papp_conc_SD), `%CV ` = fmt_fix(Papp_conc_CV),
                      `% transp.` = fmt_num(pct_transported), `Recovery %` = fmt_fix(recovery_pct, 0), Class = class))
  CAP("Table 1. Papp (10^-6 cm/s), mean of valid replicates. Area = peak-area basis, conc = concentration basis. Recovery is calculated from the nominal dose.")
  IMG(plot_papp_bar(papp, settings), "papp_bar.png", 6, 4.5)
  CAP(paste0("Figure 2. Papp by peptide (", basis_lab, "). Bars are mean and SD, points are replicates."))
  pc <- plot_papp_compare(papp); if (!is.null(pc)) { IMG(pc, "papp_cmp.png", 5.5, 4.2); CAP("Figure 3. Concentration basis against peak-area basis (dashed line: equal).") }

  ## ---- 2 methods
  H1("Methods")
  H2("Samples and standards")
  PAR(paste0("Matrix: ", nz(md$sample_prep$calibrator_matrix), ". Transport buffer: ", nz(md$assay$transport_buffer), ". Internal standard: ", nz(md$sample_prep$internal_standard), "."))
  lv <- settings$std_levels_nM
  std_lv <- dat %>% filter(cls == "STD", is.finite(theo)) %>% distinct(level, theo, mix) %>% arrange(mix, level)
  if (nrow(std_lv)) TAB(std_lv %>% group_by(Level = level) %>% summarise(`Nominal (nM)` = paste(sort(unique(theo)), collapse = " / "), Mix = paste(sort(unique(mix)), collapse = ", "), .groups = "drop"), size = 8, width = 4)
  CAP("Table 2. Calibration levels as exported (several values per level where the mixes differ).")
  if (!is.null(md$extraction_protocol$steps)) {
    H2("Sample extraction")
    PAR(nz(md$sample_prep$quench_or_extraction, ""))
    for (i in seq_along(md$extraction_protocol$steps)) PAR(paste0(i, ". ", md$extraction_protocol$steps[[i]]))
  }
  H2("LC-MS/MS")
  lx <- md$lcms; ld <- md$lcms_detail; ms <- ld$ms
  inj_txt <- nz(lx$injection_uL)
  PAR(paste0("Injection volume: ", inj_txt, " per injection. Each sample had been reconstituted in ", nz(md$sample_prep$reconstitution, "the LC/MS buffer"), "."))
  TAB(data.frame(Parameter = c("LC system", "Column", "Column temperature", "Mobile phase A", "Mobile phase B", "Gradient", "Injection volume", "Autosampler",
                               "Instrument", "Ion source", "Polarity", "Acquisition", "Source settings", "Software (acquisition)", "Software (processing)", "Response"),
                 Setting = c(nz(lx$lc_system), nz(lx$column), nz(lx$column_temp_C), nz(lx$mobile_phase_A), nz(lx$mobile_phase_B), nz(lx$gradient), nz(lx$injection_uL), nz(lx$autosampler_temp_C),
                             nz(lx$ms_instrument), nz(lx$ion_source), nz(lx$polarity), nz(lx$acquisition_mode), nz(lx$source_settings), nz(lx$acquisition_software), nz(lx$processing_software), nz(lx$response_definition)),
                 stringsAsFactors = FALSE), size = 8)
  CAP("Table 3. Liquid chromatography and mass spectrometry conditions.")
  if (!is.null(ld$gradient)) {
    g <- do.call(rbind, lapply(ld$gradient, function(z) data.frame(`Time (min)` = z$time_min, `Flow (uL/min)` = z$flow_uL_min, `%B` = z$percent_B, check.names = FALSE)))
    TAB(g, size = 8, width = 3.5); CAP("Table 4. Gradient program.")
  }
  H2("Data processing")
  PAR(paste0("Peaks were integrated in Chromeleon. The response is the ", if (identical(settings$response, "area")) "peak area" else "analyte to internal standard peak-area ratio",
             ". Each peptide has its own calibration curve (", settings$model, " model, weighting ", weight_label(settings), "). Standards were accepted within +/-",
             100 * settings$tol_std, "% of nominal (+/-", 100 * settings$tol_lloq, "% at the lowest standard). A failing standard was dropped when at least ", settings$min_levels,
             " levels and ", 100 * settings$min_frac, "% of the standards remained; replicate standards of one level had to agree within ", 100 * (settings$tol_cv %||% NA_real_), "% CV. Wells were back-calculated with the curve of their peptide and multiplied by the dilution factor (apical ",
             P$dil_apical, "x, basal ", P$dil_basal, "x). Wells below the lowest standard were flagged BLQ and left out of Papp."))
  if (isTRUE(P$pooled)) {
    H2("Pooled samples")
    pl <- P$pooling
    PAR(paste0("To cut the number of injections, wells were pooled before extraction. Each pool holds one well of every peptide of one calibration mix from one plate row (for example Pool_1_A holds the Mix1 peptides of row A), so every peptide in a pool comes from exactly one well. ",
               pl$n_pools, " pools of ", pl$wells_per_pool, " wells were planned and ", pl$n_injected, " were injected. Peptides with precursors too close to separate were put in different mixes, so they were never pooled together."))
    PAR(paste0("The calibrators were diluted ", pl$calibrator_dilution, " times in step with the pools and entered at their undiluted nominal values, so the pooling dilution cancels on the curve. ",
               "Each pooled result is multiplied by the back-calculation factor of its well, which is the pre-dilution times the pooling factor divided by the calibrator dilution: apical ", pl$factor_apical,
               "x, basal ", pl$factor_basal, "x. The apical pre-dilution is part of that factor and is not applied a second time. The LLOQ of a pooled well is the curve LLOQ times the same factor."))
    pt <- pooling_tables(papp, dat, curves)
    lq <- pt$wells %>% group_by(Peptide, Side) %>% summarise(Factor = paste(unique(signif(Factor, 4)), collapse = " / "),
                                                             `Curve LLOQ (nM)` = fmt_num(first(`Curve LLOQ (nM)`)),
                                                             `Well LLOQ (nM)` = fmt_num(first(`Well-equivalent LLOQ (nM)`)), .groups = "drop")
    if (nrow(lq)) { TAB(lq, size = 8, width = 5); CAP("Table 4a. Back-calculation factor and well-equivalent LLOQ of the pooled wells.") }
    if (nrow(pt$crosstalk)) PAR(paste0(nrow(pt$crosstalk), " peaks were found for peptides in pools where they were not placed (crosstalk); they are listed on the Pooling sheet of the summary workbook."))
  }
  H2("How Papp is calculated")
  ex_frac <- 0.005; ex_papp <- ex_frac * P$Va / (P$t_s * P$area) * 1e6
  PAR(paste0("Papp (apparent permeability) describes how fast a peptide crosses the cell monolayer. It is worked out for each pair of wells, with apical well n paired with basal well n (A with E, B with F, C with G and D with H), and the four pairs of a peptide are then combined."))
  if (isTRUE(P$pooled)) {
    PAR(paste0("Step 1. Each pooled injection is converted with the calibration curve of each peptide in the pool, and the result is multiplied by the back-calculation factor of the well it came from (apical ",
               P$dil_apical, "x, basal ", P$dil_basal, "x), as described under Pooled samples."))
  } else
  PAR(paste0("Step 1. Each well is converted with the calibration curve of its own peptide. The apical samples were diluted ", P$dil_apical, " times before injection, so the apical result is multiplied by ", P$dil_apical,
             if (isTRUE(P$dil_basal == 1)) ". The basal samples were not diluted, so they keep their value." else paste0(". The basal samples were diluted ", P$dil_basal, " times, so the basal result is multiplied by ", P$dil_basal, ".")))
  PAR(paste0("Step 2. The report works out what share of the peptide ended up on the basal side. On the peak-area basis this is the basal amount divided by the total found in both wells. The basal amount is the response times the basal volume (",
             P$Vb * 1000, " uL), and the apical amount is the response times the apical volume (", P$Va * 1000, " uL). Because both numbers come from the same pair of wells, the dosing concentration does not enter this step. ",
             "On the concentration basis, the basal amount per second is divided by the insert area and the starting concentration (", P$dose_uM, " uM nominal)."))
  PAR(paste0("Step 3. The share transported is turned into Papp with the apical volume, the incubation time (", settings$incubation_min, " min, ", P$t_s, " s) and the insert area (", P$area,
             " cm2). Papp = share transported x apical volume / (time x area), reported in 10^-6 cm/s. For example, ", 100 * ex_frac, "% transported gives ", ex_frac, " x ", P$Va, " / (", P$t_s, " x ", P$area, ") = ",
             signif(ex_papp / 1e6, 3), " cm/s, which is ", signif(ex_papp, 3), " in the units of the report."))
  PAR(paste0("Step 4. The four pairs give a mean, an SD and a %CV. A pair is used only when both of its wells pass the checks. Wells flagged ", gsub("\\|", ", ", settings$drop_flags),
             " are left out, and a peptide whose basal wells fall below the LLOQ is reported as Basal below LLOQ without a mean. Peptides below 1 are classed Low and those at or above 10 as High. ",
             "Recovery is the total peptide found in both chambers as a percentage of the amount dosed. The headline value in Table 1 uses the ", basis_lab, "."))
  PAR("Formulas used:")
  for (ln in papp_formula_text(P, settings)) PAR(ln)

  ## ---- 3 calibration
  H1("Calibration")
  TAB(curve_tbl %>% transmute(Peptide = analyte, Model = model, `Weighted R2` = fmt_fix(weighted_R2, 3), Standards = n_std, Excluded = n_excluded, Levels = n_levels,
                              LLOQ, ULOQ, Passed = ifelse(curve_ok, "yes", "no")))
  CAP("Table 6. Calibration summary (units nM).")
  IMG(plot_calibration_grid(curves, settings, "curve"), "cal_grid.png", 6.5, 7.5); CAP("Figure 4. Calibration curves. Red crosses were excluded from the fit.")
  IMG(plot_calibration_grid(curves, settings, "bias"), "bias_grid.png", 6.5, 7.5); CAP("Figure 5. Back-calculated standards. Dashed lines mark the acceptance limits.")
  if (nrow(excl_used)) { H2("Standards excluded by the analyst"); TAB(excl_used %>% mutate(across(where(is.numeric), ~ signif(.x, 4)))) }

  ## ---- 4 replicates
  H1("Replicate results")
  rp <- papp$reps %>% left_join(pep %>% select(group, analyte), by = "analyte") %>% arrange(group, rep)
  TAB(rp %>% transmute(Peptide = analyte, Rep = rep, Apical = well_APICAL, Basal = well_BASAL, `DIL (A)` = dil_APICAL,
                       `Apical conc (nM)` = fmt_num(conc_APICAL, 4), `Basal conc (nM)` = fmt_num(conc_BASAL, 3), `% transp.` = fmt_num(pct_transported),
                       `Papp area` = fmt_num(Papp_area_cm_s * 1e6), `Papp conc` = fmt_num(Papp_conc_cm_s * 1e6), Flag = ifelse(valid_area | valid_conc, "", "excluded")), size = 7)
  CAP("Table 7. Replicates. Concentrations are corrected for the dilution factor. Papp in 10^-6 cm/s.")

  ## ---- 5 run quality
  H1("Run quality")
  IMG(plot_istd(istd_tbl %>% mutate(analyte = "run"), settings), "istd_run.png", 6.5, 3.6); CAP("Figure 6. Internal standard area for every injection (median over peptide blocks). Dashed lines mark the limits; circles are outside them.")
  if (nrow(blank_tbl)) {
    TAB(blank_tbl %>% transmute(Peptide = analyte, `Largest blank area` = max_blank_area, Injection = worst_blank, `Lowest std area` = round(lloq_area), `Blank / LLOQ (%)` = round(blank_pct_of_lloq), Flag = ifelse(blank_flag, "above limit", "")))
    CAP(paste0("Table 8. Blank peaks against the lowest standard (limit ", 100 * settings$blank_frac, "%)."))
  }
  H2("Notes from the analysis")
  ck <- checks %>% transmute(Severity = severity, Check = check, Peptide = analyte, Detail = substr(detail, 1, 160))
  TAB(ck, size = 7)
  CAP("Table 9. Checks and notes.")

  if (!is.null(evidence) && nrow(evidence$table)) {
    H1("PRM evidence")
    PAR(paste0("The PRM acquisitions in ", paste(unique(evidence$table$raw_file), collapse = ", "), " were read directly from the Thermo raw files. For each target the MS2 scans of the precursor were collected, ",
               "the fragment ions listed below were summed into a trace, and the MS2 spectrum at the apex was extracted. Fragment tolerance ", settings$evidence_ppm,
               " ppm. A target is called detected when the apex is at least ", settings$evidence_detect_ratio, " times the median of the trace and spans at least 3 points. ",
               "Traces and spectra for every target are in ", basename(evidence$pdf), "."))
    TAB(evidence$table %>% transmute(Peptide = analyte, File = label, Role = role, `m/z` = fmt_fix(precursor_mz, 4), Detected = ifelse(detected, "yes", "no"),
                                     `RT (min)` = fmt_fix(apex_rt_min, 2), `FWHM (min)` = fmt_fix(fwhm_min, 2), Points = points_across_peak, Cosine = fmt_fix(cosine_vs_standard, 3)), size = 7)
    CAP("Table 10. PRM evidence summary.")
  }

  ## ---- appendix
  H1("Appendix A: peptides")
  TAB(pep %>% transmute(Group = group, Peptide = analyte, LSN = lsn, `MW (Da)` = fmt_fix(MW_Da, 1), Lot = lot, `Dose (uM)` = dose_uM, `Dose vol (uL)` = dose_uL))
  rpl <- if (!is.null(evidence)) evidence$report_plots else NULL
  if (!is.null(rpl) && nrow(rpl)) {
    H1("Appendix B: chromatographic traces")
    PAR(paste0("Extracted fragment-ion traces of the PRM acquisitions read from the Thermo raw files (", paste(unique(evidence$table$raw_file), collapse = ", "),
               "). Each target and file has two figures. Figure a shows the individual fragment traces and their sum (black), with the peak window used for the apex spectrum shaded. Figure b shows the MS2 spectrum at the apex. ",
               "Standard injections are listed first, followed by the sample injections."))
    k <- 0
    for (an in unique(rpl$analyte)) {
      H2(an)
      for (i in which(rpl$analyte == an)) {
        k <- k + 1
        doc <- officer::body_add_img(doc, rpl$file[i], width = 6.5, height = 6.5 * 2.7 / 7.2)
        CAP(paste0("Figure B", k, "a. ", an, ", ", rpl$label[i], " (", rpl$role[i], "), extracted fragment-ion traces, ", if (isTRUE(rpl$detected[i])) "peak detected." else "not detected."))
        doc <- officer::body_add_img(doc, rpl$file_ms2[i], width = 6.5, height = 6.5 * 3.0 / 7.2)
        CAP(paste0("Figure B", k, "b. ", an, ", ", rpl$label[i], " (", rpl$role[i], "), MS2 spectrum at the apex", if (!identical(rpl$role[i], "standard")) ", mirrored against the standard spectrum where one is available." else "."))
        doc <- officer::body_add_break(doc)
      }
    }
  }
  print(doc, target = file)
  invisible(file)
}
