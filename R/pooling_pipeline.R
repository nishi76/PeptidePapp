# Pooled samples in the main analysis ---------------------------------------------------------------
#
# Before the LC-MS run, run_pooling() (or run_pooling.R) assigns the peptides to Mix1 and Mix2 and
# pools the wells of one mix and one plate row into one tube (Pool_1_A = every Mix1 peptide of row A).
# After the run, run_pipeline(pool_plan = ...) reads the pooling workbook, maps every pooled injection
# back to its source wells (one well per peptide) and applies the back-calculation factor of the plan
# in place of dil_apical / dil_basal, so the apical pre-dilution is never applied twice.

#' Plan the pools for a protocol workbook (run before the LC-MS run)
#'
#' Reads the protocol, assigns the peptides to Mix1 and Mix2 by their +4 precursor m/z, plans one pool
#' per mix and plate row, and writes the bench workbook.
#' @param protocol_file protocol workbook (Neat Peptide Stocks, Manifest Concentration, Plate Map)
#' @param out_dir output folder (created); default "<study>_pooling"
#' @param settings_file optional YAML with settings (the pool_* keys, dil_apical and dil_basal are used)
#' @param ... settings overrides, e.g. pool_tol_mz = 2, pool_vol_apical_uL = 50
#' @return invisible list(plan, mixes, inputs, file)
#' @export
run_pooling <- function(protocol_file, out_dir = NULL, settings_file = NULL, ...) {
  s <- load_settings(settings_file, ...)
  study <- s$study_id %||% guess_study_id(protocol_file)
  if (is.null(out_dir)) out_dir <- paste0(study, "_pooling")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  num <- function(x, d) { v <- suppressWarnings(as.numeric(unlist(x))); if (!length(v) || all(is.na(v))) d else v }

  pp_msg("Pooling 1/3 reading ", basename(protocol_file))
  inp <- read_pooling_inputs(protocol_file)

  pp_msg("Pooling 2/3 assigning Mix1 and Mix2 (+", num(s$pool_charge, 4), " precursors, ", num(s$pool_tol_mz, 2), " m/z window)")
  mixes <- assign_mixes(inp$peptides, z = num(s$pool_charge, 4), tol_mz = num(s$pool_tol_mz, 2),
                        shift_da = num(s$pool_shift_da, numeric(0)), shift_tol_mz = num(s$pool_shift_tol_mz, 0.1))

  pp_msg("Pooling 3/3 planning the pools and writing the bench workbook")
  ext <- num(s$pool_extract_uL, NA_real_)
  plan <- plan_pools(inp$layout, mixes,
                     vol_uL = c(Apical = num(s$pool_vol_apical_uL, 50), Basal = num(s$pool_vol_basal_uL, 50)),
                     predilution = c(Apical = num(s$dil_apical, 100), Basal = num(s$dil_basal, 1)),
                     extract_uL = if (is.na(ext)) NULL else ext, n_loads = num(s$pool_n_loads, 1),
                     calibrator_uL = num(s$pool_calibrator_uL, 50), calibrator_dilution = num(s$pool_calibrator_dilution, 1),
                     calibrator_diluent = s$pool_calibrator_diluent %||% "50:50 PAPP buffer:plasma")
  f <- file.path(out_dir, paste0(study, "_pooling_plan.xlsx"))
  write_pool_worksheet(plan, f, source_file = basename(protocol_file), issues = inp$issues)
  print(plan)
  if (length(inp$issues)) cat("\nInput checks:\n", paste0("  - ", inp$issues, collapse = "\n"), "\n", sep = "")
  cat("\nPooling workbook written to ", normalizePath(f), "\n", sep = "")
  invisible(list(plan = plan, mixes = mixes, inputs = inp, file = f))
}

#' Read a pool plan for the analysis
#'
#' @param x a `pool_plan` from [plan_pools()], a data frame with the bench columns, or the path of the
#'   pooling workbook written by [write_pool_worksheet()] (sheet Bench_Worksheet)
#' @return tibble with one row per pooled well: pool, analyte, lsn, plate, well, side, pooling_factor,
#'   predilution, calibrator_dilution and factor (the back-calculation factor), or NULL
#' @export
read_pool_plan <- function(x) {
  if (is.null(x) || (is.character(x) && (length(x) == 0 || is.na(x[1]) || !nzchar(x[1])))) return(NULL)
  if (inherits(x, "pool_plan")) {
    b <- x$bench
  } else if (is.data.frame(x)) {
    b <- x
  } else if (is.character(x)) {
    if (!file.exists(x[1])) stop("Pool plan not found: ", x[1])
    sh <- readxl::excel_sheets(x[1]); s <- sh[grepl("^bench", trimws(sh), ignore.case = TRUE)][1]
    if (is.na(s)) stop("Sheet 'Bench_Worksheet' not found in ", basename(x[1]), ". Use the workbook written by run_pooling().")
    b <- as.data.frame(readxl::read_excel(x[1], sheet = s, col_types = "text"), stringsAsFactors = FALSE)
  } else stop("pool_plan must be the pooling workbook, a pool_plan object or a data frame")
  nm <- trimws(names(b))
  col <- function(rx) { j <- find_col(nm, rx); if (is.na(j)) rep(NA_character_, nrow(b)) else trimws(as.character(b[[j]])) }
  if (anyNA(c(find_col(nm, "^pool$"), find_col(nm, "^peptide$"), find_col(nm, "^well$"))))
    stop("The pool plan needs the columns Pool, Peptide and Well (and Source_plate, Compartment).")
  well <- toupper(gsub("[^A-Za-z0-9]", "", col("^well$")))
  a1 <- grepl("^[A-H][0-9]+$", well)                                  # A1 style -> 1A, as in the protocol
  well[a1] <- paste0(sub("^[A-H]", "", well[a1]), substr(well[a1], 1, 1))
  side <- toupper(col("^compartment$|^side$"))
  side[grepl("^AP", side)] <- "APICAL"; side[grepl("^BA|^BL", side)] <- "BASAL"
  pf <- num_clean(col("^pooling_factor")); pd <- num_clean(col("^predilution")); cd <- num_clean(col("^calibrator_dilution"))
  pf[is.na(pf)] <- 1; pd[is.na(pd)] <- 1; cd[is.na(cd)] <- 1
  fac <- num_clean(col("^back_calc_factor"))
  fac[is.na(fac)] <- (pf * pd / cd)[is.na(fac)]
  out <- tibble::tibble(pool = col("^pool$"), analyte = col("^peptide$"), lsn = gsub("[^0-9A-Za-z]", "", col("^lsn$")),
                        plate = suppressWarnings(as.integer(gsub("\\D", "", col("^source_plate$|^plate$")))), well = well,
                        side = side, pooling_factor = pf, predilution = pd, calibrator_dilution = cd, factor = fac) %>%
    filter(!is.na(pool), nzchar(pool), !is.na(analyte), nzchar(analyte))
  dup <- out %>% count(pool, analyte) %>% filter(n > 1)
  if (nrow(dup)) stop("Pool plan lists a peptide twice in one pool: ", paste(dup$pool, dup$analyte, collapse = ", "))
  if (!nrow(out)) stop("The pool plan has no rows")
  out
}

#' Short description of the pooling used in a run, for the checks, workbooks and report
#' @noRd
pooling_summary <- function(dat, plan) {
  if (is.null(plan)) return(list(used = FALSE))
  inj <- dat %>% filter(!is.na(pool)) %>% distinct(pool)
  fac <- function(sd, v) { x <- unique(plan[[v]][plan$side == sd]); if (length(x) == 1) x else if (length(x)) paste(sort(x), collapse = " / ") else NA }
  list(used = TRUE, n_pools = dplyr::n_distinct(plan$pool), n_wells = nrow(plan), n_injected = nrow(inj),
       wells_per_pool = paste(sort(unique(table(plan$pool))), collapse = " / "),
       factor_apical = fac("APICAL", "factor"), factor_basal = fac("BASAL", "factor"),
       predil_apical = fac("APICAL", "predilution"), predil_basal = fac("BASAL", "predilution"),
       pooling_factor = paste(sort(unique(plan$pooling_factor)), collapse = " / "),
       calibrator_dilution = paste(sort(unique(plan$calibrator_dilution)), collapse = " / "),
       not_injected = setdiff(unique(plan$pool), inj$pool))
}

#' Lines that explain the pooling (Notes sheet and report)
#' @noRd
pooling_text <- function(pl) {
  if (!isTRUE(pl$used)) return(character())
  c(sprintf("Samples were pooled before extraction: %s pools of %s wells, one well per peptide in each pool (pooling factor %s).",
            pl$n_pools, pl$wells_per_pool, pl$pooling_factor),
    sprintf("Calibrators were diluted %sx in step with the pools and entered at their undiluted nominal values.", pl$calibrator_dilution),
    sprintf("Each pooled result is multiplied by the back-calculation factor of its well (pre-dilution x pooling factor / calibrator dilution): apical %sx, basal %sx.",
            pl$factor_apical, pl$factor_basal),
    sprintf("The apical %sx pre-dilution is part of that factor, so dil_apical and dil_basal from the settings are not applied again to pooled wells.", pl$predil_apical),
    "Well-equivalent LLOQ = curve LLOQ x back-calculation factor of the well.")
}

#' Pooled wells and crosstalk, for the summary workbook
#' @noRd
pooling_tables <- function(papp, dat, curves) {
  lloq <- vapply(curves, function(z) z$lloq, numeric(1))
  wells <- papp$wells %>% filter(!is.na(pool), nzchar(pool)) %>%
    transmute(Pool = pool, Peptide = analyte, Side = side, Plate = plate, Well = well, Factor = dil,
              `Pool conc (nM)` = ifelse(is.finite(conc) & is.finite(dil) & dil > 0, conc / dil, NA_real_),
              `Well conc (nM)` = conc, `Curve LLOQ (nM)` = unname(lloq[analyte]),
              `Well-equivalent LLOQ (nM)` = unname(lloq[analyte]) * dil, Flag = flag) %>%
    arrange(Pool, Peptide)
  xt <- dat %>% filter(cls == "SAMPLE", pool_other %in% TRUE, is.finite(area), area > 0) %>%
    transmute(Pool = pool, `Peptide block` = analyte, Injection = name, Area = area, `ISTD area` = istd_area) %>%
    arrange(Pool, `Peptide block`)
  list(wells = wells, crosstalk = xt)
}
