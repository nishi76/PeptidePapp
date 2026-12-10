# Post-LC-MS: map pool results back to source wells --------------------------

#' Read pool results in long or wide form
#'
#' Long form has columns `Pool`, `Peptide` (name or LSN) and `Conc_nM`.
#' Wide form has a `Pool` column and one column per peptide (name or LSN).
#' Text such as "BLQ", "<LLOQ" or "ND" is kept as a flag with no number.
#'
#' @param results A data frame, or a path to .xlsx/.csv.
#' @param sheet Sheet name or number when `results` is an .xlsx path.
#' @return Long data frame with `Pool`, `Peptide_key`, `Conc_nM`, `Result_text`.
#' @export
read_pool_results <- function(results, sheet = 1) {
  if (is.character(results) && length(results) == 1) {
    results <- if (grepl("\\.csv$", results, ignore.case = TRUE)) {
      utils::read.csv(results, check.names = FALSE, colClasses = "character")
    } else {
      as.data.frame(readxl::read_excel(results, sheet = sheet, col_types = "text"))
    }
  }
  r <- as.data.frame(results, stringsAsFactors = FALSE, check.names = FALSE)
  names(r) <- clean_text(names(r))
  pcol <- grep("^pool$", names(r), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(pcol)) stop("Results need a 'Pool' column.", call. = FALSE)
  ccol <- grep("^conc", names(r), ignore.case = TRUE, value = TRUE)[1]
  kcol <- intersect(c("Peptide", "LSN", "Compound", "Analyte"), names(r))
  if (!is.na(ccol) && length(kcol)) {
    long <- data.frame(Pool = clean_text(r[[pcol]]),
                       Peptide_key = pool_clean_id(r[[kcol[1]]]),
                       Value = clean_text(r[[ccol]]), stringsAsFactors = FALSE)
    if (length(kcol) > 1) long$Alt_key <- pool_clean_id(r[[kcol[2]]])
  } else {
    pep_cols <- setdiff(names(r), pcol)
    long <- do.call(rbind, lapply(pep_cols, function(pc) {
      data.frame(Pool = clean_text(r[[pcol]]), Peptide_key = pool_clean_id(pc),
                 Value = clean_text(r[[pc]]), stringsAsFactors = FALSE)
    }))
  }
  num <- suppressWarnings(as.numeric(long$Value))
  long$Conc_nM <- num
  long$Result_text <- ifelse(is.na(num) & !is.na(long$Value), long$Value, NA_character_)
  long$Value <- NULL
  long[!is.na(long$Pool), , drop = FALSE]
}

#' Back-calculate well concentrations from pooled-sample results
#'
#' Every peptide in a pool came from one source well, so its pool
#' concentration times that well's back-calculation factor (pre-dilution x
#' pooling factor / calibrator dilution) gives the well concentration. With
#' calibrators diluted 9x in step with 9-well pools, the pooling factor
#' cancels and only the apical pre-dilution remains. Results below `lloq_nM` in
#' the pool are reported as BLQ, with the well-equivalent LLOQ (LLOQ x total
#' dilution factor) in the comment.
#' A peptide quantified in a pool where it was not placed is listed in
#' `crosstalk` (carryover, mix-up or co-isolation).
#'
#' @param plan A `pool_plan` from [plan_pools()], or its `bench` table.
#' @param results Pool results: data frame or file, see [read_pool_results()].
#' @param manifest Optional manifest from [read_sample_manifest()]; when
#'   given, "Concentrations (nM)" and "Comments" are filled in manifest order.
#' @param lloq_nM Pool LLOQ in nM: one number, or a named vector by peptide.
#' @param crosstalk_threshold_nM Smallest value in an unexpected pool that is
#'   reported as crosstalk. Defaults to `lloq_nM`, else any value above 0.
#' @param include_predilution If TRUE (default) the apical pre-dilution is
#'   applied here. Set FALSE if a later step already corrects for it, so it
#'   is not applied twice.
#' @param digits Significant digits for reported concentrations.
#' @return A list with `wells` (one row per source well), `crosstalk`,
#'   `unmatched` (result rows that match no pool or peptide) and, if a
#'   manifest was given, `manifest`.
#' @export
backfill_pool_results <- function(plan, results, manifest = NULL, lloq_nM = NULL,
                                  crosstalk_threshold_nM = NULL,
                                  include_predilution = TRUE, digits = 4) {
  bench <- if (inherits(plan, "pool_plan")) plan$bench else plan
  if (is.null(bench$Predilution_factor)) bench$Predilution_factor <- 1
  if (is.null(bench$Calibrator_dilution)) bench$Calibrator_dilution <- 1
  bench$Factor_applied <- bench$Pooling_factor / bench$Calibrator_dilution *
    if (include_predilution) bench$Predilution_factor else 1
  res <- read_pool_results(results)

  # resolve the peptide key (name or LSN) to a peptide name
  peps <- unique(bench[, c("Peptide", "LSN")])
  to_name <- function(k) {
    out <- peps$Peptide[match(k, peps$Peptide)]
    lsn <- peps$Peptide[match(k, peps$LSN)]
    out[is.na(out)] <- lsn[is.na(out)]
    out
  }
  res$Peptide <- to_name(res$Peptide_key)
  if (!is.null(res$Alt_key)) {
    alt <- to_name(res$Alt_key)
    res$Peptide[is.na(res$Peptide)] <- alt[is.na(res$Peptide)]
  }
  known_pool <- res$Pool %in% bench$Pool
  unmatched <- res[!known_pool | is.na(res$Peptide), , drop = FALSE]
  res <- res[known_pool & !is.na(res$Peptide), , drop = FALSE]
  dkey <- paste(res$Pool, res$Peptide)
  if (any(duplicated(dkey))) {
    stop("Duplicate results for: ", paste(unique(dkey[duplicated(dkey)]),
                                          collapse = "; "), call. = FALSE)
  }

  lloq_for <- function(p) {
    if (is.null(lloq_nM)) return(rep(NA_real_, length(p)))
    if (is.null(names(lloq_nM))) return(rep(as.numeric(lloq_nM), length(p)))
    as.numeric(lloq_nM[p])
  }

  # expected pool x peptide -> source well
  w <- bench
  key <- paste(w$Pool, w$Peptide)
  im <- match(key, dkey)
  w$Pool_conc_nM <- res$Conc_nM[im]
  w$Pool_result_text <- res$Result_text[im]
  w$Pool_LLOQ_nM <- lloq_for(w$Peptide)
  blq <- !is.na(w$Pool_conc_nM) & !is.na(w$Pool_LLOQ_nM) &
    w$Pool_conc_nM < w$Pool_LLOQ_nM
  w$Well_conc_nM <- signif(w$Pool_conc_nM * w$Factor_applied, digits)
  w$Well_conc_nM[blq] <- NA_real_
  w$Flag <- ifelse(is.na(im), "Not reported",
            ifelse(blq, "BLQ",
            ifelse(!is.na(w$Pool_result_text), w$Pool_result_text,
            ifelse(is.na(w$Pool_conc_nM), "No value", ""))))
  w$Comment <- ""
  w$Comment[blq] <- sprintf(
    "BLQ in %s (pool LLOQ %s nM; well-equivalent LLOQ %s nM)",
    w$Pool[blq], signif(w$Pool_LLOQ_nM[blq], digits),
    signif(w$Pool_LLOQ_nM[blq] * w$Factor_applied[blq], digits))
  ok <- w$Flag == ""
  w$Comment[ok] <- sprintf("From %s x %s", w$Pool[ok],
                           signif(w$Factor_applied[ok], digits))
  other <- !ok & !blq
  w$Comment[other] <- sprintf("%s in %s", w$Flag[other], w$Pool[other])

  # crosstalk: quantified where not placed
  thr <- crosstalk_threshold_nM
  unexpected <- res[!dkey %in% key, , drop = FALSE]
  if (nrow(unexpected)) {
    cut <- if (!is.null(thr)) rep(thr, nrow(unexpected)) else {
      l <- lloq_for(unexpected$Peptide); l[is.na(l)] <- 0; l
    }
    hit <- !is.na(unexpected$Conc_nM) & unexpected$Conc_nM > cut
    cross <- unexpected[hit, c("Pool", "Peptide", "Conc_nM"), drop = FALSE]
    if (nrow(cross)) {
      cross$Expected_mix <- bench$Mix[match(cross$Peptide, bench$Peptide)]
      cross$Pool_mix <- bench$Mix[match(cross$Pool, bench$Pool)]
      cross$Note <- ifelse(cross$Expected_mix == cross$Pool_mix,
                           "Peptide is in this mix but not from this row: check transfer or carryover",
                           "Peptide belongs to the other mix: check carryover, mix-up or co-isolation")
    }
  } else {
    cross <- data.frame(Pool = character(), Peptide = character(), Conc_nM = numeric())
  }
  rownames(cross) <- NULL

  out <- list(wells = w, crosstalk = cross, unmatched = unmatched)

  if (!is.null(manifest)) {
    m <- manifest
    cc <- "Concentrations (nM)"
    if (!cc %in% names(m)) m[[cc]] <- NA
    if (!"Comments" %in% names(m)) m$Comments <- NA
    ii <- match(m$Subject, w$Subject)
    if (anyNA(ii)) {
      warning(sum(is.na(ii)), " manifest subject(s) were not in the pool plan.",
              call. = FALSE)
    }
    m[[cc]] <- w$Well_conc_nM[ii]
    old <- clean_text(m$Comments)
    new <- w$Comment[ii]
    m$Comments <- ifelse(is.na(old) | old == "", new,
                         ifelse(is.na(new), old, paste(old, new, sep = "; ")))
    m$Pool <- w$Pool[ii]
    m$Pooling_factor <- w$Pooling_factor[ii]
    m$Dilution_factor_applied <- w$Factor_applied[ii]
    m$Pool_conc_nM <- w$Pool_conc_nM[ii]
    m <- m[order(m$.order), !grepl("^\\.", names(m)), drop = FALSE]
    orig <- attr(manifest, "orig_names")
    if (!is.null(orig)) {
      hit <- names(m) %in% names(orig)
      names(m)[hit] <- orig[names(m)[hit]]
    }
    out$manifest <- m
  }
  out
}

#' Write back-calculated results to Excel
#'
#' @param backfill Output of [backfill_pool_results()].
#' @param file Output .xlsx path.
#' @return The file path, invisibly.
#' @export
write_backfill_results <- function(backfill, file) {
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE6F0",
                              border = "Bottom")
  add <- function(name, df) {
    if (is.null(df)) return()
    if (!nrow(df)) df <- data.frame(Note = "None")
    openxlsx::addWorksheet(wb, name)
    openxlsx::writeData(wb, name, df, headerStyle = hs)
    openxlsx::freezePane(wb, name, firstRow = TRUE)
    openxlsx::setColWidths(wb, name, cols = seq_len(ncol(df)), widths = "auto")
  }
  add("Manifest_Concentration", backfill$manifest)
  add("Well_Results", backfill$wells)
  add("Crosstalk", backfill$crosstalk)
  add("Unmatched_Results", backfill$unmatched)
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  invisible(file)
}
