# Results workbook in the client layout ---------------------------------------------------------------
# One row per Manifest well, in the layout of the Manifest sheet plus DIL, Concentrations (nM) (yellow), Avg, SD, %CV and Comments.
# Concentrations are corrected for the dilution factor. Avg, SD and %CV are written on the first row of every peptide and side
# (apical or basal) from the wells that are not dropped by `drop_flags`; at least two values are needed.

#' @noRd
write_formatted_results <- function(papp, dat, protocol, settings, file) {
  mfull <- protocol$manifest_full
  if (is.null(mfull) || !nrow(mfull)) { pp_msg("Formatted results workbook skipped: no Manifest sheet in the protocol"); return(invisible(NULL)) }
  col_of <- function(rx) find_col(names(mfull), rx)
  jp <- col_of("^plate"); jw <- col_of("^well"); jl <- col_of("^treatment compound"); jr <- col_of("^route")
  if (anyNA(c(jp, jw))) { pp_msg("Formatted results workbook skipped: Manifest needs Plate and Well Location columns"); return(invisible(NULL)) }

  base <- mfull[, !grepl("^concentrations|^comments$", trimws(names(mfull)), ignore.case = TRUE), drop = FALSE]
  # Treatment ID and Custom ID are formulas in the template; rebuild them when the file carries no value
  jg <- col_of("^subject group"); jt <- col_of("^treatment id"); jh <- col_of("^hour nominal"); jc <- col_of("^custom id")
  isf <- function(v) is.na(v) | !nzchar(v) | grepl("^=", v)
  if (!is.na(jt) && !is.na(jg) && !is.na(jl)) { k <- isf(mfull[[jt]]); base[[names(mfull)[jt]]][k] <- paste(mfull[[jg]][k], mfull[[jl]][k], sep = "_") }
  if (!is.na(jc) && !is.na(jt) && !is.na(jh)) {
    k <- isf(mfull[[jc]]); tid <- base[[names(mfull)[jt]]]
    base[[names(mfull)[jc]]][k] <- paste(tid[k], mfull[[jh]][k], mfull[[jp]][k], mfull[[jw]][k], sep = "_")
  }

  plate <- suppressWarnings(as.integer(gsub("\\D", "", mfull[[jp]])))
  well <- toupper(gsub("[^A-Za-z0-9]", "", mfull[[jw]]))
  w <- papp$wells %>% mutate(plate = as.integer(plate), well = toupper(well)) %>% distinct(plate, well, .keep_all = TRUE)
  m <- match(paste(plate, well), paste(w$plate, w$well))
  fx <- dat %>% filter(cls == "SAMPLE", !is.na(name_fixed)) %>% distinct(plate, well)
  fixed <- paste(plate, well) %in% paste(fx$plate, fx$well)

  side <- ifelse(!is.na(m), w$side[m], toupper(if (is.na(jr)) NA_character_ else mfull[[jr]]))
  flag <- ifelse(!is.na(m), w$flag[m], NA_character_)
  flag1 <- vapply(strsplit(ifelse(is.na(flag), "", flag), "[;|]"), function(z) if (length(z)) z[1] else "", "")
  conc <- ifelse(!is.na(m), w$conc[m], NA_real_)
  dil <- ifelse(!is.na(m), w$dil[m], NA_real_)
  value <- as.list(conc)
  txt <- is.na(m) | !is.finite(conc)
  for (i in which(txt)) value[[i]] <- if (is.na(m[i])) "" else if (nzchar(flag1[i])) flag1[i] else "NOT_FOUND"
  usable <- is.finite(conc) & !is.na(flag) & !grepl(settings$drop_flags, flag)

  lsn <- gsub("[^0-9A-Za-z]", "", if (is.na(jl)) rep("", nrow(mfull)) else mfull[[jl]])
  lsn_num <- suppressWarnings(as.numeric(lsn))
  rowl <- sub("^[0-9]+", "", well); coln <- suppressWarnings(as.integer(sub("[A-Za-z]+$", "", well)))
  ord <- order(is.na(lsn_num), lsn_num, lsn, plate, coln, rowl)

  # statistics on the first row of every peptide and side
  grp <- paste(lsn, side)[ord]; avg <- sdv <- cv <- rep(NA_real_, length(ord))
  for (g in unique(grp)) {
    ix <- which(grp == g); v <- conc[ord][ix][usable[ord][ix]]
    if (length(v) >= 2) { avg[ix[1]] <- mean(v); sdv[ix[1]] <- stats::sd(v); cv[ix[1]] <- 100 * sdv[ix[1]] / avg[ix[1]] }
  }

  cm <- vapply(seq_along(ord), function(k) {
    i <- ord[k]; out <- character()
    if (is.na(m[i])) return("no injection found for this well")
    f <- flag[i]
    if (grepl("NOT_FOUND", f)) out <- c(out, "need reinjection/reextraction")
    if (grepl("BLQ", f)) out <- c(out, if ("lloq_well" %in% names(w) && is.finite(w$lloq_well[m[i]]))
      paste0("below LLOQ (", signif(w$lloq_well[m[i]], 3), " nM in the well), not used in the average") else "below LLOQ, not used in the average")
    if (grepl("ALOQ", f)) out <- c(out, "above ULOQ")
    if (grepl("OUT_OF_CURVE", f)) out <- c(out, "outside the calibration range")
    if (grepl("NO_CURVE", f)) out <- c(out, "no calibration curve")
    if (isTRUE(w$empty_injection[m[i]])) out <- c(out, "empty injection")
    if (!is.na(w$note[m[i]]) && nzchar(w$note[m[i]])) out <- c(out, w$note[m[i]])
    if ("pool" %in% names(w) && !is.na(w$pool[m[i]]) && nzchar(w$pool[m[i]]))
      out <- c(out, paste0("pooled in ", w$pool[m[i]], ", pool result x ", signif(w$dil[m[i]], 4)))
    if (fixed[i]) out <- c(out, "sample name had unexpected characters; mapped to this well anyway")
    paste(out, collapse = "; ")
  }, "")

  num_or_chr <- function(v) { n <- suppressWarnings(as.numeric(v)); if (all(is.na(n) == (is.na(v) | !nzchar(v)))) n else v }
  out <- lapply(base, num_or_chr)
  out <- as.data.frame(lapply(out, function(z) z[ord]), check.names = FALSE, stringsAsFactors = FALSE)
  nm <- names(out); nm[grepl("^study day$", nm, ignore.case = TRUE)] <- "Study Day "; nm[grepl("^plate$", nm, ignore.case = TRUE)] <- "Plate "; names(out) <- nm
  dil_out <- ifelse(is.finite(dil[ord]) & dil[ord] != 1, dil[ord], NA_real_)
  out$DIL <- dil_out
  tcol <- which(names(out) == "DIL") + 1L
  vv <- value[ord]; vnum <- vapply(vv, function(z) if (is.numeric(z)) z else NA_real_, 0)
  cols <- c(as.list(out), list(`Concentrations (nM)` = vnum, Avg = avg, SD = sdv, `%CV` = cv, Comments = cm))
  cols <- cols[c(setdiff(names(out), "DIL"), "DIL", "Concentrations (nM)", "Avg", "SD", "%CV", "Comments")]
  nr <- length(ord)

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Results")
  for (j in seq_along(cols)) {
    openxlsx::writeData(wb, 1, names(cols)[j], startCol = j, startRow = 1, colNames = FALSE)
    openxlsx::writeData(wb, 1, cols[[j]], startCol = j, startRow = 2, colNames = FALSE)
  }
  for (i in which(!vapply(vv, is.numeric, TRUE))) if (nzchar(vv[[i]])) openxlsx::writeData(wb, 1, as.character(vv[[i]]), startCol = tcol, startRow = i + 1, colNames = FALSE)
  openxlsx::addStyle(wb, 1, openxlsx::createStyle(fgFill = "#FFFF00"), rows = 1:(nr + 1), cols = tcol, gridExpand = TRUE, stack = TRUE)
  openxlsx::setColWidths(wb, 1, cols = seq_along(cols), widths = pmin(pmax(nchar(names(cols)) + 2, 10), 24))
  openxlsx::setColWidths(wb, 1, cols = tcol, widths = 20)
  openxlsx::freezePane(wb, 1, firstRow = TRUE)
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  drop_missing_parts(file)
  invisible(file)
}
