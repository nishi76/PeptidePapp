# Reader for the measured-compound file (txt, csv or xlsx) ------------------------------------

#' Read the Chromeleon peak table
#'
#' Blocks format: each block starts at a cell that reads "Inj." and holds one peptide
#' (Inj., Injection Name, Type, Level, Vial, Volume, RT, Expected RT, Quant Ion, Area, Amount,
#' Theo. Amt, Concentration, RF, ISTD Amount, ISTD Area, Comment, then a units row, a
#' "MS Quantitation Peak" row and the peptide name row). Blocks may be stacked, side by side
#' or on separate sheets.
#' Long format (fallback): a table with one row per peptide and injection and the columns
#' analyte, injection name, area, ISTD area (optional: inj_no, type, level, theo, rt, comment).
#' @return list(data = tibble, unit = "nM", format = "blocks"|"long")
#' @param path path of the Chromeleon peak table (txt, csv or xlsx)
#' @export
read_raw_peaks <- function(path) {
  mats <- read_text_matrices(path)
  has_inj <- any(vapply(mats, function(m) any(grepl("^inj\\.?$", tolower(m))), logical(1)))
  if (has_inj) {
    d <- parse_peak_blocks(mats)
    fmt <- "blocks"
  } else {
    d <- parse_long_table(mats[[1]])
    fmt <- "long"
  }
  unit <- names(sort(table(na.omit(d$units)), decreasing = TRUE))[1]
  if (is.null(unit) || is.na(unit) || !nzchar(unit)) unit <- "nM"
  pp_msg("Read ", nrow(d), " rows for ", dplyr::n_distinct(d$analyte), " peptides (", fmt, " format) from ", basename(path))
  if (any(!is.na(d$acq_time))) pp_msg("   acquisition times found: ", format(min(d$acq_time, na.rm = TRUE), "%Y-%m-%d %H:%M"), " to ", format(max(d$acq_time, na.rm = TRUE), "%Y-%m-%d %H:%M"))
  list(data = d, unit = unit, format = fmt)
}

#' @noRd
parse_peak_blocks <- function(mats) {
  out <- list()
  for (m in mats) {
    hit <- which(matrix(grepl("^inj\\.?$", tolower(m)), nrow(m)), arr.ind = TRUE)
    for (k in seq_len(nrow(hit))) {
      r <- hit[k, 1]; c0 <- hit[k, 2]
      nxt  <- hit[hit[, 1] == r & hit[, 2] > c0, 2]
      cols <- c0:(if (length(nxt)) min(nxt) - 1 else ncol(m))
      hdr  <- tolower(trimws(paste(m[r, cols], m[min(r + 1, nrow(m)), cols])))
      col_of <- function(rx) { j <- find_col(hdr, rx); if (is.na(j)) NA_integer_ else cols[j] }
      d1 <- r + 1
      while (d1 <= min(r + 8, nrow(m)) && !grepl("^[0-9]+$", m[d1, c0])) d1 <- d1 + 1
      if (d1 > nrow(m) || !grepl("^[0-9]+$", m[d1, c0])) next
      r2 <- d1
      while (r2 <= nrow(m) && grepl("^[0-9]+$", m[r2, c0])) r2 <- r2 + 1
      rows <- d1:(r2 - 1)
      get <- function(rx) { j <- col_of(rx); if (is.na(j)) rep(NA_character_, length(rows)) else m[rows, j] }
      # peptide name: first non-empty cell of the rows just above the data that is not the "MS Quantitation Peak" label
      peak <- NA_character_
      for (rr in c(d1 - 1, d1 - 2)) {
        if (rr < 1) next
        cand <- m[rr, cols]; cand <- cand[nzchar(cand) & !grepl("quantitation|selected peak", cand, ignore.case = TRUE)]
        if (length(cand)) { peak <- cand[1]; break }
      }
      ca <- col_of("^amount")
      unit <- if (!is.na(ca)) m[min(r + 1, nrow(m)), ca] else ""
      out[[length(out) + 1]] <- tibble::tibble(
        inj_no = as.integer(m[rows, c0]), name = get("^injection"),
        type = get("^type"), level = num_clean(get("^level")),
        analyte = peak, rt = num_clean(get("^rt")), area = num_clean(get("^area")),
        amount = num_clean(get("^amount")), theo = num_clean(get("^theo")),
        istd_area = num_clean(get("^istd ar")), raw_comment = get("^comment"), quant_ion = get("^quant"),
        vial = get("^vial"), inj_vol = num_clean(get("^volume")),
        acq_time = parse_acq_time(get("inject(ion)?.*(date|time)|acqui|^date")),
        units = if (nzchar(unit)) unit else NA_character_)
    }
  }
  if (!length(out)) stop("No block with an 'Inj.' header and numbered injections was found.")
  d <- dplyr::bind_rows(out)
  d$type[is.na(d$type)] <- ""
  d
}

#' @noRd
parse_long_table <- function(m) {
  hr <- which(rowSums(m != "") >= 3)[1]
  nm <- tolower(gsub("[^A-Za-z]", "", m[hr, ]))
  body <- m[(hr + 1):nrow(m), , drop = FALSE]
  body <- body[rowSums(body != "") > 0, , drop = FALSE]
  pick <- function(...) { for (p in c(...)) { j <- which(nm == p)[1]; if (!is.na(j)) return(body[, j]) }; rep(NA_character_, nrow(body)) }
  d <- tibble::tibble(
    inj_no = suppressWarnings(as.integer(pick("injno", "inj", "injection", "injectionnumber"))),
    name = pick("injectionname", "samplename", "sample", "name"),
    type = pick("type", "sampletype"), level = num_clean(pick("level")),
    analyte = pick("analyte", "compound", "peptide", "component"),
    rt = num_clean(pick("rt", "retentiontime")), area = num_clean(pick("area", "analytepeakarea", "peakarea")),
    amount = num_clean(pick("amount")), theo = num_clean(pick("theoamt", "nominal", "theo")),
    istd_area = num_clean(pick("istdarea", "isarea", "ispeakarea")),
    raw_comment = pick("comment"), units = pick("units", "unit"),
    vial = pick("vial", "position", "posn"), inj_vol = num_clean(pick("volume", "injectionvolume", "injvolume")),
    acq_time = parse_acq_time(pick("injectiondatetime", "injectiondate", "injectiontime", "acquisitiondatetime", "acquisitiondate",
                                   "acquisitiontime", "acqtime", "acqdate", "datetime", "date")))
  if (all(is.na(d$analyte)) || all(is.na(d$name)))
    stop("Long-format table needs at least the columns 'analyte' and 'injection name'.")
  if (all(is.na(d$inj_no))) d$inj_no <- seq_len(nrow(d))
  d$type[is.na(d$type)] <- ""
  d
}
