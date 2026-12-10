# Pre-LC-MS pooling: reading the protocol workbook ---------------------------
#
# Helpers that turn a permeability protocol workbook (Neat Peptide Stocks,
# Manifest Concentration, Plate Map) into one tidy well layout table.

#' Remove invisible characters and trim text
#'
#' Strips zero-width spaces, byte-order marks and non-breaking spaces that
#' come along when names are pasted into Excel (for example a zero-width space after "TG-3169").
#'
#' @param x A vector.
#' @return A character vector.
#' @keywords internal
clean_text <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("(*UTF8)[\\x{200B}\\x{200C}\\x{200D}\\x{2060}\\x{FEFF}]", "", x, perl = TRUE)
  x <- gsub("(*UTF8)\\x{00A0}", " ", x, perl = TRUE)
  x <- trimws(x)
  x[x %in% c("", "NA")] <- NA_character_
  x
}

#' Format an LSN or other identifier as clean text
#'
#' @param x A vector of identifiers read as text or numbers.
#' @return A character vector with no decimals or scientific notation.
#' @keywords internal
pool_clean_id <- function(x) {
  x <- clean_text(x)
  num <- suppressWarnings(as.numeric(x))
  whole <- !is.na(num) & abs(num - round(num)) < 1e-9
  x[whole] <- format(round(num[whole]), scientific = FALSE, trim = TRUE)
  x
}

#' Find a sheet by a pattern in its name
#' @keywords internal
find_sheet <- function(path, pattern) {
  sheets <- readxl::excel_sheets(path)
  hit <- sheets[grepl(pattern, clean_text(sheets), ignore.case = TRUE)]
  if (length(hit) == 0) {
    stop(sprintf("No sheet matching '%s' in %s. Sheets: %s",
                 pattern, basename(path), paste(sheets, collapse = ", ")),
         call. = FALSE)
  }
  hit[1]
}

#' Read a sheet as text and promote the first row holding all `required`
#' headers to column names
#' @keywords internal
read_table_by_header <- function(path, sheet, required) {
  raw <- readxl::read_excel(path, sheet = sheet, col_names = FALSE,
                            col_types = "text", trim_ws = FALSE,
                            .name_repair = "minimal")
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  raw0 <- raw
  raw[] <- lapply(raw, clean_text)
  req <- tolower(required)
  hdr_row <- NA_integer_
  for (i in seq_len(nrow(raw))) {
    vals <- tolower(unlist(raw[i, ], use.names = FALSE))
    if (all(req %in% vals)) { hdr_row <- i; break }
  }
  if (is.na(hdr_row)) {
    stop(sprintf("Sheet '%s' has no header row with: %s", sheet,
                 paste(required, collapse = ", ")), call. = FALSE)
  }
  hdr <- unlist(raw[hdr_row, ], use.names = FALSE)
  keep <- !is.na(hdr)
  out <- raw[-seq_len(hdr_row), keep, drop = FALSE]
  names(out) <- hdr[keep]
  out <- out[rowSums(!is.na(out)) > 0, , drop = FALSE]
  rownames(out) <- NULL
  # keep the header exactly as written, for writing results back
  attr(out, "orig_names") <- setNames(as.character(unlist(raw0[hdr_row, keep])),
                                      hdr[keep])
  out
}

#' Split a well label into plate row and column
#'
#' Accepts "1A" (column then row, as in the manifest) and "A1".
#'
#' @param well Character vector of well labels.
#' @return A data frame with `Row` (letter) and `Col` (integer).
#' @export
parse_well <- function(well) {
  w <- toupper(gsub("\\s", "", clean_text(well)))
  row <- rep(NA_character_, length(w))
  col <- rep(NA_integer_, length(w))
  a <- grepl("^[0-9]+[A-P]$", w)
  b <- grepl("^[A-P][0-9]+$", w)
  row[a] <- sub("^[0-9]+", "", w[a])
  col[a] <- as.integer(sub("[A-P]$", "", w[a]))
  row[b] <- substr(w[b], 1, 1)
  col[b] <- as.integer(substring(w[b], 2))
  bad <- !(a | b) & !is.na(w)
  if (any(bad)) {
    stop("Cannot read well label(s): ", paste(unique(well[bad]), collapse = ", "),
         call. = FALSE)
  }
  data.frame(Row = row, Col = col, stringsAsFactors = FALSE)
}

#' Plate label to a short plate id ("Plate 1" -> "1")
#' @keywords internal
plate_id <- function(x) {
  x <- clean_text(x)
  sub("^plate\\s*", "", x, ignore.case = TRUE)
}

#' Read the peptide stock table
#'
#' @param path Path to the protocol workbook.
#' @param sheet_pattern Pattern that finds the stock sheet.
#' @return Data frame with `Peptide`, `LSN`, `Lot` and `MW` (numeric).
#' @export
read_peptide_stocks <- function(path, sheet_pattern = "neat peptide stock") {
  sh <- find_sheet(path, sheet_pattern)
  tab <- read_table_by_header(path, sh, c("Peptide", "LSN", "MW"))
  nm <- tolower(names(tab))
  out <- data.frame(
    Peptide = clean_text(tab[[which(nm == "peptide")[1]]]),
    LSN     = pool_clean_id(tab[[which(nm == "lsn")[1]]]),
    Lot     = if (any(nm == "lot")) clean_text(tab[[which(nm == "lot")[1]]]) else NA_character_,
    MW      = suppressWarnings(as.numeric(tab[[which(nm == "mw")[1]]])),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$Peptide), , drop = FALSE]
  if (anyNA(out$MW)) {
    stop("Missing or non-numeric MW for: ",
         paste(out$Peptide[is.na(out$MW)], collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(out$Peptide)) {
    stop("Duplicate peptide names in stock sheet: ",
         paste(unique(out$Peptide[duplicated(out$Peptide)]), collapse = ", "),
         call. = FALSE)
  }
  out
}

#' Read the sample manifest
#'
#' @param path Path to the protocol workbook.
#' @param sheet_pattern Pattern that finds the manifest sheet.
#' @return The manifest as a data frame (all columns as text, names trimmed),
#'   with helper columns `.order`, `.PlateID`, `.Row`, `.Col`, `.LSN`.
#' @export
read_sample_manifest <- function(path, sheet_pattern = "manifest") {
  sh <- find_sheet(path, sheet_pattern)
  tab <- read_table_by_header(path, sh, c("Subject", "Treatment Compound",
                                          "Well Location"))
  pl_col <- grep("^plate$", names(tab), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(pl_col)) stop("Manifest has no 'Plate' column.", call. = FALSE)
  orig <- attr(tab, "orig_names")
  tab <- tab[!is.na(tab$Subject), , drop = FALSE]
  attr(tab, "orig_names") <- orig
  w <- parse_well(tab[["Well Location"]])
  tab$.order   <- seq_len(nrow(tab))
  tab$.PlateID <- plate_id(tab[[pl_col]])
  tab$.Row     <- w$Row
  tab$.Col     <- w$Col
  tab$.LSN     <- pool_clean_id(tab[["Treatment Compound"]])
  attr(tab, "plate_col") <- pl_col
  tab
}

#' Read the plate map
#'
#' Reads blocks headed "Plate N ..." with rows A-H and numbered columns.
#' Cells such as "GG-427 (apical)" give the peptide and the sampled
#' compartment. Blocks with no compartment tags (for example a stock plate)
#' are skipped.
#'
#' @param path Path to the protocol workbook.
#' @param sheet_pattern Pattern that finds the plate map sheet.
#' @return Data frame with `PlateID`, `Row`, `Col`, `MapPeptide`, `Compartment`.
#' @export
read_plate_map <- function(path, sheet_pattern = "plate map") {
  sh <- find_sheet(path, sheet_pattern)
  raw <- readxl::read_excel(path, sheet = sh, col_names = FALSE,
                            col_types = "text", .name_repair = "minimal")
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  raw[] <- lapply(raw, clean_text)
  comp_re <- "\\((apical|basal|basolateral|donor|receiver)\\)"
  out <- list()
  i <- 1
  n <- nrow(raw)
  while (i <= n) {
    cells <- unlist(raw[i, ], use.names = FALSE)
    hit <- grep("^plate\\s*[0-9]+", cells, ignore.case = TRUE, value = TRUE)
    if (length(hit) == 0) { i <- i + 1; next }
    pid <- sub("^plate\\s*([0-9]+).*$", "\\1", hit[1], ignore.case = TRUE)
    # column-number header: the first row after the title holding numbers
    h <- i + 1
    hdr <- rep(NA_integer_, ncol(raw))
    while (h <= min(n, i + 4)) {
      hdr <- suppressWarnings(as.integer(unlist(raw[h, ], use.names = FALSE)))
      hdr[!grepl("^[0-9]+$", unlist(raw[h, ], use.names = FALSE))] <- NA_integer_
      if (sum(!is.na(hdr)) >= 2) break
      h <- h + 1
    }
    j <- h + 1
    while (j <= n && !is.na(raw[j, 1]) && grepl("^[A-P]$", raw[j, 1])) {
      for (k in which(!is.na(hdr))) {
        v <- raw[j, k]
        if (is.na(v)) next
        cm <- regmatches(v, regexpr(comp_re, v, ignore.case = TRUE))
        if (length(cm) == 0) next
        comp <- tolower(gsub("[()]", "", cm))
        comp <- switch(comp, apical = "Apical", donor = "Apical",
                       basal = "Basal", basolateral = "Basal",
                       receiver = "Basal")
        out[[length(out) + 1]] <- data.frame(
          PlateID = pid, Row = raw[j, 1], Col = hdr[k],
          MapPeptide = clean_text(sub(comp_re, "", v, ignore.case = TRUE)),
          Compartment = comp, stringsAsFactors = FALSE)
      }
      j <- j + 1
    }
    i <- j
  }
  if (length(out) == 0) {
    return(data.frame(PlateID = character(), Row = character(), Col = integer(),
                      MapPeptide = character(), Compartment = character()))
  }
  do.call(rbind, out)
}

#' Build the well layout for pooling
#'
#' Joins the manifest (subject, plate, well, LSN) to the stock table (peptide
#' name, MW) and the plate map (sampled compartment). The manifest "Route"
#' column describes the dosing side, so the compartment of each well comes
#' from the plate map; where the plate map has no tag, `compartment_rows`
#' is used.
#'
#' @param path Path to the protocol workbook.
#' @param compartment_rows Fallback mapping of plate rows to compartment.
#' @return A list with `layout` (one row per sample well), `peptides`
#'   (stock table restricted to peptides in the manifest), `manifest`, and
#'   `issues` (a character vector of cross-check findings).
#' @export
read_pooling_inputs <- function(path,
                                compartment_rows = list(Apical = LETTERS[1:4],
                                                        Basal  = LETTERS[5:8])) {
  stocks   <- read_peptide_stocks(path)
  manifest <- read_sample_manifest(path)
  pmap     <- read_plate_map(path)
  issues   <- character()

  lay <- data.frame(
    .order  = manifest$.order,
    Subject = manifest$Subject,
    Plate   = manifest[[attr(manifest, "plate_col")]],
    PlateID = manifest$.PlateID,
    Well    = manifest[["Well Location"]],
    Row     = manifest$.Row,
    Col     = manifest$.Col,
    LSN     = manifest$.LSN,
    stringsAsFactors = FALSE
  )
  idx <- match(lay$LSN, stocks$LSN)
  if (anyNA(idx)) {
    stop("Manifest LSN(s) not in the stock sheet: ",
         paste(unique(lay$LSN[is.na(idx)]), collapse = ", "), call. = FALSE)
  }
  lay$Peptide <- stocks$Peptide[idx]
  lay$MW      <- stocks$MW[idx]

  key_l <- paste(lay$PlateID, lay$Row, lay$Col)
  key_m <- paste(pmap$PlateID, pmap$Row, pmap$Col)
  im <- match(key_l, key_m)
  lay$Compartment <- pmap$Compartment[im]
  mism <- !is.na(im) & pmap$MapPeptide[im] != lay$Peptide
  if (any(mism)) {
    issues <- c(issues, sprintf(
      "Plate map and manifest disagree at %s: map says %s, manifest LSN is %s",
      paste0("Plate ", lay$PlateID[mism], " ", lay$Well[mism]),
      pmap$MapPeptide[im[mism]], lay$Peptide[mism]))
  }
  miss <- is.na(lay$Compartment)
  if (any(miss)) {
    for (cmp in names(compartment_rows)) {
      sel <- miss & lay$Row %in% compartment_rows[[cmp]]
      lay$Compartment[sel] <- cmp
    }
    issues <- c(issues, sprintf(
      "%d well(s) had no compartment tag in the plate map; used the row rule",
      sum(miss)))
  }
  if (anyNA(lay$Compartment)) {
    stop("No compartment for wells: ",
         paste(lay$Well[is.na(lay$Compartment)], collapse = ", "), call. = FALSE)
  }
  route_col <- grep("^route$", names(manifest), ignore.case = TRUE, value = TRUE)
  if (length(route_col) == 1) {
    rt <- manifest[[route_col]]
    if (length(unique(rt)) == 1 && length(unique(lay$Compartment)) > 1) {
      issues <- c(issues, sprintf(
        "Manifest Route is '%s' for every well (dosing side); compartment was taken from the plate map",
        unique(rt)))
    }
  }
  used <- stocks[stocks$LSN %in% lay$LSN, , drop = FALSE]
  unused <- setdiff(stocks$Peptide, used$Peptide)
  if (length(unused)) {
    issues <- c(issues, paste("Stock peptides with no sample wells:",
                              paste(unused, collapse = ", ")))
  }
  lay <- lay[order(lay$.order), , drop = FALSE]
  rownames(lay) <- NULL
  list(layout = lay, peptides = used, manifest = manifest, issues = issues)
}
