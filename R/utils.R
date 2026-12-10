# Small helpers shared by all other files ------------------------------------------------

#' @noRd
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

#' Convert text to numeric; "n.a.", "NF", "INF" and blanks become NA
#' @noRd
num_clean <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  v[!is.finite(v)] <- NA_real_
  v
}

#' Strip characters that do not belong in a sample name (zero-width spaces, "?" from a failed character conversion,
#' other non-ASCII symbols). Letters, digits, ".", "_", "-", "/" and single spaces stay.
#' @noRd
clean_id <- function(x) {
  x <- iconv(as.character(x), to = "UTF-8", sub = "")
  x[is.na(x)] <- ""
  x <- gsub("[^A-Za-z0-9._/ -]", "", x)
  trimws(gsub("[ ]+", " ", x))
}

#' @noRd
pp_msg <- function(...) message("[PeptidePapp] ", ...)

#' Convert a concentration to nM. Units understood: pM, nM, uM, mM, M
#' @noRd
to_nM <- function(value, unit) {
  u <- tolower(gsub("[^A-Za-z]", "", as.character(unit)))
  f <- c(pm = 1e-3, nm = 1, um = 1e3, mm = 1e6, m = 1e9)[u]
  if (is.na(f)) stop("Unknown concentration unit '", unit, "'")
  value * unname(f)
}

#' Read a text, csv or Excel file as a list of character matrices (one per sheet)
#' @noRd
read_text_matrices <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xlsm", "xls")) {
    sh <- readxl::excel_sheets(path)
    out <- lapply(sh, function(s)
      as.matrix(as.data.frame(readxl::read_excel(path, sheet = s, col_names = FALSE,
                                                 col_types = "text", .name_repair = "minimal"))))
    names(out) <- sh
  } else {
    lines <- read_lines_any(path)
    lines <- sub("^\u00ef\u00bb\u00bf|^\ufeff", "", lines)
    sep <- if (ext %in% c("txt", "tsv", "tab") || sum(grepl("\t", head(lines, 20))) > 5) "\t" else ","
    if (sep == "\t") {
      parts <- strsplit(lines, "\t", fixed = TRUE)
    } else {
      parts <- lapply(lines, function(l) {
        con <- textConnection(l); on.exit(close(con))
        tryCatch(scan(con, what = "", sep = ",", quote = "\"", quiet = TRUE, blank.lines.skip = FALSE),
                 error = function(e) strsplit(l, ",", fixed = TRUE)[[1]])
      })
    }
    n <- max(lengths(parts), 1L)
    m <- t(vapply(parts, function(x) { length(x) <- n; x }, character(n)))
    if (!is.matrix(m)) m <- matrix(m, ncol = n)
    out <- list(m)
    names(out) <- basename(path)
  }
  lapply(out, function(m) { m[is.na(m)] <- ""; m[] <- trimws(m); m })
}

#' First column index of a header cell that matches a regex
#' @noRd
find_col <- function(hdr, rx) { j <- which(grepl(rx, hdr, ignore.case = TRUE))[1]; if (is.na(j)) NA_integer_ else j }

#' Study id taken from a file name such as "..._JC_82726_..." (first token that looks like XX_12345)
#' @noRd
guess_study_id <- function(...) {
  for (p in c(...)) {
    m <- regmatches(basename(p), regexpr("[A-Za-z]{1,4}_[0-9]{4,}", basename(p)))
    if (length(m)) return(m)
  }
  "STUDY"
}

#' Write a PNG with ragg when available, grDevices otherwise
#' @noRd
save_png <- function(plot, file, width = 7, height = 4, dpi = 200) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = width, height = height, units = "in", res = dpi)
  } else grDevices::png(file, width = width, height = height, units = "in", res = dpi, type = "cairo")
  on.exit(grDevices::dev.off())
  withCallingHandlers(print(plot), warning = function(w) if (grepl("^Removed [0-9]+ rows?", conditionMessage(w))) invokeRestart("muffleWarning"))
  invisible(file)
}

#' Format numbers for tables: significant digits, NA stays NA
#' @noRd
sig <- function(x, d = 4) ifelse(is.finite(x), signif(x, d), NA_real_)


#' Read a text file whatever its encoding (UTF-8, or Windows Latin-1 as written by Chromeleon on Windows)
#' @noRd
read_lines_any <- function(path) {
  b <- readBin(path, "raw", file.size(path))
  if (length(b) >= 3 && all(b[1:3] == as.raw(c(0xef, 0xbb, 0xbf)))) b <- b[-(1:3)]
  txt <- rawToChar(b)
  if (!validUTF8(txt)) txt <- iconv(txt, from = "latin1", to = "UTF-8", sub = "?")
  Encoding(txt) <- "UTF-8"
  x <- strsplit(txt, "\r\n|\n|\r")[[1]]
  x
}
