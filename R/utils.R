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


#' Parse acquisition / injection times from a raw export (text, Excel serial number or ISO / US / EU formats)
#' @noRd
parse_acq_time <- function(x) {
  x <- trimws(as.character(x)); x[!nzchar(x) | x %in% c("n.a.", "NA")] <- NA_character_
  out <- as.POSIXct(rep(NA_real_, length(x)), origin = "1970-01-01", tz = "UTC")
  num <- suppressWarnings(as.numeric(x))
  ser <- !is.na(num) & num > 25000 & num < 80000                 # Excel serial date
  out[ser] <- as.POSIXct((num[ser] - 25569) * 86400, origin = "1970-01-01", tz = "UTC")
  fm <- c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%dT%H:%M:%S", "%m/%d/%Y %I:%M:%S %p", "%m/%d/%Y %I:%M %p",
          "%m/%d/%Y %H:%M:%S", "%m/%d/%Y %H:%M", "%d.%m.%Y %H:%M:%S", "%d.%m.%Y %H:%M", "%d/%m/%Y %H:%M:%S", "%d-%b-%Y %H:%M:%S",
          "%d %b %Y %H:%M:%S", "%Y-%m-%d", "%m/%d/%Y")
  for (f in fm) {
    i <- which(is.na(out) & !is.na(x)); if (!length(i)) break
    t <- as.POSIXct(strptime(x[i], f, tz = "UTC")); ok <- !is.na(t); out[i[ok]] <- t[ok]
  }
  out
}

#' Start and end of the LC-MS sequence from the acquisition times of the injections
#' The end is the start of the last injection plus the run time of the method.
#' @return list(start, end, n_inj, run_min) with NA when the raw export has no time column
#' @noRd
lcms_window <- function(dat, run_min = NA_real_) {
  tt <- if ("acq_time" %in% names(dat)) dat$acq_time else as.POSIXct(character())
  tt <- tt[!is.na(tt)]
  if (!length(tt)) return(list(start = NA, end = NA, n_inj = 0L, run_min = run_min))
  rm_ <- if (is.finite(run_min)) run_min else 0
  list(start = min(tt), end = max(tt) + rm_ * 60, n_inj = length(tt), run_min = run_min)
}

#' @noRd
fmt_window <- function(w) {
  f <- function(x) format(x, "%d %B %Y %H:%M")
  if (is.na(w$start)) return(NULL)
  c(start = f(w$start), end = f(w$end),
    span = paste0(format(as.Date(w$start)), if (as.Date(w$end) != as.Date(w$start)) paste0(" to ", format(as.Date(w$end))) else "",
                  ", ", round(as.numeric(difftime(w$end, w$start, units = "hours")), 1), " h"))
}
