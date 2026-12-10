# Back-calculate the assay wells --------------------------------------------------------------------

#' Quantify rows (one peptide) against its calibration curve and set the flag
#' @noRd
quantify_rows <- function(d, cv) {
  if (is.null(cv)) {
    d$conc_meas <- NA_real_; d$flag <- "NO_CURVE"; d$conc <- NA_real_
    return(d)
  }
  d$conc_meas <- back_calc(cv$fit, d$response)
  d$flag <- dplyr::case_when(
    is.na(d$response)        ~ "NOT_FOUND",
    is.na(d$conc_meas)       ~ "OUT_OF_CURVE",
    d$conc_meas < cv$lloq    ~ "BLQ",
    d$conc_meas > cv$uloq    ~ "ALOQ",
    TRUE                     ~ "OK")
  if (!cv$ok) d$flag <- paste0(d$flag, "|CURVE_FAIL")
  if (isTRUE(cv$thin)) d$flag <- paste0(d$flag, "|THIN_CURVE")
  d$conc <- d$conc_meas * ifelse(is.finite(d$dil), d$dil, 1)
  d
}

#' Quantify the assay wells of every peptide against its own curve
#' @noRd
quantify_all <- function(dat, curves) {
  d <- dat %>% filter(own_row, cls == "SAMPLE")
  out <- lapply(split(d, d$analyte), function(z) quantify_rows(z, curves[[z$analyte[1]]]))
  dplyr::bind_rows(out)
}
