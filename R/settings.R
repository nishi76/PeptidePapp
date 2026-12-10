# Default settings and the YAML override -----------------------------------------------------

#' Path of a file shipped in inst/extdata (works installed and when the R files are sourced)
#' @noRd
pp_extdata <- function(f) {
  here <- getOption("PeptidePapp.root", default = NULL)     # set by run_app.R when the R files are sourced
  if (!is.null(here) && file.exists(file.path(here, "inst", "extdata", f))) return(file.path(here, "inst", "extdata", f))
  system.file("extdata", f, package = "PeptidePapp")
}

#' Build the settings list: package defaults, then the YAML file, then explicit overrides
#' @param settings_file optional path of a YAML settings file (see inst/extdata/settings.yml)
#' @param ... settings overrides, e.g. response = "area"
#' @return named list of settings
#' @export
load_settings <- function(settings_file = NULL, ...) {
  base <- pp_extdata("settings.yml")
  s <- if (nzchar(base)) yaml::read_yaml(base) else list()
  if (!is.null(settings_file) && nzchar(settings_file) && file.exists(settings_file)) {
    u <- yaml::read_yaml(settings_file)
    for (k in names(u)) s[[k]] <- u[[k]]
    pp_msg("Settings read from ", settings_file)
  }
  ov <- list(...)
  for (k in names(ov)) s[[k]] <- ov[[k]]
  # weighting: none, 1/x or 1/x2 (weight_pow 0, 1, 2 is also accepted)
  if (!is.null(s$weighting)) {
    w <- gsub("[^a-z0-9]", "", tolower(as.character(s$weighting)))
    s$weight_pow <- switch(w, none = 0, noweighting = 0, `1` = 0, `1x` = 1, `1x2` = 2, `1x^2` = 2, stop("weighting must be none, 1/x or 1/x2"))
  }
  stopifnot(s$model %in% c("auto", "linear", "quadratic", "bilinear"), s$response %in% c("ratio", "area"), s$weight_pow %in% 0:2)
  # figures on the compound sheets: any of calibration, bias, istd; "all" or "none"
  sp <- tolower(as.character(unlist(s$sheet_plots)))
  if (length(sp) == 0 || any(sp %in% c("none", "false", "no"))) sp <- character()
  if (any(sp %in% c("all", "true", "yes"))) sp <- c("calibration", "bias", "istd", "xic", "ms2")
  if (!all(sp %in% c("calibration", "bias", "istd", "xic", "ms2"))) stop("sheet_plots must be none, all or any of calibration, bias, istd, xic, ms2")
  s$sheet_plots <- sp
  s$std_levels_nM <- as.numeric(unlist(s$std_levels_nM))
  s$plate_side <- unlist(s$plate_side)
  s
}
