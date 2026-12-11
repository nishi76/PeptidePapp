# Weighted calibration curves ---------------------------------------------------------------------

#' @noRd
# weighting by the nominal amount ("x", Chromeleon 1/Amount) or by the measured response ("y", Chromeleon 1/Response)
weight_label <- function(settings) {
  wv <- if (is.null(settings$weight_var)) "x" else settings$weight_var
  if (identical(wv, "y")) c("none", "1/response", "1/response^2")[match(settings$weight_pow, 0:2)]
  else c("none", "1/x", "1/x^2")[match(settings$weight_pow, 0:2)]
}

#' Regression of response on nominal amount.
#' model: "linear", "quadratic" or "bilinear" (two linear segments; the breakpoint is the standard level
#' that gives the smallest weighted residual sum, with at least 3 levels per segment).
#' wp: weighting power, 0 = none, 1 = 1/x, 2 = 1/x^2.
#' wv: what is weighted, "x" = nominal amount (default), "y" = the measured response of each standard.
#' @noRd
fit_curve <- function(d, model, wp, wv = "x") {
  if (is.null(wv)) wv <- "x"
  base <- if (identical(wv, "y")) pmax(abs(d$response), .Machine$double.eps) else d$nominal
  d$w <- 1 / base^wp
  if (model == "linear") return(lm(response ~ nominal, data = d, weights = w))
  if (model == "quadratic") return(lm(response ~ nominal + I(nominal^2), data = d, weights = w))
  u <- sort(unique(d$nominal))
  if (length(u) < 6) return(lm(response ~ nominal, data = d, weights = w))     # too few levels for two segments
  best <- NULL
  for (bp in u[3:(length(u) - 2)]) {
    lo <- lm(response ~ nominal, data = d[d$nominal <= bp, ], weights = w)
    hi <- lm(response ~ nominal, data = d[d$nominal >= bp, ], weights = w)
    sse <- sum(d$w[d$nominal <= bp] * resid(lo)^2) + sum(d$w[d$nominal >= bp] * resid(hi)^2)
    if (is.null(best) || sse < best$sse) best <- list(lo = lo, hi = hi, bp = bp, sse = sse)
  }
  structure(list(low = best$lo, high = best$hi, bp = best$bp, d = d, wp = wp, wv = wv), class = "bilin")
}

#' @noRd
fit_predict <- function(fit, x) {
  if (inherits(fit, "bilin")) {
    pl <- predict(fit$low, data.frame(nominal = x)); ph <- predict(fit$high, data.frame(nominal = x))
    ifelse(x <= fit$bp, pl, ph)
  } else predict(fit, data.frame(nominal = x))
}

#' @noRd
fit_r2 <- function(fit) {
  if (!inherits(fit, "bilin")) return(summary(fit)$r.squared)
  d <- fit$d; w <- d$w; y <- d$response
  yh <- fit_predict(fit, d$nominal); yb <- sum(w * y) / sum(w)
  1 - sum(w * (y - yh)^2) / sum(w * (y - yb)^2)
}

# intercept, slope, quadratic term, and for bilinear the breakpoint and the high segment
#' @noRd
fit_coefs <- function(fit) {
  if (inherits(fit, "bilin")) {
    a <- unname(coef(fit$low)); b <- unname(coef(fit$high))
    return(list(intercept = a[1], slope = a[2], quad = NA_real_, bp = fit$bp, intercept_high = b[1], slope_high = b[2]))
  }
  cf <- unname(coef(fit))
  list(intercept = cf[1], slope = cf[2], quad = if (length(cf) == 3) cf[3] else NA_real_, bp = NA_real_, intercept_high = NA_real_, slope_high = NA_real_)
}

#' @noRd
choose_model <- function(d, settings) {
  if (settings$model %in% c("linear", "quadratic", "bilinear")) return(settings$model)
  if (length(unique(d$nominal)) < 6) return("linear")
  q <- fit_curve(d, "quadratic", settings$weight_pow, settings$weight_var)
  p <- summary(q)$coefficients["I(nominal^2)", "Pr(>|t|)"]
  if (!is.na(p) && p < 0.05) "quadratic" else "linear"
}

#' Inverse prediction. For the quadratic both roots are computed and the one closest to the
#' linear estimate is kept; for the bilinear the segment is chosen from the response at the breakpoint.
#' NA when the response lies outside the curve.
#' @noRd
back_calc <- function(fit, y) {
  if (inherits(fit, "bilin")) {
    a <- unname(coef(fit$low)); b <- unname(coef(fit$high))
    yb <- a[1] + a[2] * fit$bp
    return(ifelse(is.na(y), NA_real_, ifelse(y <= yb, (y - a[1]) / a[2], (y - b[1]) / b[2])))
  }
  cf <- unname(coef(fit))
  if (length(cf) == 2) return((y - cf[1]) / cf[2])
  c0 <- cf[1]; b <- cf[2]; a <- cf[3]
  vapply(y, function(yy) {
    if (is.na(yy)) return(NA_real_)
    lin <- (yy - c0) / b
    if (abs(a) < 1e-15) return(lin)
    D <- b^2 - 4 * a * (c0 - yy)
    if (D < 0) return(NA_real_)
    r <- c((-b + sqrt(D)) / (2 * a), (-b - sqrt(D)) / (2 * a))
    r[which.min(abs(r - lin))]
  }, numeric(1))
}

#' Fit the curve of one peptide. Standards switched off by the analyst (user_excl) are never
#' used; failing standards are dropped one at a time while min_levels and min_frac hold.
#' @noRd
build_curve <- function(d, settings) {
  d <- d %>% filter(nominal > 0, is.finite(response)) %>% arrange(nominal, inj_no) %>% as.data.frame()
  if (is.null(d$user_excl)) d$user_excl <- FALSE
  d$user_excl[is.na(d$user_excl)] <- FALSE
  if (length(unique(d$nominal[!d$user_excl])) < settings$min_levels) return(NULL)
  analyte <- d$analyte[1]
  d$excluded <- d$user_excl
  n_elig <- sum(!d$user_excl)
  repeat {
    use <- d[!d$excluded, ]
    mod <- choose_model(use, settings)
    fit <- fit_curve(use, mod, settings$weight_pow, settings$weight_var)
    d$backcalc <- back_calc(fit, d$response)
    d$bias_pct <- 100 * (d$backcalc - d$nominal) / d$nominal
    lloq <- min(use$nominal); uloq <- max(use$nominal)
    tol  <- ifelse(d$nominal == lloq, settings$tol_lloq, settings$tol_std) * 100
    d$pass <- !is.na(d$bias_pct) & abs(d$bias_pct) <= tol
    bad <- which(!d$excluded & !d$pass)
    if (length(bad) == 0 || !isTRUE(settings$auto_drop)) break
    worst <- bad[which.max(abs(ifelse(is.na(d$bias_pct[bad]), Inf, d$bias_pct[bad])))]
    trial <- d$excluded; trial[worst] <- TRUE
    keep <- d[!trial, ]
    if (length(unique(keep$nominal)) < settings$min_levels || nrow(keep) / n_elig < settings$min_frac) break
    d$excluded[worst] <- TRUE
  }
  act <- !d$excluded
  ends_ok <- all(d$pass[act & d$nominal %in% c(lloq, uloq)])
  n_lev <- length(unique(d$nominal[act]))
  # %CV between replicate standards of the same level (back-calculated amounts)
  lvl_cv <- tapply(d$backcalc[act], d$nominal[act], function(v) { v <- v[is.finite(v)]; if (length(v) > 1 && mean(v) > 0) 100 * sd(v) / mean(v) else NA_real_ })
  max_cv <- if (all(is.na(lvl_cv))) NA_real_ else max(lvl_cv, na.rm = TRUE)
  cv_ok <- is.null(settings$tol_cv) || is.na(settings$tol_cv) || is.na(max_cv) || max_cv <= 100 * settings$tol_cv
  ok <- n_lev >= settings$min_levels && sum(d$pass & act) / n_elig >= settings$min_frac && ends_ok && cv_ok
  grid <- exp(seq(log(min(d$nominal)), log(max(d$nominal)), length.out = 200))
  list(analyte = analyte, data = d, fit = fit, model = if (inherits(fit, "bilin")) "bilinear" else mod, lloq = lloq, uloq = uloq, ok = ok,
       n_levels = n_lev, thin = n_lev < settings$thin_levels, max_level_cv = max_cv, cv_ok = cv_ok,
       pred = data.frame(analyte = analyte, nominal = grid, response = fit_predict(fit, grid)))
}

#' Calibration curves for all peptides. `std` holds the calibration standards with
#' analyte, nominal, response, inj_no and user_excl.
#' @noRd
build_curves <- function(std, settings) {
  parts <- std %>% group_by(analyte) %>% group_split()
  cl <- lapply(parts, build_curve, settings = settings)
  names(cl) <- vapply(parts, function(z) z$analyte[1], character(1))
  skipped <- names(cl)[vapply(cl, is.null, logical(1))]
  if (length(skipped)) pp_msg("No usable curve (fewer than ", settings$min_levels, " levels): ", paste(skipped, collapse = ", "))
  Filter(Negate(is.null), cl)
}

#' @noRd
curve_equation <- function(cv) {
  f <- function(x) formatC(x, digits = 4, format = "g")
  sg <- function(x) paste(if (x < 0) "-" else "+", f(abs(x)))
  k <- fit_coefs(cv$fit)
  if (inherits(cv$fit, "bilin"))
    return(paste0("x <= ", k$bp, ": y = ", f(k$slope), " x ", sg(k$intercept), ";  x > ", k$bp, ": y = ", f(k$slope_high), " x ", sg(k$intercept_high)))
  if (is.na(k$quad)) paste0("y = ", f(k$slope), " x ", sg(k$intercept))
  else paste0("y = ", f(k$quad), " x^2 ", sg(k$slope), " x ", sg(k$intercept))
}

#' @noRd
curve_table <- function(cl, settings) {
  dplyr::bind_rows(lapply(cl, function(cv) {
    k <- fit_coefs(cv$fit)
    tibble::tibble(analyte = cv$analyte, model = cv$model, weighting = weight_label(settings),
                   intercept = k$intercept, slope = k$slope, quad = k$quad,
                   breakpoint = k$bp, intercept_high = k$intercept_high, slope_high = k$slope_high,
                   weighted_R2 = fit_r2(cv$fit), n_std = nrow(cv$data),
                   n_excluded = sum(cv$data$excluded), n_user_excluded = sum(cv$data$user_excl),
                   n_levels = cv$n_levels, thin = cv$thin, max_level_CV = cv$max_level_cv, LLOQ = cv$lloq, ULOQ = cv$uloq,
                   unit = settings$conc_unit, curve_ok = cv$ok, equation = curve_equation(cv))
  }))
}

#' Read analyst exclusions (columns analyte, inj_no, sample_name, reason) and mark the standards
#' @noRd
apply_exclusions <- function(dat, file) {
  dat$user_excl <- FALSE; dat$excl_reason <- NA_character_
  used <- tibble::tibble()
  if (!is.null(file) && !is.na(file) && file.exists(file)) {
    ex <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
    names(ex) <- tolower(trimws(names(ex)))
    for (col in c("analyte", "inj_no", "sample_name", "reason")) if (!col %in% names(ex)) ex[[col]] <- ""
    ex <- ex[nzchar(trimws(ex$analyte)) & (nzchar(trimws(ex$inj_no)) | nzchar(trimws(ex$sample_name))), , drop = FALSE]
    for (i in seq_len(nrow(ex))) {
      hit <- dat$cls == "STD" & dat$analyte == trimws(ex$analyte[i])
      hit <- hit & if (nzchar(trimws(ex$inj_no[i]))) dat$inj_no == suppressWarnings(as.integer(ex$inj_no[i]))
                   else dat$name == trimws(ex$sample_name[i])
      hit[is.na(hit)] <- FALSE
      if (!any(hit)) { warning("Exclusion row ", i, " (", ex$analyte[i], " ", ex$inj_no[i], ex$sample_name[i], ") matched no calibrator"); next }
      dat$user_excl[hit] <- TRUE
      dat$excl_reason[hit] <- ifelse(nzchar(trimws(ex$reason[i])), trimws(ex$reason[i]), "analyst exclusion")
    }
    used <- dat %>% filter(user_excl) %>% select(analyte, inj_no, name, nominal, area, reason = excl_reason) %>% arrange(analyte, inj_no)
    if (nrow(used)) pp_msg("Calibrators excluded by the analyst: ", nrow(used), " injections (", paste(unique(used$analyte), collapse = ", "), ")")
  }
  list(dat = dat, used = used)
}
