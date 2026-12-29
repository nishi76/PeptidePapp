# Toxicokinetic (TK) concentration-time analysis ---------------------------------------------------
#
# One Chromeleon raw-data workbook (calibrators CAL<n>-A / CAL<n>-B and samples named <subject>_<hour>h with an
# optional " DIL<n>" suffix) plus the LIMS shipping manifest give a concentration workbook in the sponsor layout
# (Concentration, Method, Information, Summary), with NCA, calibration and plot sheets added.
#
# Author: Nishikant Wase, PhD (ORCID 0000-0002-8955-3300). Independent personal project. Research use only. MIT license.

#' @noRd
tk_names <- function(x) trimws(gsub("[\r\n ]+", " ", x))

#' Read the LIMS shipping manifest (first sheet, header cells may contain line breaks)
#' @noRd
tk_read_manifest <- function(file) {
  m <- readxl::read_excel(file, sheet = 1, .name_repair = "minimal", col_types = "text")
  names(m) <- tk_names(names(m))
  m <- m[, !duplicated(names(m)), drop = FALSE]
  m <- m[rowSums(!is.na(m)) > 0, , drop = FALSE]
  if (!all(c("Subject", "Hour Nominal") %in% names(m))) stop("Manifest needs the columns 'Subject' and 'Hour Nominal'.")
  m$.subject <- trimws(as.character(m$Subject))
  m$.hour <- suppressWarnings(as.numeric(m$`Hour Nominal`))
  if ("Minute Nominal" %in% names(m)) m$.hour <- m$.hour + dplyr::coalesce(suppressWarnings(as.numeric(m$`Minute Nominal`)), 0) / 60
  m
}

#' Split the injections into calibrators (CAL<n>-<set>) and samples (<subject>_<hour>h[ DIL<n>]).
#' dil_overrides: named numeric, names are subjects, for example c("3502" = 50).
#' @noRd
tk_parse_injections <- function(raw, dil_overrides = NULL) {
  nm <- trimws(raw$name)
  is_cal <- grepl("^CAL[ _]?[0-9]+([-_ ]?[A-Za-z0-9]+)?$", nm, ignore.case = TRUE)
  std <- raw[is_cal, , drop = FALSE]
  std$level <- as.integer(sub("^CAL[ _]?([0-9]+).*$", "\\1", trimws(std$name), ignore.case = TRUE))
  sfx <- sub("^CAL[ _]?[0-9]+[-_ ]?", "", trimws(std$name), ignore.case = TRUE)
  std$set <- ifelse(nzchar(sfx), toupper(sfx), "A")
  lv <- std[is.finite(std$theo), ] %>% dplyr::group_by(level) %>% dplyr::summarise(nominal = dplyr::first(theo), .groups = "drop")
  std <- std %>% dplyr::select(-dplyr::any_of("nominal")) %>% dplyr::left_join(lv, by = "level")
  rx <- "^([A-Za-z0-9-]+?)_([0-9]+(?:\\.[0-9]+)?)\\s*h(?:\\s*DIL\\s*([0-9]+(?:\\.[0-9]+)?))?\\s*$"
  mt <- regmatches(nm, regexec(rx, nm, ignore.case = TRUE, perl = TRUE))
  ok <- lengths(mt) == 4 & !is_cal
  sm <- raw[ok, , drop = FALSE]
  mm <- do.call(rbind, mt[ok])
  sm$subject <- mm[, 2]; sm$hour <- as.numeric(mm[, 3])
  sm$dil_tag <- ifelse(nzchar(mm[, 4]), as.numeric(mm[, 4]), NA_real_)
  sm$dil <- dplyr::coalesce(sm$dil_tag, 1)
  if (length(dil_overrides)) {
    ov <- dil_overrides[match(sm$subject, names(dil_overrides))]
    sm$dil <- unname(ifelse(is.na(ov), sm$dil, as.numeric(ov)))
  }
  list(std = std, samples = sm, ignored = raw[!is_cal & !ok, , drop = FALSE])
}

#' Calibration and quantification. curve_mode "average" (default) averages the responses of the replicate standards at each
#' level (the calibrator sets) and fits one curve to the level means. A replicate %CV above tol_cv fails the curve (cv_action "flag",
#' the default) or removes the level from the fit ("exclude").
#' "interpolate" fits each set on its own and interpolates the two results by injection order, "A" or "B" use one set,
#' "combined" fits every standard in one curve.
#' @noRd
tk_quantify <- function(std, sm, settings, curve_mode = "average", lloq = 0) {
  std$user_excl <- std$nominal < lloq
  sets <- unique(std$set); sets <- sets[order(vapply(sets, function(s) mean(std$inj_no[std$set == s]), numeric(1)))]
  if (curve_mode %in% sets) { std <- std[std$set == curve_mode, ]; sets <- curve_mode; curve_mode <- "single" }
  if (length(sets) == 1 && !curve_mode %in% c("single", "average")) curve_mode <- "single"
  d0 <- sm; d0$own_row <- TRUE; d0$cls <- "SAMPLE"
  levels_tbl <- NULL
  if (curve_mode == "average") {
    lv <- std[is.finite(std$response) & is.finite(std$nominal), ] %>% dplyr::group_by(nominal) %>%
      dplyr::summarise(analyte = dplyr::first(analyte), n = dplyr::n(), sd = if (dplyr::n() > 1) stats::sd(response) else NA_real_, response = mean(response),
                       area = mean(area, na.rm = TRUE), inj_no = min(inj_no), .groups = "drop") %>% dplyr::arrange(nominal)
    lv$cv <- ifelse(is.finite(lv$sd) & lv$response > 0, 100 * lv$sd / lv$response, NA_real_)
    lv$cv_fail <- is.finite(lv$cv) & lv$cv > 100 * settings$tol_cv
    avg <- data.frame(analyte = lv$analyte, nominal = lv$nominal, response = lv$response, inj_no = lv$inj_no, name = paste0("Mean of level ", seq_len(nrow(lv))),
                      area = lv$area, user_excl = lv$nominal < lloq | (identical(settings$cv_action, "exclude") & lv$cv_fail), stringsAsFactors = FALSE)
    cv1 <- build_curve(avg, settings)
    if (is.null(cv1)) stop("Fewer than ", settings$min_levels, " calibration levels at or above the LLOQ.")
    # replicate %CV is an acceptance criterion of the curve (as in the permeability analysis); the levels stay in the fit
    used <- cv1$data$nominal[!cv1$data$excluded]
    cvu <- lv$cv[lv$nominal %in% used]
    cv1$max_level_cv <- if (all(is.na(cvu))) NA_real_ else max(cvu, na.rm = TRUE)
    cv1$cv_ok <- is.na(cv1$max_level_cv) || cv1$max_level_cv <= 100 * settings$tol_cv
    cv1$ok <- cv1$ok && cv1$cv_ok
    cv <- list(average = cv1)
    q1 <- quantify_rows(d0, cv1)
    d0$conc_meas_1 <- q1$conc_meas; d0$conc_1 <- NA_real_; d0$conc_2 <- NA_real_; d0$w <- NA_real_; d0$flag <- q1$flag; d0$conc <- q1$conc
    wide <- std[is.finite(std$response), ] %>% dplyr::select(nominal, set, response) %>% dplyr::group_by(nominal, set) %>% dplyr::summarise(response = mean(response), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = set, values_from = response, names_prefix = "Set ")
    levels_tbl <- lv %>% dplyr::left_join(cv1$data[, c("nominal", "backcalc", "bias_pct", "pass", "excluded")], by = "nominal") %>% dplyr::left_join(wide, by = "nominal")
  } else if (curve_mode == "combined") {
    cv <- list(all = build_curve(std, settings)); q <- quantify_rows(d0, cv$all)
    d0$conc_meas_1 <- q$conc_meas; d0$conc_1 <- q$conc; d0$conc_2 <- q$conc; d0$flag <- q$flag; d0$w <- NA_real_
    d0$conc <- q$conc
  } else {
    first <- sets[1]; last <- sets[length(sets)]
    cv <- list(); cv[[first]] <- build_curve(std[std$set == first, ], settings)
    if (last != first) cv[[last]] <- build_curve(std[std$set == last, ], settings)
    q1 <- quantify_rows(d0, cv[[first]]); q2 <- if (last != first) quantify_rows(d0, cv[[last]]) else q1
    pos1 <- mean(std$inj_no[std$set == first]); pos2 <- mean(std$inj_no[std$set == last])
    w <- if (last == first) rep(0, nrow(d0)) else pmin(1, pmax(0, (d0$inj_no - pos1) / (pos2 - pos1)))
    d0$conc_meas_1 <- q1$conc_meas; d0$conc_meas_2 <- q2$conc_meas
    d0$conc_1 <- q1$conc; d0$conc_2 <- q2$conc; d0$w <- w
    d0$conc <- (1 - w) * q1$conc + w * q2$conc
    fl <- function(a, b) { t <- unique(unlist(strsplit(c(a, b), "\\|"))); t <- t[!is.na(t) & t != "OK"]; if (length(t)) paste(sort(t), collapse = "|") else "OK" }
    d0$flag <- mapply(fl, q1$flag, q2$flag, USE.NAMES = FALSE)
  }
  d0$spread <- pmax(d0$conc_1, d0$conc_2) / pmin(d0$conc_1, d0$conc_2)
  lloq_v <- max(vapply(cv, function(z) z$lloq, numeric(1))); uloq_v <- min(vapply(cv, function(z) z$uloq, numeric(1)))
  list(samples = d0, curves = cv, sets = sets, mode = curve_mode, lloq = lloq_v, uloq = uloq_v, std = std, levels = levels_tbl)
}

#' Blank interference per calibrator set: the reference blank is the median area of the blank injections (names starting
#' MB, Blank or BLK, not the injection after the top standard) within 8 injections of the set. The lowest usable level is the
#' first standard whose area is at least blank_factor (default 5, that is blank at most 20%) times the reference blank.
#' @noRd
tk_blank_check <- function(raw, std, blank_factor = 5) {
  bl <- raw[grepl("^(MB|Blank|BLK)", trimws(raw$name), ignore.case = TRUE) & !grepl("ULOQ", raw$name, ignore.case = TRUE) & is.finite(raw$area), ]
  out <- lapply(unique(std$set), function(k) {
    ss <- std[std$set == k, ]; lo <- min(ss$inj_no) - 8; hi <- max(ss$inj_no) + 8
    ref <- bl$area[bl$inj_no >= lo & bl$inj_no <= hi]
    ref <- if (length(ref)) median(ref) else NA_real_
    lv <- ss %>% dplyr::group_by(nominal) %>% dplyr::summarise(area = mean(area), .groups = "drop") %>% dplyr::arrange(nominal)
    okl <- if (is.finite(ref)) lv$nominal[lv$area >= blank_factor * ref] else lv$nominal
    data.frame(Curve = k, `Reference blank area` = ref, `Blanks used` = sum(bl$inj_no >= lo & bl$inj_no <= hi), `Lowest standard (ng/mL)` = lv$nominal[1], `Area at lowest standard` = lv$area[1],
               `Lowest level at 5x blank (ng/mL)` = if (length(okl)) min(okl) else NA_real_, check.names = FALSE)
  })
  dplyr::bind_rows(out)
}

# one result per animal and time: the last injection with a peak (a re-injection replaces a failed injection)
#' @noRd
tk_pick_injection <- function(q) {
  s <- q$samples
  s$valid <- is.finite(s$area)
  s <- s %>% dplyr::arrange(subject, hour, inj_no) %>% dplyr::group_by(subject, hour) %>%
    dplyr::mutate(n_inj = dplyr::n(), used = valid & dplyr::row_number() == max(c(0, which(valid)))) %>% dplyr::ungroup()
  q$samples <- s
  q
}

#' Sponsor-layout concentration table, one row per manifest sample
#' @noRd
tk_concentration_table <- function(q, man, analyte, lloq, species = NA_character_, study = NA_character_) {
  cols <- c("Treatment Compound", "Treatment Lot Number", "Study", "Species", "Subject Alias", "Dose", "Dose Units", "Hour Nominal", "Minute Nominal", "Route",
            "Treatment Vehicle", "Start Date", "End Date", "Biological Matrix", "ContainerID", "ContainerBarcode", "Export DateTime", "Custom ID", "Subject Group",
            "Study Day", "Period", "Treatment ID", "Formulation", "Fasted Fed", "Dosing Date/Time", "Regimen", "Placebo Treatment", "Subject", "Gender", "Age",
            "Height", "Weight", "Placebo Subject", "Split", "Sample Condition", "Sample Requisition", "Sample Draw Vol/Tube", "Sample Anticoagulant", "Sample Comments",
            "Radiolabeled", "Visit", "Volume", "Week", "Year", "Treatment Dose Vol/Body Wgt", "Treatment Dose Number", "Treatment Therapeutic Class", "Treatment Potency",
            "Treatment Description", "Day Nominal", "Start Day Nominal", "Start Hour Nominal", "Start Minute Nominal", "Time Text", "Dummy", "Concentration (ng/mL)", "Comments")
  used <- q$samples[q$samples$used, c("subject", "hour", "conc", "flag", "dil", "n_inj", "inj_no", "area")]
  m <- man %>% dplyr::left_join(used, by = c(".subject" = "subject", ".hour" = "hour"))
  out <- as.data.frame(matrix(NA, nrow(m), length(cols), dimnames = list(NULL, cols)), stringsAsFactors = FALSE)
  for (cn in intersect(cols, names(m))) out[[cn]] <- m[[cn]]
  out[["Treatment Compound"]] <- analyte
  if (!is.na(species)) out[["Species"]] <- species
  if (!is.na(study) || "Study ID" %in% names(m)) out[["Study"]] <- if ("Study ID" %in% names(m)) m[["Study ID"]] else study
  if ("Barcode ID" %in% names(m) && all(is.na(out[["ContainerBarcode"]]))) out[["ContainerBarcode"]] <- m[["Barcode ID"]]
  for (cn in c("Dose", "Hour Nominal", "Minute Nominal", "Subject Group", "Day Nominal")) out[[cn]] <- suppressWarnings(as.numeric(out[[cn]]))
  out[["Subject Alias"]] <- dplyr::coalesce(out[["Subject Alias"]], out[["Subject"]])
  out[["Dummy"]] <- "XXXX"
  dil <- dplyr::coalesce(m$dil, 1)
  eff <- lloq * dil
  blq <- !is.na(m$conc) & m$conc < eff
  conc <- ifelse(is.finite(m$conc) & !blq, m$conc, NA_real_)
  out[["Concentration (ng/mL)"]] <- conc
  note <- character(nrow(m))
  add <- function(v, txt) ifelse(v, ifelse(nzchar(note), paste(note, txt, sep = "; "), txt), note)
  note <- add(blq, paste0("BLQ < ", signif(eff, 4), " ng/mL"))
  note <- add(!is.na(m$conc) & !blq & dil > 1, paste0("Diluted ", dil, "X"))
  note <- add(!is.na(m$conc) & grepl("ALOQ", dplyr::coalesce(m$flag, "")), "Above ULOQ")
  note <- add(!is.na(m$conc) & grepl("CURVE_FAIL", dplyr::coalesce(m$flag, "")), "Calibration not accepted")
  note <- add(!is.na(m$n_inj) & m$n_inj > 1, "Re-injected")
  note <- add(is.na(m$inj_no), "No result")
  out[["Comments"]] <- ifelse(nzchar(note), note, NA_character_)
  out$.blq <- blq
  out$.dil <- dil
  out <- out[order(out[["Subject Group"]], out[["Subject"]], out[["Hour Nominal"]]), ]
  rownames(out) <- NULL
  out
}

#' Noncompartmental analysis of one profile
#' @noRd
tk_nca_one <- function(t, c, blq, dose, route, dose_units, min_r2 = 0.8) {
  empty <- tibble::tibble(Cmax = NA_real_, Tmax = NA_real_, Tlast = NA_real_, Clast = NA_real_, AUClast = NA_real_, lambda_z = NA_real_, t_half = NA_real_,
                          r2_adj = NA_real_, n_pts_lz = NA_integer_, AUCinf = NA_real_, pct_extrap = NA_real_, CL = NA_real_, Vz = NA_real_)
  o <- order(t); t <- t[o]; c <- c[o]; blq <- blq[o]
  fq <- which(is.finite(c) & !blq)
  if (length(fq) < 2) return(empty)
  keep <- is.finite(c) & !blq | (blq & t < t[fq[1]])           # BLQ before the first quantifiable result counts as zero
  c[blq & keep] <- 0; t <- t[keep]; c <- c[keep]
  iv <- grepl("intraven", route, ignore.case = TRUE)
  tt <- t; cc <- c
  if (tt[1] > 0) {
    c0 <- 0
    if (iv && length(tt) >= 2 && c[1] > c[2] && c[2] > 0) c0 <- c[1] * exp(-(log(c[2]) - log(c[1])) / (tt[2] - tt[1]) * tt[1])
    tt <- c(0, tt); cc <- c(c0, cc)
  }
  auc <- 0
  for (i in 2:length(tt)) {
    dt <- tt[i] - tt[i - 1]
    auc <- auc + if (cc[i] < cc[i - 1] && cc[i] > 0) (cc[i - 1] - cc[i]) * dt / log(cc[i - 1] / cc[i]) else (cc[i - 1] + cc[i]) * dt / 2
  }
  im <- which.max(c); lastq <- max(which(c > 0))
  res <- tibble::tibble(Cmax = c[im], Tmax = t[im], Tlast = t[lastq], Clast = c[lastq], AUClast = auc, lambda_z = NA_real_, t_half = NA_real_, r2_adj = NA_real_,
                        n_pts_lz = NA_integer_, AUCinf = NA_real_, pct_extrap = NA_real_, CL = NA_real_, Vz = NA_real_)
  idx <- which(seq_along(t) > im & c > 0)
  best <- NULL
  if (length(idx) >= 3) for (n in 3:min(6, length(idx))) {
    k <- tail(idx, n); f <- lm(log(c[k]) ~ t[k]); r2 <- summary(f)$adj.r.squared; sl <- unname(coef(f)[2])
    if (is.finite(r2) && is.finite(sl) && sl < 0 && r2 >= min_r2 && (is.null(best) || r2 > best$r2 + 1e-4)) best <- list(r2 = r2, lz = -sl, n = n)
  }
  if (!is.null(best)) {
    res$lambda_z <- best$lz; res$t_half <- log(2) / best$lz; res$r2_adj <- best$r2; res$n_pts_lz <- best$n
    res$AUCinf <- auc + c[lastq] / best$lz; res$pct_extrap <- 100 * (c[lastq] / best$lz) / res$AUCinf
    if (grepl("^mg/kg", dose_units, ignore.case = TRUE) && is.finite(dose)) { res$CL <- dose * 1e6 / res$AUCinf; res$Vz <- res$CL / best$lz }
  }
  res
}

#' @noRd
tk_nca <- function(ct, min_r2 = 0.8) {
  ct %>% dplyr::group_by(`Subject Group`, Route, Dose, `Dose Units`, Subject, `Subject Alias`) %>%
    dplyr::group_modify(~ tk_nca_one(.x$`Hour Nominal`, .x$`Concentration (ng/mL)`, .x$.blq, .y$Dose[1], .y$Route[1], .y$`Dose Units`[1], min_r2)) %>%
    dplyr::ungroup() %>% dplyr::mutate(`Cmax/Dose` = Cmax / Dose, `AUClast/Dose` = AUClast / Dose)
}

#' Mean, SD, CV, n by group and nominal time
#' @noRd
tk_time_stats <- function(ct) {
  ct %>% dplyr::filter(is.finite(`Concentration (ng/mL)`)) %>%
    dplyr::group_by(`Subject Group`, Route, Dose, `Dose Units`, `Hour Nominal`) %>%
    dplyr::summarise(n = dplyr::n(), Mean = mean(`Concentration (ng/mL)`), SD = if (dplyr::n() > 1) sd(`Concentration (ng/mL)`) else NA_real_,
                     `CV%` = 100 * SD / Mean, `Geo mean` = exp(mean(log(`Concentration (ng/mL)`))), Min = min(`Concentration (ng/mL)`), Max = max(`Concentration (ng/mL)`), .groups = "drop")
}

#' @noRd
tk_nca_group <- function(nca) {
  f <- function(x) c(mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
  nca %>% dplyr::group_by(`Subject Group`, Route, Dose, `Dose Units`) %>%
    dplyr::summarise(N = dplyr::n(), Cmax_mean = mean(Cmax, na.rm = TRUE), Cmax_SD = sd(Cmax, na.rm = TRUE), Tmax_median = median(Tmax, na.rm = TRUE),
                     AUClast_mean = mean(AUClast, na.rm = TRUE), AUClast_SD = sd(AUClast, na.rm = TRUE), N_thalf = sum(is.finite(t_half)),
                     thalf_mean = if (any(is.finite(t_half))) mean(t_half, na.rm = TRUE) else NA_real_, AUCinf_mean = if (any(is.finite(AUCinf))) mean(AUCinf, na.rm = TRUE) else NA_real_,
                     CL_mean = if (any(is.finite(CL))) mean(CL, na.rm = TRUE) else NA_real_, Vz_mean = if (any(is.finite(Vz))) mean(Vz, na.rm = TRUE) else NA_real_,
                     `Cmax/Dose` = mean(`Cmax/Dose`, na.rm = TRUE), `AUClast/Dose` = mean(`AUClast/Dose`, na.rm = TRUE), .groups = "drop") %>%
    dplyr::rename(`Cmax mean` = Cmax_mean, `Cmax SD` = Cmax_SD, `Tmax median` = Tmax_median, `AUClast mean` = AUClast_mean, `AUClast SD` = AUClast_SD,
                  `N t1/2` = N_thalf, `t1/2 mean` = thalf_mean, `AUCinf mean` = AUCinf_mean, `CL or CL/F mean` = CL_mean, `Vz or Vz/F mean` = Vz_mean)
}

# Figures -----------------------------------------------------------------------------------------------
#' @noRd
tk_theme <- function() ggplot2::theme_bw(base_size = 11) + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom")

#' @noRd
tk_figures <- function(ct, tstat, analyte, out_dir, prefix) {
  d <- ct[is.finite(ct$`Concentration (ng/mL)`), ]
  d$grp <- factor(paste0("Group ", d$`Subject Group`, ": ", d$Dose, " ", d$`Dose Units`, ", ", d$Route))
  d$conc <- d$`Concentration (ng/mL)`; d$hour <- d$`Hour Nominal`
  ts <- tstat; ts$grp <- factor(paste0("Group ", ts$`Subject Group`, ": ", ts$Dose, " ", ts$`Dose Units`, ", ", ts$Route), levels = levels(d$grp))
  maxh <- max(d$hour, na.rm = TRUE); step <- if (maxh > 200) 48 else if (maxh > 48) 24 else if (maxh > 24) 12 else 4
  xs <- ggplot2::scale_x_continuous(breaks = seq(0, ceiling(maxh / step) * step, step))
  ylog <- ggplot2::scale_y_log10(labels = scales::label_comma())
  files <- list()
  per <- lapply(levels(d$grp), function(g) {
    p <- ggplot2::ggplot(d[d$grp == g, ], ggplot2::aes(hour, conc, colour = `Subject Alias`, group = `Subject Alias`)) + ggplot2::geom_line() + ggplot2::geom_point(size = 1.8) +
      xs + ylog + ggplot2::labs(title = g, x = "Nominal time after dose (h)", y = paste0(analyte, " (ng/mL)"), colour = "Animal") + tk_theme()
    f <- file.path(out_dir, sprintf("%s_group%02d.png", prefix, match(g, levels(d$grp)))); ggplot2::ggsave(f, p, width = 5, height = 3.6, dpi = 150, bg = "white"); f
  })
  files$per_group <- unlist(per)
  p_ind <- ggplot2::ggplot(d, ggplot2::aes(hour, conc, colour = `Subject Alias`, group = `Subject Alias`)) + ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) +
    ggplot2::facet_wrap(~grp, scales = "free_y") + xs + ylog + ggplot2::labs(title = "Individual animals", x = "Nominal time after dose (h)", y = paste0(analyte, " (ng/mL, log scale)"), colour = "Animal") + tk_theme()
  nf <- length(levels(d$grp)); ncol <- min(3, nf); nrow <- ceiling(nf / ncol)
  files$individual <- file.path(out_dir, paste0(prefix, "_individual.png")); ggplot2::ggsave(files$individual, p_ind, width = 4.2 * ncol, height = 3.6 * nrow + 0.8, dpi = 150, bg = "white")
  mean_plot <- function(logy) {
    p <- ggplot2::ggplot(ts, ggplot2::aes(`Hour Nominal`, Mean, colour = grp)) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = if (logy) pmax(Mean - SD, Mean / 10) else Mean - SD, ymax = Mean + SD), width = maxh / 50, na.rm = TRUE) + xs +
      ggplot2::labs(title = paste0("Mean and SD, ", if (logy) "log" else "linear", " scale"), x = "Nominal time after dose (h)", y = paste0(analyte, " (ng/mL)"), colour = NULL) + tk_theme() +
      ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2))
    if (logy) p + ylog else p
  }
  files$mean_log <- file.path(out_dir, paste0(prefix, "_mean_log.png")); ggplot2::ggsave(files$mean_log, mean_plot(TRUE), width = 7, height = 4.8, dpi = 150, bg = "white")
  files$mean_lin <- file.path(out_dir, paste0(prefix, "_mean_linear.png")); ggplot2::ggsave(files$mean_lin, mean_plot(FALSE), width = 7, height = 4.8, dpi = 150, bg = "white")
  dn <- ggplot2::ggplot(ts, ggplot2::aes(`Hour Nominal`, Mean / Dose, colour = grp)) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2) + xs + ylog +
    ggplot2::labs(title = "Dose-normalised mean concentration", x = "Nominal time after dose (h)", y = paste0("Concentration / dose (ng/mL per ", unique(ts$`Dose Units`)[1], ")"), colour = NULL) + tk_theme() + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2))
  files$dose_norm <- file.path(out_dir, paste0(prefix, "_dose_normalised.png")); ggplot2::ggsave(files$dose_norm, dn, width = 7, height = 4.8, dpi = 150, bg = "white")
  files
}

#' @noRd
tk_calibration_figure <- function(q, analyte, file, settings, response = "area") {
  ylab <- if (response == "ratio") "Peak area ratio (analyte / internal standard)" else "Peak area"
  cvv <- q$curves[[1]]; fit <- cvv$fit
  eq_txt <- function(k) {
    f <- function(x) formatC(x, digits = 4, format = "g")
    sg <- function(x) if (is.na(x)) "" else paste0(if (x < 0) " - " else " + ", f(abs(x)))
    if (is.na(k$quad)) paste0("y = ", f(k$intercept), sg(k$slope), " x") else paste0("y = ", f(k$intercept), sg(k$slope), " x", sg(k$quad), " x\u00b2")
  }
  lab <- paste0(eq_txt(fit_coefs(fit)), "\nR\u00b2 (weighted) = ", formatC(fit_r2(fit), digits = 4, format = "f"), "\nModel: ", cvv$model, ", weighting ", weight_label(settings),
                "\nLevels used: ", cvv$n_levels, "; tolerance ", 100 * settings$tol_std, "%")
  if (q$mode == "average") {
    lv <- q$levels; lv$used <- !lv$excluded
    rep <- q$std[is.finite(q$std$response), ]
    mk <- function(logxy) {
      p <- ggplot2::ggplot() +
        ggplot2::geom_point(data = rep, ggplot2::aes(nominal, response), colour = "grey60", size = 1.4, alpha = 0.8) +
        ggplot2::geom_line(data = if (logxy) cvv$pred[cvv$pred$response > 0, ] else cvv$pred, ggplot2::aes(nominal, response), colour = "#2c7fb8", linewidth = 0.8) +
        ggplot2::geom_point(data = lv, ggplot2::aes(nominal, response, shape = used, fill = used), size = 2.8, colour = "#08306b") +
        ggplot2::scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 4), labels = c(`TRUE` = "Used in fit", `FALSE` = "Left out"), name = NULL) +
        ggplot2::scale_fill_manual(values = c(`TRUE` = "#2c7fb8", `FALSE` = NA), labels = c(`TRUE` = "Used in fit", `FALSE` = "Left out"), name = NULL) +
        ggplot2::labs(x = "Nominal (ng/mL)", y = ylab) + tk_theme()
      if (logxy) p + ggplot2::scale_x_log10(labels = scales::label_comma()) + ggplot2::scale_y_log10(labels = scales::label_comma()) + ggplot2::labs(subtitle = "Log-log view")
      else p + ggplot2::scale_x_continuous(labels = scales::label_comma()) + ggplot2::scale_y_continuous(labels = scales::label_comma()) +
        ggplot2::annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05, vjust = 1.15, size = 3.3, family = "sans") + ggplot2::labs(subtitle = "Level means (grey: replicate standards)")
    }
    pl <- ggpubr::ggarrange(mk(FALSE), mk(TRUE), ncol = 2, common.legend = TRUE, legend = "bottom")
    pl <- ggpubr::annotate_figure(pl, top = ggpubr::text_grob(paste0("Calibration, ", analyte), face = "bold", size = 13, hjust = 0, x = 0.01))
    ggplot2::ggsave(file, pl, width = 11, height = 5, dpi = 150, bg = "white")
    return(invisible(file))
  }
  s <- q$std; s$resp <- s$response
  pr <- dplyr::bind_rows(lapply(names(q$curves), function(k) { p <- q$curves[[k]]$pred; p$set <- k; p }))
  p <- ggplot2::ggplot(s, ggplot2::aes(nominal, resp, colour = set)) + ggplot2::geom_point(size = 2) +
    ggplot2::geom_line(data = pr, ggplot2::aes(nominal, response, colour = set), linewidth = 0.7) +
    ggplot2::scale_x_log10(labels = scales::label_comma()) + ggplot2::scale_y_log10(labels = scales::label_comma()) +
    ggplot2::annotate("text", x = Inf, y = -Inf, label = lab, hjust = 1.05, vjust = -0.3, size = 3.2) +
    ggplot2::labs(title = paste0("Calibration, ", analyte), x = "Nominal (ng/mL)", y = ylab, colour = "Standard set") + tk_theme()
  ggplot2::ggsave(file, p, width = 6.5, height = 4.5, dpi = 150, bg = "white")
}

#' Internal standard area against injection order, for the calibrators and the samples
#' @noRd
tk_is_figure <- function(raw, q, analyte, file) {
  d <- raw[is.finite(raw$istd_area) & (grepl("^CAL[ _]?[0-9]+", trimws(raw$name), ignore.case = TRUE) | raw$name %in% q$samples$name), ]
  cal <- grepl("^CAL[ _]?[0-9]+", trimws(d$name), ignore.case = TRUE)
  set <- toupper(sub("^CAL[ _]?[0-9]+[-_ ]?", "", trimws(d$name), ignore.case = TRUE)); set[set == ""] <- "A"
  d$kind <- ifelse(cal, paste("Calibrators", set), "Samples")
  d$kind <- factor(d$kind, levels = c(sort(unique(d$kind[cal])), "Samples"))
  med <- tapply(d$istd_area, d$kind, median); cvs <- tapply(d$istd_area, d$kind, function(v) 100 * sd(v) / mean(v))
  lab <- paste0(names(med), ": median ", format(round(med), big.mark = ","), ", CV ", round(cvs), "%")
  d$lab <- factor(lab[as.integer(d$kind)], levels = lab)
  p <- ggplot2::ggplot(d, ggplot2::aes(inj_no, istd_area, colour = lab)) + ggplot2::geom_point(size = 2) +
    ggplot2::geom_hline(yintercept = median(d$istd_area), linetype = 2, colour = "grey40") +
    ggplot2::scale_y_continuous(labels = scales::label_comma(), limits = c(0, NA)) +
    ggplot2::labs(title = paste0("Internal standard area, ", analyte), subtitle = paste0("All injections: median ", format(round(median(d$istd_area)), big.mark = ","), ", CV ", round(100 * sd(d$istd_area) / mean(d$istd_area)), "% (dashed line = median)"),
                  x = "Injection number", y = "Internal standard peak area", colour = NULL) + tk_theme() + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1))
  ggplot2::ggsave(file, p, width = 6.5, height = 4.8, dpi = 150, bg = "white")
  invisible(file)
}

#' Method rows for the TK workbook: the extraction and LC-MS/MS sections come from method_details.yml (the same text as the
#' permeability workbook); steps that belong to the permeability preparation are left out and the sample transfer is
#' marked TBD. Study and data-processing rows describe the TK run.
#' @noRd
tk_method_table <- function(settings, raw, analyte, q, istats, study = "") {
  mt <- method_table(settings, NULL, NULL, data.frame(acq_time = raw$acq_time))
  perm <- "apical|basolateral|30 uM|Prepare calibration|Papp buffer"
  drop_items <- c("Calibrator matrix", "Apical diluent", "Internal standard", "Calibration standards", "Calibration levels (nM)")
  mt <- mt[mt$Section %in% c("Sample extraction", "LC-MS/MS"), ]
  mt <- mt[!(mt$Item %in% drop_items | grepl("^Dilution step", mt$Item) | (grepl("^Step ", mt$Item) & grepl(perm, mt$Value, ignore.case = TRUE)) |
               (mt$Item == "Reagents" & FALSE)), ]
  ri <- which(mt$Item == "Reagents"); mt$Value[ri] <- sub("^50:50 plasma:Papp buffer; ", "", mt$Value[ri])
  st <- which(grepl("^Step ", mt$Item)); mt$Item[st] <- paste0("Step ", seq_along(st))
  mk <- function(sec, items, vals) data.frame(Section = sec, Item = items, Value = vals, kind = "row", stringsAsFactors = FALSE)
  hd <- function(sec) data.frame(Section = sec, Item = "", Value = "", kind = "head", stringsAsFactors = FALSE)
  fm <- function(x) format(round(x), big.mark = ",")
  stdy <- rbind(hd("Study"), mk("Study", c("Study", "Analyte", "Assay"), c(study, analyte, "Toxicokinetic concentration-time analysis of plasma samples")))
  tr <- which(mt$Section == "Sample extraction" & grepl("^Step 1$", mt$Item))
  xfer <- mk("Sample extraction", "Sample and standard transfer", "TBD")
  proc <- rbind(hd("Data processing"), mk("Data processing",
    c("Response", "Regression", "Calibrator sets", "Internal standard", "Acceptance", "LLOQ and range", "Dilution", "Re-injection", "BLQ", "NCA"),
    c(if (identical(settings$response, "ratio")) paste0("Peak area ratio of ", analyte, " to the internal standard.") else paste0("Peak area of ", analyte, "; no internal-standard correction."),
      paste0(settings$model, " model chosen per curve, weighting ", weight_label(settings)),
      if (q$mode == "average") paste0("The responses of the replicate standards (sets ", paste(q$sets, collapse = " and "), ") were averaged at each level and the regression was fitted to the level means. The curve is accepted when the replicate %CV of the used levels is within ", 100 * settings$tol_cv, "%.") else if (q$mode == "interpolate") paste0("Sets ", paste(q$sets, collapse = " and "), " were fitted separately; each sample result is the interpolation, by injection order, of the two curve results.") else paste0("Curve mode: ", q$mode),
      sprintf("Internal standard area varied between injections (median %s, range %s to %s, CV %s%%; set %s median %s, set %s median %s), so the area was used without correction.", fm(istats$all_med), fm(istats$all_min), fm(istats$all_max), round(istats$all_cv), q$sets[1], fm(istats$a_med), q$sets[length(q$sets)], fm(istats$b_med)),
      paste0("Levels within ", 100 * settings$tol_std, "% of nominal (also at the LLOQ) and replicate %CV within ", 100 * settings$tol_cv, "%; a failing level is dropped, worst first, while at least ", settings$min_levels, " levels remain."),
      paste0("LLOQ ", signif(q$lloq, 4), " ng/mL (lowest accepted level); ULOQ ", signif(q$uloq, 4), " ng/mL."),
      "Samples named DIL<n> were diluted n-fold before analysis; the reported concentration is the back-calculated value multiplied by n, and BLQ is judged against the LLOQ multiplied by n.",
      "The last injection with a peak is reported.",
      "BLQ values are left out of means and SDs; before the first quantifiable result they count as zero in AUC.",
      "Linear-up log-down trapezoid; terminal slope from the best 3 to 6 points after Cmax (adjusted R2 at least 0.8); AUCinf = AUClast + Clast/lambda_z; CL/F in mL/h/kg for doses in mg/kg.")))
  sx <- mt[mt$Section == "Sample extraction", ]; lx <- mt[mt$Section == "LC-MS/MS", ]
  i1 <- which(grepl("^Step 1$", sx$Item))
  sx <- if (length(i1)) rbind(sx[seq_len(i1[1] - 1), ], xfer, sx[i1[1]:nrow(sx), ]) else rbind(sx, xfer)
  rownames(sx) <- NULL
  rbind(stdy, sx, lx, proc)
}

# Workbook ----------------------------------------------------------------------------------------------
#' @noRd
tk_write_workbook <- function(file, ct, tstat, nca, ncag, q, analyte, istats, figs, calfig, man, raw_info, dil_tbl, settings, species, location, bchk, isfig = NULL, raw = NULL) {
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#D9E1F2", border = "Bottom", wrapText = TRUE, valign = "top")
  bd <- openxlsx::createStyle(textDecoration = "bold")
  red_st <- openxlsx::createStyle(fontColour = "#9C0006", bgFill = "#FFC7CE", textDecoration = "bold")
  dt <- ct[, setdiff(names(ct), c(".blq", ".dil")), drop = FALSE]
  # Concentration
  openxlsx::addWorksheet(wb, "Concentration")
  openxlsx::writeData(wb, "Concentration", dt, headerStyle = hs, na.string = "")
  bl <- which(ct$.blq)
  for (i in bl) openxlsx::writeData(wb, "Concentration", "BLQ", startCol = which(names(dt) == "Concentration (ng/mL)"), startRow = i + 1, colNames = FALSE)
  openxlsx::setColWidths(wb, "Concentration", cols = seq_along(dt), widths = "auto"); openxlsx::freezePane(wb, "Concentration", firstRow = TRUE)
  # Method (extraction and LC-MS/MS text from method_details.yml)
  write_method_sheet(wb, settings, NULL, NULL, sheet = "Method", mt = tk_method_table(settings, raw, analyte, q, istats, as.character(ct[["Study"]][1])))
  # Information
  openxlsx::addWorksheet(wb, "Information")
  inj <- raw_info$acq
  info <- data.frame(a = c("Analytical Location", "Sample extraction", "Sample injection", "Sample reextraction", "Sample reinjection", "", "", "Compound"),
                     b = c(location, "", if (length(inj)) paste(format(min(inj), "%m/%d/%Y"), "to", format(max(inj), "%m/%d/%Y")) else "", "", if (any(q$samples$n_inj > 1)) "see Comments (Re-injected)" else "", "", "", "matrix"),
                     c = c("", "", "", "", "", "", "", "Curve Range"), d = c("", "", "", "", "", "", "", "LLOQ"), stringsAsFactors = FALSE)
  mx <- if ("Biological Matrix" %in% names(man)) unique(na.omit(man[["Biological Matrix"]]))[1] else ""
  info <- rbind(info, data.frame(a = analyte, b = paste(c(species, mx)[!is.na(c(species, mx))], collapse = " "), c = sprintf("%s-%s ng/mL", format(q$lloq, nsmall = 1), format(q$uloq)), d = sprintf("%s ng/mL", format(q$lloq, nsmall = 1))))
  openxlsx::writeData(wb, "Information", info, colNames = FALSE); openxlsx::addStyle(wb, "Information", bd, rows = c(8), cols = 1:4, gridExpand = TRUE)
  rr <- nrow(info) + 3
  openxlsx::writeData(wb, "Information", "Dilution factors applied", startRow = rr, colNames = FALSE); openxlsx::addStyle(wb, "Information", bd, rows = rr, cols = 1)
  openxlsx::writeData(wb, "Information", dil_tbl, startRow = rr + 1, headerStyle = hs); openxlsx::setColWidths(wb, "Information", 1:6, c(26, 44, 18, 14, 24, 24))
  # Summary
  openxlsx::addWorksheet(wb, "Summary")
  hrs <- sort(unique(ct[["Hour Nominal"]]))
  wide <- ct %>% dplyr::mutate(conc = `Concentration (ng/mL)`) %>% dplyr::select(`Subject Group`, Route, Dose, Subject = `Subject Alias`, hour = `Hour Nominal`, conc, blq = .blq)
  mk <- function(x) { m <- matrix(NA_real_, nrow = length(unique(x$Subject)), ncol = length(hrs), dimnames = list(unique(x$Subject), as.character(hrs)))
    for (i in seq_len(nrow(x))) if (is.finite(x$conc[i])) m[as.character(x$Subject[i]), as.character(x$hour[i])] <- x$conc[i]; m }
  openxlsx::writeData(wb, "Summary", "Average of Concentration (ng/mL)", startRow = 2, startCol = 1, colNames = FALSE); openxlsx::writeData(wb, "Summary", "Hour Nominal", startRow = 2, startCol = 6, colNames = FALSE)
  openxlsx::writeData(wb, "Summary", t(c("Subject Group", "Route", "Dose", "Treatment Compound", "Subject", hrs)), startRow = 3, colNames = FALSE); openxlsx::addStyle(wb, "Summary", hs, rows = 3, cols = 1:(5 + length(hrs)), gridExpand = TRUE)
  r <- 4
  for (g in sort(unique(wide$`Subject Group`))) {
    x <- wide[wide$`Subject Group` == g, ]; m <- mk(x)
    blk <- data.frame(g = c(g, rep(NA, nrow(m) - 1)), route = c(x$Route[1], rep(NA, nrow(m) - 1)), dose = c(x$Dose[1], rep(NA, nrow(m) - 1)), cmp = c(analyte, rep(NA, nrow(m) - 1)), sub = rownames(m), m, check.names = FALSE)
    openxlsx::writeData(wb, "Summary", blk, startRow = r, colNames = FALSE, na.string = ""); r <- r + nrow(m)
  }
  r <- r + 2
  openxlsx::writeData(wb, "Summary", "Group statistics (BLQ and missing results left out)", startRow = r, colNames = FALSE); openxlsx::addStyle(wb, "Summary", bd, rows = r, cols = 1); r <- r + 1
  openxlsx::writeData(wb, "Summary", t(c("Subject Group", "Subject", hrs)), startRow = r, colNames = FALSE); openxlsx::addStyle(wb, "Summary", hs, rows = r, cols = 1:(2 + length(hrs)), gridExpand = TRUE); r <- r + 1
  for (g in sort(unique(wide$`Subject Group`))) {
    x <- wide[wide$`Subject Group` == g, ]; m <- mk(x)
    stat <- rbind(m, Average = colMeans(m, na.rm = TRUE), SD = apply(m, 2, function(v) if (sum(is.finite(v)) > 1) sd(v, na.rm = TRUE) else NA_real_),
                  `CV%` = apply(m, 2, function(v) if (sum(is.finite(v)) > 1) 100 * sd(v, na.rm = TRUE) / mean(v, na.rm = TRUE) else NA_real_), N = colSums(is.finite(m)))
    stat[is.nan(stat)] <- NA
    blk <- data.frame(g = c(paste("Group", g), rep(NA, nrow(stat) - 1)), sub = rownames(stat), stat, check.names = FALSE)
    openxlsx::writeData(wb, "Summary", blk, startRow = r, colNames = FALSE, na.string = "")
    openxlsx::addStyle(wb, "Summary", bd, rows = r + nrow(m), cols = 2:(2 + length(hrs)), gridExpand = TRUE); r <- r + nrow(stat) + 1
  }
  r <- r + 1; openxlsx::writeData(wb, "Summary", "Plots (individual animals per group; the mean plots are on the Plots sheet)", startRow = r, colNames = FALSE); openxlsx::addStyle(wb, "Summary", bd, rows = r, cols = 1); r <- r + 1
  k <- 0
  for (f in figs$per_group) { openxlsx::insertImage(wb, "Summary", f, width = 5, height = 3.6, startRow = r + (k %/% 3) * 19, startCol = 1 + (k %% 3) * 7, units = "in", dpi = 150); k <- k + 1 }
  openxlsx::setColWidths(wb, "Summary", 1:5, c(16, 14, 8, 18, 12)); openxlsx::setColWidths(wb, "Summary", 6:(5 + length(hrs)), 9)
  # Time statistics, NCA
  openxlsx::addWorksheet(wb, "Time statistics"); openxlsx::writeData(wb, "Time statistics", tstat, headerStyle = hs); openxlsx::setColWidths(wb, "Time statistics", 1:ncol(tstat), "auto")
  openxlsx::addWorksheet(wb, "NCA"); openxlsx::writeData(wb, "NCA", "Per animal (Cmax and AUC in ng/mL and ng*h/mL; time in h; CL or CL/F in mL/h/kg; Vz or Vz/F in mL/kg)", startRow = 1, colNames = FALSE)
  openxlsx::writeData(wb, "NCA", nca, startRow = 2, headerStyle = hs, na.string = "NE")
  r2 <- nrow(nca) + 5; openxlsx::writeData(wb, "NCA", "Per dose group", startRow = r2, colNames = FALSE); openxlsx::writeData(wb, "NCA", ncag, startRow = r2 + 1, headerStyle = hs, na.string = "NE")
  openxlsx::writeData(wb, "NCA", "NE = not estimable (fewer than 3 points after Cmax, adjusted R2 below 0.8, or dose not in mg/kg).", startRow = r2 + nrow(ncag) + 3, colNames = FALSE)
  openxlsx::setColWidths(wb, "NCA", 1:ncol(nca), "auto")
  # Calibration
  openxlsx::addWorksheet(wb, "Calibration")
  cvv <- q$curves[[1]]; cf <- fit_coefs(cvv$fit)
  cs <- dplyr::bind_rows(lapply(names(q$curves), function(k) { z <- q$curves[[k]]; co <- fit_coefs(z$fit)
    data.frame(Curve = k, Model = z$model, Weighting = weight_label(settings), Intercept = co$intercept, Slope = co$slope, `Quadratic term` = co$quad, `Weighted R2` = fit_r2(z$fit),
               Levels = z$n_levels, LLOQ = z$lloq, ULOQ = z$uloq, Accepted = z$ok, check.names = FALSE) }))
  openxlsx::writeData(wb, "Calibration", "Calibration curve", startRow = 1, colNames = FALSE); openxlsx::addStyle(wb, "Calibration", bd, rows = 1, cols = 1)
  openxlsx::writeData(wb, "Calibration", cs, startRow = 2, headerStyle = hs); r0 <- nrow(cs) + 4
  if (!is.null(q$levels)) {
    lv <- q$levels; setcols <- grep("^Set ", names(lv), value = TRUE)
    lt <- data.frame(`Nominal (ng/mL)` = lv$nominal, lv[setcols], `Mean response` = lv$response, N = lv$n, `%CV of replicates` = lv$cv, `CV within limit` = !lv$cv_fail,
                     `Back-calculated (ng/mL)` = lv$backcalc, `Deviation (%)` = lv$bias_pct, `Within tolerance` = lv$pass, `Used in fit` = !lv$excluded, check.names = FALSE)
    openxlsx::writeData(wb, "Calibration", paste0("Calibration levels (responses averaged over the replicate standards; tolerance ", 100 * settings$tol_std, "% for deviation and %CV)"), startRow = r0, colNames = FALSE)
    openxlsx::addStyle(wb, "Calibration", bd, rows = r0, cols = 1)
    openxlsx::writeData(wb, "Calibration", lt, startRow = r0 + 1, headerStyle = hs, na.string = "")
    bad <- which(!is.na(lt[["Deviation (%)"]]) & abs(lt[["Deviation (%)"]]) > 100 * settings$tol_std)
    if (length(bad)) openxlsx::addStyle(wb, "Calibration", red_st, rows = r0 + 1 + bad, cols = match("Deviation (%)", names(lt)), gridExpand = TRUE, stack = TRUE)
    r0 <- r0 + nrow(lt) + 3
  } else {
    cl <- dplyr::bind_rows(lapply(names(q$curves), function(k) { z <- q$curves[[k]]; z$data$curve <- k; z$data }))
    cl <- cl[, c("curve", "inj_no", "name", "nominal", "response", "backcalc", "bias_pct", "pass", "excluded")]; names(cl) <- c("Curve", "Inj.", "Standard", "Nominal (ng/mL)", "Response", "Back-calculated (ng/mL)", "Deviation (%)", "Within tolerance", "Dropped")
    openxlsx::writeData(wb, "Calibration", cl, startRow = r0, headerStyle = hs, na.string = "")
    bad <- which(!is.na(cl[["Deviation (%)"]]) & abs(cl[["Deviation (%)"]]) > 100 * settings$tol_std)
    if (length(bad)) openxlsx::addStyle(wb, "Calibration", red_st, rows = r0 + bad, cols = match("Deviation (%)", names(cl)), gridExpand = TRUE, stack = TRUE)
    r0 <- r0 + nrow(cl) + 3
  }
  openxlsx::writeData(wb, "Calibration", "Blank check (reference blank against the lowest standard)", startRow = r0, colNames = FALSE); openxlsx::addStyle(wb, "Calibration", bd, rows = r0, cols = 1)
  openxlsx::writeData(wb, "Calibration", bchk, startRow = r0 + 1, headerStyle = hs, na.string = "")
  openxlsx::insertImage(wb, "Calibration", calfig, width = 9.9, height = 4.5, startRow = 2, startCol = 14, units = "in", dpi = 150); openxlsx::setColWidths(wb, "Calibration", 1:12, "auto")
  # Sample detail
  openxlsx::addWorksheet(wb, "Sample detail")
  sd <- q$samples; sdout <- data.frame(`Inj.` = sd$inj_no, `Injection name` = sd$name, Subject = sd$subject, Hour = sd$hour, Dilution = sd$dil, `Dilution tag in name` = !is.na(sd$dil_tag), Area = sd$area, `ISTD area` = sd$istd_area,
                                       `Conc, curve 1 x dil` = sd$conc_1, `Conc, curve 2 x dil` = sd$conc_2, `Weight of curve 2` = sd$w, `Reported conc (ng/mL)` = sd$conc, `Ratio of the two curves` = sd$spread, Flag = sd$flag, Reported = sd$used,
                                       `Acquired` = if ("acq_time" %in% names(sd)) format(sd$acq_time, "%Y-%m-%d %H:%M") else NA, check.names = FALSE)
  openxlsx::writeData(wb, "Sample detail", sdout, headerStyle = hs, na.string = ""); openxlsx::setColWidths(wb, "Sample detail", 1:ncol(sdout), "auto"); openxlsx::freezePane(wb, "Sample detail", firstRow = TRUE)
  # Plots
  openxlsx::addWorksheet(wb, "Plots")
  openxlsx::insertImage(wb, "Plots", figs$mean_log, width = 7, height = 4.8, startRow = 2, startCol = 1, units = "in", dpi = 150)
  openxlsx::insertImage(wb, "Plots", figs$mean_lin, width = 7, height = 4.8, startRow = 2, startCol = 13, units = "in", dpi = 150)
  openxlsx::insertImage(wb, "Plots", figs$dose_norm, width = 7, height = 4.8, startRow = 28, startCol = 1, units = "in", dpi = 150)
  openxlsx::insertImage(wb, "Plots", figs$individual, width = 12, height = 4.6 * 12 / 12, startRow = 54, startCol = 1, units = "in", dpi = 150)
  openxlsx::insertImage(wb, "Plots", calfig, width = if (q$mode == "average") 9.9 else 6.5, height = 4.5, startRow = 80, startCol = 1, units = "in", dpi = 150)
  if (!is.null(isfig)) openxlsx::insertImage(wb, "Plots", isfig, width = 6.5, height = 4.8, startRow = 80, startCol = if (q$mode == "average") 19 else 13, units = "in", dpi = 150)
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  invisible(file)
}

#' Toxicokinetic concentration-time analysis
#'
#' @param raw_file Chromeleon raw-data workbook (one analyte; calibrators CAL<n>-A and CAL<n>-B, samples <subject>_<hour>h with optional DIL<n>).
#' @param manifest_file LIMS shipping manifest workbook.
#' @param dil_overrides Named numeric of dilution factors by subject, for samples whose name has no DIL tag, e.g. c("3502" = 50).
#' @param out_dir Output folder; default is "<study>_TK" next to the raw file.
#' @param curve_mode "interpolate" (default), "A", "B" or "combined".
#' @param response "area" (default) or "ratio" (analyte area over internal standard area).
#' @param species,location Text for the Species column and the Information sheet.
#' @param model "linear" (default) or "quadratic".
#' @param weighting "1/x2" (1/amount squared, default) or "1/y2" (1/response squared).
#' @param tolerance Acceptance limit as a fraction for the deviation of a level from nominal, the LLOQ and the replicate %CV (default 0.35).
#' @param cv_action "flag" (a replicate %CV above the tolerance fails the curve) or "exclude" (those levels leave the fit).
#' @param min_r2 Minimum adjusted R2 for the terminal slope.
#' @param is_cv_limit The internal standard plot is added to the Plots sheet when the CV of the internal standard area over calibrators and samples exceeds this percentage (default 20).
#' @param lloq LLOQ in ng/mL; default the highest of the curve LLOQs and the level that keeps the blank at or below 20% of the standard.
#' @return list with the concentration table, statistics, NCA, curves and file paths
#' @export
run_tk <- function(raw_file, manifest_file, dil_overrides = NULL, out_dir = NULL, curve_mode = "average", response = c("area", "ratio"), model = c("linear", "quadratic"), weighting = c("1/x2", "1/y2"),
                   tolerance = 0.35, cv_action = c("flag", "exclude"), species = NA_character_, location = "", min_r2 = 0.8, lloq = NULL, is_cv_limit = 20, settings = NULL) {
  response <- match.arg(response); model <- match.arg(model); weighting <- match.arg(weighting); cv_action <- match.arg(cv_action)
  if (is.null(settings)) settings <- load_settings(NULL)
  settings$model <- model; settings$weight_pow <- 2; settings$weight_var <- if (weighting == "1/y2") "y" else "x"
  settings$tol_std <- tolerance; settings$tol_lloq <- tolerance; settings$tol_cv <- tolerance; settings$response <- response; settings$cv_action <- cv_action
  rd <- read_raw_peaks(raw_file); raw <- rd$data
  analytes <- unique(raw$analyte[!is.na(raw$analyte)]); analyte <- analytes[1]
  if (length(analytes) > 1) pp_msg("More than one analyte in the raw file; using ", analyte, ".")
  raw <- raw[raw$analyte == analyte | is.na(raw$analyte), ]
  raw$response <- if (response == "area") raw$area else raw$area / raw$istd_area
  man <- tk_read_manifest(manifest_file)
  pr <- tk_parse_injections(raw, dil_overrides)
  if (!nrow(pr$std)) stop("No calibrators named like CAL1-A found in the raw file.")
  if (!nrow(pr$samples)) stop("No samples named like 1501_4h or 2501_1h DIL50 found in the raw file.")
  bchk <- tk_blank_check(raw, pr$std)
  q <- tk_quantify(pr$std, pr$samples, settings, curve_mode, if (is.null(lloq)) 0 else lloq)
  if (!is.null(lloq)) q$lloq <- max(q$lloq, lloq)
  nb <- bchk[["Lowest level at 5x blank (ng/mL)"]]
  if (any(nb > q$lloq, na.rm = TRUE)) pp_msg("The blank is above 20% of the response at the LLOQ of ", signif(q$lloq, 3), " ng/mL (", paste(bchk$Curve, signif(nb, 3), sep = ": ", collapse = ", "), " ng/mL would keep it below 20%). Check the Calibration sheet or set lloq.")
  q <- tk_pick_injection(q)
  miss <- setdiff(unique(paste(q$samples$subject, q$samples$hour)), paste(man$.subject, man$.hour))
  if (length(miss)) pp_msg("Not in the manifest (left out): ", paste(miss, collapse = ", "))
  if (any(!q$samples$used[!is.na(q$samples$area)] & FALSE)) NULL
  ct <- tk_concentration_table(q, man, analyte, q$lloq, species, NA_character_)
  # dilution consistency by dose group
  grp <- man[, c(".subject", "Subject Group")]; names(grp) <- c("subject", "group")
  dt <- q$samples %>% dplyr::filter(used) %>% dplyr::group_by(subject) %>% dplyr::summarise(Dilution = paste(sort(unique(dil)), collapse = "/"), `DIL tag in name` = paste(sort(unique(ifelse(is.na(dil_tag), "none", dil_tag))), collapse = "/"), `Samples` = dplyr::n(), .groups = "drop") %>%
    dplyr::left_join(grp[!duplicated(grp$subject), ], by = "subject") %>% dplyr::rename(Subject = subject, `Subject Group` = group) %>% dplyr::select(`Subject Group`, Subject, Dilution, `DIL tag in name`, Samples) %>% dplyr::arrange(`Subject Group`, Subject)
  mixed <- dt %>% dplyr::group_by(`Subject Group`) %>% dplyr::filter(dplyr::n_distinct(Dilution) > 1)
  if (nrow(mixed)) pp_msg("Dilution factors differ within a dose group (", paste(unique(mixed$`Subject Group`), collapse = ", "), "). Check the sample names or use dil_overrides.")
  if (any(q$samples$used & is.finite(q$samples$spread) & q$samples$spread > 1.3)) pp_msg("The two calibration curves differ by more than 30% for ", sum(q$samples$used & q$samples$spread > 1.3, na.rm = TRUE), " of ", sum(q$samples$used), " samples (see Sample detail).")
  tstat <- tk_time_stats(ct); nca <- tk_nca(ct, min_r2); ncag <- tk_nca_group(nca)
  study <- if ("Study ID" %in% names(man)) man[["Study ID"]][1] else tools::file_path_sans_ext(basename(raw_file))
  if (is.null(out_dir)) out_dir <- file.path(dirname(normalizePath(raw_file)), paste0(study, "_TK"))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  figs <- tk_figures(ct, tstat, analyte, out_dir, paste0(study, "_TK")); calfig <- file.path(out_dir, paste0(study, "_TK_calibration.png")); tk_calibration_figure(q, analyte, calfig, settings, response)
  isn <- raw$istd_area[grepl("^CAL|^[0-9]{4}_", raw$name) & is.finite(raw$istd_area)]
  ia <- raw$istd_area[is.finite(raw$istd_area) & grepl(paste0("^CAL[ _]?[0-9]+[-_ ]?", q$sets[1], "$"), raw$name, ignore.case = TRUE)]
  ib <- raw$istd_area[is.finite(raw$istd_area) & grepl(paste0("^CAL[ _]?[0-9]+[-_ ]?", q$sets[length(q$sets)], "$"), raw$name, ignore.case = TRUE)]
  istats <- list(all_med = median(isn), all_min = min(isn), all_max = max(isn), all_cv = 100 * sd(isn) / mean(isn), a_med = median(ia), b_med = median(ib))
  isfig <- NULL
  if (is.finite(istats$all_cv) && istats$all_cv > is_cv_limit) { isfig <- file.path(out_dir, paste0(study, "_TK_internal_standard.png")); tk_is_figure(raw, q, analyte, isfig) }
  wb_file <- file.path(out_dir, paste0(study, "_TK_concentrations.xlsx"))
  tk_write_workbook(wb_file, ct, tstat, nca, ncag, q, analyte, istats, figs, calfig, man, list(acq = raw$acq_time[!is.na(raw$acq_time)]), dt, settings, species, location, bchk, isfig, raw)
  pp_msg("Written ", wb_file)
  invisible(list(concentrations = ct, time_stats = tstat, nca = nca, nca_group = ncag, curves = q$curves, samples = q$samples, dilution = dt, files = c(workbook = wb_file, unlist(figs), calibration = calfig, internal_standard = isfig)))
}
