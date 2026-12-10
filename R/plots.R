# Figures -----------------------------------------------------------------------------------------

status_levels <- c("Accepted", "Failed, retained", "Excluded from fit")
status_cols   <- stats::setNames(c("black", "darkorange", "red"), status_levels)
status_shapes <- stats::setNames(c(16, 17, 4), status_levels)

#' @noRd
std_status <- function(df) {
  df$status <- factor(dplyr::case_when(df$excluded ~ "Excluded from fit", !df$pass ~ "Failed, retained", TRUE ~ "Accepted"),
                      levels = status_levels)
  df
}

#' Calibration curve and bias plot of one peptide (two panels)
#' @noRd
plot_calibration_one <- function(cv, settings, panels = c("curve", "bias")) {
  sd_ <- std_status(cv$data)
  x_lab <- paste0("Nominal (", settings$conc_unit, ")")
  a <- ggplot(sd_, aes(nominal, response, colour = status, shape = status)) +
    geom_line(data = cv$pred, aes(nominal, response), colour = "steelblue", inherit.aes = FALSE) +
    geom_point(size = 2) +
    scale_colour_manual(name = NULL, values = status_cols, drop = FALSE) + scale_shape_manual(name = NULL, values = status_shapes, drop = FALSE) +
    scale_x_log10() + scale_y_log10() +
    labs(x = x_lab, y = if (identical(settings$response, "area")) "Peak area" else "Response (analyte / IS)",
         title = paste0(cv$analyte, ": calibration, weighted ", weight_label(settings)),
         subtitle = paste0(curve_equation(cv), "   R2 = ", formatC(fit_r2(cv$fit), digits = 3, format = "f"))) +
    ggpubr::theme_pubr(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(size = 9), plot.subtitle = element_text(size = 7))
  b <- ggplot(sd_, aes(nominal, bias_pct, colour = status, shape = status)) +
    geom_hline(yintercept = 0) +
    geom_hline(yintercept = c(-1, 1) * 100 * settings$tol_std, linetype = 2) +
    geom_point(size = 2) +
    scale_colour_manual(name = NULL, values = status_cols, drop = FALSE) + scale_shape_manual(name = NULL, values = status_shapes, drop = FALSE) +
    scale_x_log10() +
    labs(x = x_lab, y = "Bias (%)", title = "Back-calculated standards") +
    ggpubr::theme_pubr(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(size = 9))
  if (identical(panels, "curve")) return(a)
  if (identical(panels, "bias")) return(b)
  ggpubr::ggarrange(a, b, ncol = 2, common.legend = TRUE, legend = "bottom")
}

istd_colours <- c(STD = "#1f77b4", SAMPLE = "#2ca02c", BLANK = "#7f7f7f", RB = "#7f7f7f", MB = "#7f7f7f", `MB/IS` = "#9467bd", OTHER = "#bcbd22")

#' Internal standard area over the injections given (a peptide sheet or the whole run)
#' @noRd
plot_istd <- function(df, settings, title = NULL) {
  df <- df[is.finite(df$istd_area) & !df$cls %in% c("MB/IS", "OTHER"), ]    # MB/IS (zero sample) is left out of the scale
  if (!nrow(df)) return(ggplot() + theme_void() + ggtitle("No internal standard signal"))
  ref <- df$istd_area[!df$cls %in% c("RB", "MB", "BLANK")]
  med <- stats::median(ref, na.rm = TRUE)
  df$out <- !df$cls %in% c("RB", "MB", "BLANK") & (df$istd_area < med * settings$istd_low | df$istd_area > med * settings$istd_high)
  ggplot(df, aes(inj_no, istd_area, colour = cls)) +
    geom_hline(yintercept = med, colour = "grey30") +
    geom_hline(yintercept = med * c(settings$istd_low, settings$istd_high), linetype = 2, colour = "firebrick") +
    geom_point(size = 1.8) +
    geom_point(data = df[df$out, ], shape = 1, size = 4, colour = "firebrick") +
    scale_colour_manual(name = NULL, values = istd_colours, drop = TRUE) +
    scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    labs(x = "Injection number", y = paste0("Internal standard area (", settings$istd_name, ")"),
         title = title %||% "Internal standard signal across the run") +
    ggpubr::theme_pubr(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(size = 9))
}

#' @noRd
plot_calibration_grid <- function(curves, settings, what = c("curve", "bias")) {
  what <- match.arg(what)
  sd_ <- std_status(dplyr::bind_rows(lapply(curves, `[[`, "data")))
  pr  <- dplyr::bind_rows(lapply(curves, `[[`, "pred"))
  x_lab <- paste0("Nominal (", settings$conc_unit, ")")
  if (what == "curve") {
    ggplot(sd_, aes(nominal, response, colour = status, shape = status)) +
      geom_line(data = pr, aes(nominal, response), colour = "steelblue", inherit.aes = FALSE) + geom_point(size = 1.6) +
      facet_wrap(~ analyte, scales = "free_y") +
      scale_colour_manual(name = NULL, values = status_cols, drop = FALSE) + scale_shape_manual(name = NULL, values = status_shapes, drop = FALSE) +
      scale_x_log10(breaks = scales::breaks_log(n = 3)) + scale_y_log10() +
      labs(x = x_lab, y = "Response", title = "Calibration curves") + ggpubr::theme_pubr(base_size = 8) + theme(legend.position = "bottom")
  } else {
    ggplot(sd_, aes(nominal, bias_pct, colour = status, shape = status)) +
      geom_hline(yintercept = 0) + geom_hline(yintercept = c(-1, 1) * 100 * settings$tol_std, linetype = 2) + geom_point(size = 1.6) +
      facet_wrap(~ analyte, scales = "free_y") +
      scale_colour_manual(name = NULL, values = status_cols, drop = FALSE) + scale_shape_manual(name = NULL, values = status_shapes, drop = FALSE) +
      scale_x_log10(breaks = scales::breaks_log(n = 3)) +
      labs(x = x_lab, y = "Bias (%)", title = "Standard back-calculation") + ggpubr::theme_pubr(base_size = 8) + theme(legend.position = "bottom")
  }
}

#' @noRd
plot_papp_bar <- function(papp, settings) {
  r <- papp$reps %>% filter(valid) %>% transmute(analyte, Papp = Papp_cm_s * 1e6)
  s <- papp$summary %>% filter(is.finite(Papp_mean))
  if (!nrow(r)) return(ggplot() + theme_void() + ggtitle("No valid Papp values"))
  ord <- s %>% arrange(Papp_mean) %>% pull(analyte)
  r$analyte <- factor(r$analyte, levels = ord); s$analyte <- factor(s$analyte, levels = ord)
  basis <- if (identical(settings$papp_basis, "conc")) "concentration basis" else "peak-area basis"
  ggplot(s, aes(analyte, Papp_mean)) + geom_col(fill = "steelblue", width = 0.7) +
    geom_errorbar(aes(ymin = pmax(Papp_mean - Papp_SD, 0), ymax = Papp_mean + Papp_SD), width = 0.25, na.rm = TRUE) +
    geom_jitter(data = r, aes(analyte, Papp), width = 0.12, size = 1.4, inherit.aes = FALSE) +
    coord_flip() + labs(x = NULL, y = expression(P[app]~"A-B ("*10^-6~"cm/s)"), title = paste0("Apparent permeability, ", basis)) +
    ggpubr::theme_pubr(base_size = 9)
}

#' @noRd
plot_papp_compare <- function(papp) {
  s <- papp$summary %>% filter(is.finite(Papp_area_mean), is.finite(Papp_conc_mean))
  if (nrow(s) < 2) return(NULL)
  ggplot(s, aes(Papp_area_mean, Papp_conc_mean, label = analyte)) + geom_abline(slope = 1, intercept = 0, linetype = 2) +
    geom_point(colour = "steelblue", size = 2) + ggrepel::geom_text_repel(size = 3) +
    scale_x_log10() + scale_y_log10() +
    labs(x = "Papp, peak-area basis (1e-6 cm/s)", y = "Papp, concentration basis (1e-6 cm/s)", title = "Concentration basis against peak-area basis") +
    ggpubr::theme_pubr(base_size = 9)
}

# Schematic of the transwell assay for the Background section. Volumes, dose, area and time come from the run.
#' @noRd
plot_transwell <- function(P, settings) {
  navy <- "#1F3A5F"; grey <- "#6B7785"; red <- "#C8102E"
  set.seed(3)
  rect <- function(x0, x1, y0, y1, fill, col = NA, lw = 0.5) ggplot2::annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill, colour = col, linewidth = lw)
  txt <- function(x, y, s, size = 3.6, face = "plain", col = navy, hjust = 0) ggplot2::annotate("text", x = x, y = y, label = s, size = size, fontface = face, colour = col, hjust = hjust)
  seg <- function(x0, y0, x1, y1, col = navy, lw = 0.8) ggplot2::annotate("segment", x = x0, y = y0, xend = x1, yend = y1, colour = col, linewidth = lw)
  cells <- data.frame(x0 = 2.72 + (0:12) * 0.2)
  dots <- rbind(data.frame(x = runif(14, 2.85, 5.15), y = runif(14, 3.2, 4.4)), data.frame(x = runif(4, 2.9, 5.1), y = runif(4, 1.0, 2.4)))
  hrs <- settings$incubation_min / 60
  tlab <- if (abs(hrs - round(hrs)) < 1e-9) paste0(round(hrs), " h") else paste0(settings$incubation_min, " min")
  ggplot2::ggplot() +
    rect(2.2, 5.8, 0.7, 5.1, "#F4F7FA", navy, 0.9) + rect(2.25, 5.75, 0.75, 2.65, "#CFE5EC") +
    rect(2.72, 5.28, 2.95, 4.5, "#F6D7B8") +
    seg(2.7, 5.6, 2.7, 2.9, lw = 0.9) + seg(5.3, 5.6, 5.3, 2.9, lw = 0.9) + seg(2.7, 2.9, 5.3, 2.9, lw = 0.9) +
    rect(2.7, 5.3, 2.82, 2.9, grey) +
    ggplot2::annotate("rect", xmin = cells$x0, xmax = cells$x0 + 0.18, ymin = 2.9, ymax = 3.04, fill = "#8FB9A8", colour = "white", linewidth = 0.2) +
    ggplot2::geom_point(data = dots, ggplot2::aes(x, y), colour = red, size = 1.4) +
    ggplot2::annotate("segment", x = 4, y = 3.55, xend = 4, yend = 1.9, colour = navy, linewidth = 0.9, arrow = grid::arrow(length = grid::unit(0.12, "in"), type = "closed")) +
    seg(5.8, 3.8, 6.2, 4.8, grey, 0.3) + seg(5.3, 2.87, 6.2, 3.45, grey, 0.3) + seg(5.8, 1.7, 6.2, 1.6, grey, 0.3) +
    txt(6.3, 4.8, "Apical chamber (donor)", 3.7, "bold") + txt(6.3, 4.42, paste0(P$Va * 1000, " uL, ", P$dose_uM, " uM peptide dose"), 3.1, col = grey) +
    txt(6.3, 3.45, "Cell monolayer on membrane", 3.7, "bold") + txt(6.3, 3.07, paste0("insert area ", P$area, " cm2"), 3.1, col = grey) +
    txt(6.3, 1.6, "Basal chamber (receiver)", 3.7, "bold") + txt(6.3, 1.22, paste0(P$Vb * 1000, " uL, sampled at ", tlab), 3.1, col = grey) +
    txt(1.95, 3.4, "Papp", 4, "bold", hjust = 1) + txt(1.95, 3.0, "apical to basal", 3.1, col = grey, hjust = 1) +
    txt(5, 5.85, "Permeability assay: apical to basal transport", 4.3, "bold", hjust = 0.5) +
    ggplot2::coord_cartesian(xlim = c(0, 10), ylim = c(0.2, 6.2), expand = FALSE) + ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}
