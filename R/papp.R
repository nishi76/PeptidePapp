# Apparent permeability --------------------------------------------------------------------------
#   area basis   fraction transported = Rb*Vb / (Rb*Vb + Ra*Va)         Papp = fraction * Va / (t * A)
#   conc basis   Papp = (Cb * Vb / t) / (A * C0)
# R = dilution-corrected response (analyte / internal standard), C = dilution-corrected concentration,
# V in mL, t in s, A in cm2, C0 = dose concentration in the unit of the calibrators.
# Apical well n pairs with basal well n (A-E, B-F, C-G, D-H).

#' @noRd
assay_parameters <- function(protocol, settings) {
  va <- settings$vol_apical_mL %||% protocol$volumes$apical %||% 0.100
  vb <- settings$vol_basal_mL  %||% protocol$volumes$basal  %||% 0.200
  dose_uM <- settings$dose_conc_uM %||% unique(na.omit(c(protocol$peptides$dose_uM, protocol$manifest$dose_uM)))[1] %||% NA_real_
  pl <- settings$pooling %||% list(used = FALSE)
  list(Va = va, Vb = vb, t_s = settings$incubation_min * 60, area = settings$insert_area_cm2,
       dose_uM = dose_uM, C0_nominal_nM = to_nM(dose_uM, "uM"),
       dil_apical = if (isTRUE(pl$used)) pl$factor_apical else settings$dil_apical,
       dil_basal = if (isTRUE(pl$used)) pl$factor_basal else settings$dil_basal,
       pooled = isTRUE(pl$used), pooling = pl)
}

#' One row per peptide, side and well: re-injected wells are averaged over the injections that have a response
#' @noRd
collapse_wells <- function(smp) {
  smp %>% group_by(analyte, side, rep, well, plate) %>%
    group_modify(function(z, key) {
      fin <- is.finite(z$response)
      tibble::tibble(
        n_inj = nrow(z), dil = z$dil[1],
        pool = if ("pool" %in% names(z) && any(!is.na(z$pool))) paste(unique(z$pool[!is.na(z$pool)]), collapse = ";") else NA_character_,
        response = if (any(fin)) mean(z$response[fin]) else NA_real_,
        conc = if (any(fin) && any(is.finite(z$conc))) mean(z$conc[fin], na.rm = TRUE) else NA_real_,
        flag = paste(unique(if (any(fin)) z$flag[fin] else z$flag), collapse = ";"),
        empty_injection = any(z$empty_well),
        note = paste(c(if (nrow(z) > 1) paste0(nrow(z), " injections, ", if (any(fin)) "mean of valid" else "none valid"),
                       if (any(z$empty_well)) "empty injection"), collapse = "; "))
    }) %>% ungroup()
}

#' @noRd
compute_papp <- function(smp, curves, protocol, settings) {
  P <- assay_parameters(protocol, settings)
  bad_flag <- function(f) is.na(f) | grepl(settings$drop_flags, f)
  wells <- collapse_wells(smp)
  lloq <- tibble::tibble(analyte = names(curves), LLOQ = vapply(curves, function(z) z$lloq, numeric(1)))
  wells <- wells %>% left_join(lloq, by = "analyte") %>%
    mutate(lloq_well = LLOQ * ifelse(is.finite(dil), dil, 1)) %>% select(-LLOQ)   # LLOQ in the units of the well (x dilution or pool factor)

  wide <- wells %>% mutate(area_corr = response * dil) %>%
    select(analyte, side, rep, well, response, area_corr, dil, conc, flag, note) %>%
    pivot_wider(names_from = side, values_from = c(well, response, area_corr, dil, conc, flag, note)) %>%
    left_join(lloq, by = "analyte")
  need <- c("well_APICAL", "well_BASAL", "area_corr_APICAL", "area_corr_BASAL", "conc_APICAL", "conc_BASAL",
            "flag_APICAL", "flag_BASAL", "response_APICAL", "response_BASAL", "dil_APICAL", "dil_BASAL", "note_APICAL", "note_BASAL")
  for (n in need) if (!n %in% names(wide)) wide[[n]] <- if (grepl("^(well|flag|note)", n)) NA_character_ else NA_real_

  C0 <- P$C0_nominal_nM
  r <- wide %>% mutate(
    Va = P$Va, Vb = P$Vb,
    apical_ok = !bad_flag(flag_APICAL) & is.finite(area_corr_APICAL) & area_corr_APICAL > 0,
    basal_ok  = !bad_flag(flag_BASAL)  & is.finite(area_corr_BASAL)  & area_corr_BASAL > 0,
    basal_blq = grepl("BLQ", flag_BASAL),
    amount_apical = area_corr_APICAL * Va, amount_basal = area_corr_BASAL * Vb,
    valid_area = apical_ok & basal_ok,
    pct_transported = ifelse(valid_area, 100 * amount_basal / (amount_basal + amount_apical), NA_real_),
    Papp_area_cm_s  = ifelse(valid_area, (pct_transported / 100) * Va / (P$t_s * P$area), NA_real_),
    Q_apical = conc_APICAL * Va, Q_basal = conc_BASAL * Vb,
    C0_nominal = C0,
    C0_used = switch(settings$c0_mode,
      nominal      = C0,
      mass_balance = ifelse(apical_ok & basal_ok, (Q_apical + Q_basal) / Va, NA_real_),
      apical_end   = ifelse(apical_ok, conc_APICAL, NA_real_),
      rep(NA_real_, dplyr::n())),
    valid_conc = basal_ok & is.finite(Q_basal) & Q_basal > 0 & is.finite(C0_used) & C0_used > 0,
    Papp_conc_cm_s = ifelse(valid_conc, Q_basal / (P$t_s * P$area * C0_used), NA_real_),
    recovery_pct = ifelse(apical_ok & basal_ok & is.finite(C0), 100 * (Q_apical + Q_basal) / (C0 * Va), NA_real_),
    Papp_upper_cm_s = ifelse(basal_blq & is.finite(LLOQ) & is.finite(C0) & C0 > 0, LLOQ * ifelse(is.finite(dil_BASAL), dil_BASAL, 1) * Vb / (P$t_s * P$area * C0), NA_real_))
  r$Papp_cm_s <- if (identical(settings$papp_basis, "conc")) r$Papp_conc_cm_s else r$Papp_area_cm_s
  r$valid <- if (identical(settings$papp_basis, "conc")) r$valid_conc else r$valid_area

  msd <- function(x) { x <- x[is.finite(x)]; list(m = if (length(x)) mean(x) else NA_real_, s = if (length(x) > 1) sd(x) else NA_real_, n = length(x)) }
  summ <- r %>% group_by(analyte) %>% group_modify(function(z, key) {
    a <- msd(z$Papp_area_cm_s * 1e6); c <- msd(z$Papp_conc_cm_s * 1e6)
    ca <- msd(z$conc_APICAL); cb <- msd(z$conc_BASAL)
    tibble::tibble(
      n_pairs = nrow(z), n_valid_area = a$n, n_valid_conc = c$n, n_BLQ_basal = sum(z$basal_blq, na.rm = TRUE),
      apical_conc_mean = ca$m, basal_conc_mean = cb$m,
      pct_transported = msd(z$pct_transported)$m, recovery_pct = msd(z$recovery_pct)$m,
      Papp_area_mean = a$m, Papp_area_SD = a$s, Papp_area_CV = 100 * a$s / a$m,
      Papp_conc_mean = c$m, Papp_conc_SD = c$s, Papp_conc_CV = 100 * c$s / c$m,
      Papp_upper = if (a$n == 0 && c$n == 0) mean(z$Papp_upper_cm_s, na.rm = TRUE) * 1e6 else NA_real_)
  }) %>% ungroup() %>%
    mutate(across(where(is.numeric), ~ ifelse(is.nan(.x), NA_real_, .x)))
  summ$Papp_mean <- if (identical(settings$papp_basis, "conc")) summ$Papp_conc_mean else summ$Papp_area_mean
  summ$Papp_SD   <- if (identical(settings$papp_basis, "conc")) summ$Papp_conc_SD   else summ$Papp_area_SD
  summ$Papp_CV   <- if (identical(settings$papp_basis, "conc")) summ$Papp_conc_CV   else summ$Papp_area_CV
  summ$class <- dplyr::case_when(
    !is.finite(summ$Papp_mean) & is.finite(summ$Papp_upper) ~ "Basal below LLOQ",
    !is.finite(summ$Papp_mean) ~ "No result",
    summ$Papp_mean < 1 ~ "Low (< 1)", summ$Papp_mean < 10 ~ "Moderate (1 to 10)", TRUE ~ "High (>= 10)")
  list(reps = r, summary = summ, wells = wells, params = P)
}
