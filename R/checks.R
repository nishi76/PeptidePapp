# Run-level checks: internal standard, blanks, off-target signal -------------------------------------

#' @noRd
istd_check <- function(dat, settings) {
  # one value per injection (the internal standard is the same in every block, median over blocks)
  t <- dat %>% filter(is.finite(istd_area), !cls %in% c("OTHER", "MB/IS")) %>%      # MB/IS is the zero sample (internal standard only)
    group_by(inj_no) %>% summarise(name = first(name), cls = first(cls), istd_area = median(istd_area), .groups = "drop")
  med <- median(t$istd_area[!t$cls %in% c("RB", "MB", "BLANK")], na.rm = TRUE)
  t %>% mutate(pct_of_median = 100 * istd_area / med,
               istd_flag = !cls %in% c("RB", "MB", "BLANK") & (pct_of_median < 100 * settings$istd_low | pct_of_median > 100 * settings$istd_high),
               median_istd = med)
}

#' @noRd
blank_check <- function(dat, curves, settings) {
  lloq_area <- dplyr::bind_rows(lapply(curves, function(cv) {
    d <- cv$data %>% filter(!excluded)
    tibble::tibble(analyte = cv$analyte, lloq_area = mean(d$area[d$nominal == min(d$nominal)], na.rm = TRUE))
  }))
  if (!nrow(lloq_area)) lloq_area <- tibble::tibble(analyte = character(), lloq_area = numeric())   # no curve could be built
  dat %>% filter(cls %in% c("RB", "MB", "MB/IS", "BLANK"), is.finite(area)) %>%
    group_by(analyte) %>% summarise(n_blank_peaks = n(), max_blank_area = max(area),
                                    worst_blank = name[which.max(area)], .groups = "drop") %>%
    left_join(lloq_area, by = "analyte") %>%
    mutate(blank_pct_of_lloq = 100 * max_blank_area / lloq_area, blank_flag = blank_pct_of_lloq > 100 * settings$blank_frac)
}

#' Signal of a peptide's block in wells that hold other peptides (background the own wells have to stand out from)
#' @noRd
offtarget_check <- function(dat, smp) {
  off <- dat %>% filter(cls == "SAMPLE", !is.na(owner), owner != analyte) %>%
    group_by(analyte) %>%
    summarise(n_wells = n(), n_peak = sum(is.finite(area)),
              offtarget_median_area = suppressWarnings(median(area[is.finite(area)])),
              offtarget_max_area = suppressWarnings(max(area[is.finite(area)])), .groups = "drop") %>%
    mutate(offtarget_max_area = ifelse(is.finite(offtarget_max_area), offtarget_max_area, NA_real_),
           offtarget_median_area = ifelse(is.finite(offtarget_median_area), offtarget_median_area, NA_real_))
  own <- smp %>% filter(is.finite(area)) %>% group_by(analyte, side) %>%
    summarise(a = median(area), .groups = "drop") %>% pivot_wider(names_from = side, values_from = a, names_prefix = "own_median_area_")
  for (n in c("own_median_area_APICAL", "own_median_area_BASAL")) if (!n %in% names(own)) own[[n]] <- NA_real_
  off %>% left_join(own, by = "analyte") %>%
    mutate(basal_over_offtarget = own_median_area_BASAL / offtarget_median_area,
           offtarget_flag = n_peak > 0 & (is.na(basal_over_offtarget) | basal_over_offtarget < 3))
}

#' All notes the analysis wants the analyst to see
#' @noRd
collect_checks <- function(map_checks, curve_tbl, istd_tbl, blank_tbl, off_tbl, smp_q, papp, curves) {
  ck <- list(map_checks)
  add <- function(severity, check, analyte, detail) tibble::tibble(severity = severity, check = check, analyte = analyte, detail = detail)
  bad <- curve_tbl %>% filter(!curve_ok)
  for (i in seq_len(nrow(bad))) ck[[length(ck) + 1]] <- add("warning", "Calibration curve fails acceptance", bad$analyte[i], paste0(bad$n_excluded[i], " of ", bad$n_std[i], " standards excluded; model ", bad$model[i]))
  th <- curve_tbl %>% filter(thin)
  if (nrow(th)) ck[[length(ck) + 1]] <- add("note", "Thin curve (fewer than 6 levels in the fit)", paste(th$analyte, collapse = ", "), paste0("levels: ", paste(th$n_levels, collapse = ", ")))
  ue <- curve_tbl %>% filter(n_user_excluded > 0)
  for (i in seq_len(nrow(ue))) ck[[length(ck) + 1]] <- add("note", "Standards excluded by the analyst", ue$analyte[i], paste(ue$n_user_excluded[i], "injections"))
  nf <- setdiff(unique(smp_q$analyte), names(curves))
  if (length(nf)) ck[[length(ck) + 1]] <- add("error", "No calibration curve", paste(nf, collapse = ", "), "wells of these peptides cannot be quantified")
  fl <- istd_tbl %>% filter(istd_flag)
  if (nrow(fl)) ck[[length(ck) + 1]] <- add("warning", "Internal standard outside limits", "", paste0(nrow(fl), " injections: ", paste(head(fl$name, 12), collapse = ", "), if (nrow(fl) > 12) ", ..." else ""))
  b <- blank_tbl %>% filter(blank_flag)
  for (i in seq_len(nrow(b))) ck[[length(ck) + 1]] <- add("warning", "Blank peak above limit", b$analyte[i], sprintf("%s: %.0f%% of the lowest standard area", b$worst_blank[i], b$blank_pct_of_lloq[i]))
  o <- off_tbl %>% filter(offtarget_flag)
  for (i in seq_len(nrow(o))) ck[[length(ck) + 1]] <- add("note", "Background in other peptides' wells close to basal signal", o$analyte[i], sprintf("basal / off-target median = %s", format(signif(o$basal_over_offtarget[i], 3))))
  e <- smp_q %>% filter(empty_well) %>% distinct(analyte, name)
  for (i in seq_len(nrow(e))) ck[[length(ck) + 1]] <- add("note", "Marked Empty Well (no internal standard signal)", e$analyte[i], e$name[i])
  nb <- papp$summary %>% filter(n_BLQ_basal > 0)
  for (i in seq_len(nrow(nb))) ck[[length(ck) + 1]] <- add("note", "Basal wells below LLOQ", nb$analyte[i], paste0(nb$n_BLQ_basal[i], " of ", nb$n_pairs[i], " pairs"))
  nv <- papp$summary %>% filter(!is.finite(Papp_mean))
  for (i in seq_len(nrow(nv))) ck[[length(ck) + 1]] <- add("warning", "No Papp result", nv$analyte[i], nv$class[i])
  out <- dplyr::bind_rows(ck)
  if (!nrow(out)) out <- add("note", "No issues found", "", "")
  out %>% arrange(factor(severity, levels = c("error", "warning", "note")))
}
