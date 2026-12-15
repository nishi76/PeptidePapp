# Map every injection to its role, peptide, plate, well, side and replicate -----------------------

#' Classify the injections of the raw table and attach the plate-map information
#'
#' Roles: RB, MB, MB/IS, BLANK, STD (calibration standard), SAMPLE (assay well), OTHER.
#' A sample name is a Custom ID from the Manifest sheet (for example "1_3493269_0.33_Plate 1_1A").
#' The LSN in the Custom ID identifies the peptide through the Final Protocol sheet, and the plate
#' map gives the side (apical / basal) of the well. A re-injection (suffix "_reinj") belongs to the
#' same well as the original injection.
#' Pooled injections: when `settings$pool_plan_tbl` holds a pool plan (see [read_pool_plan()]), an injection
#' named after a pool (for example "Pool_1_A") is a SAMPLE. In the block of a peptide that was put in that pool
#' it maps to the peptide's source well and takes the back-calculation factor of the plan as its dilution.
#' In the block of any other peptide it is kept as crosstalk (`pool_other`), like a well of another peptide.
#' @return list(dat = tibble, checks = tibble)
#' @noRd
map_injections <- function(raw, protocol, settings) {
  pep <- protocol$peptides; mf <- protocol$manifest; pm <- protocol$platemap
  d <- raw
  nm <- d$name
  d$custom_id <- trimws(sub("[ _-]*re-?inj.*$", "", nm, ignore.case = TRUE))
  d$reinj <- grepl("re-?inj", nm, ignore.case = TRUE)

  # pooled injections (named after a pool of the pool plan)
  pp <- settings$pool_plan_tbl
  d$pool <- NA_character_
  if (!is.null(pp) && nrow(pp)) {
    pkey <- toupper(clean_id(d$custom_id)); plk <- toupper(clean_id(pp$pool))
    ip <- which(pkey %in% plk)
    d$pool[ip] <- pp$pool[match(pkey[ip], plk)]
  }
  is_pool <- !is.na(d$pool)

  rx <- "^([0-9]+)_([0-9]+)_([0-9.]+)_Plate[[:space:]]*([0-9]+)_([0-9]+)([A-Ha-h])$"
  # relaxed pattern: any text between the group number and the dose time (a damaged LSN field, for example)
  rx2 <- "^([0-9]+)_(.*)_([0-9.]+)_Plate[[:space:]]*([0-9]+)_([0-9]+)([A-Ha-h])$"
  d$id_clean <- clean_id(d$custom_id)
  mf_key <- clean_id(mf$custom_id)
  looks_sample <- grepl(rx, d$custom_id) | d$custom_id %in% mf$custom_id | grepl(rx2, d$id_clean) | d$id_clean %in% mf_key
  d$cls <- dplyr::case_when(
    toupper(nm) == "RB" ~ "RB",
    toupper(nm) == "MB" ~ "MB",
    toupper(nm) %in% c("MB/IS", "ZERO") ~ "MB/IS",
    grepl("^(blank|CB)|_CB[0-9]*$", nm, ignore.case = TRUE) ~ "BLANK",
    grepl("calib|standard", d$type, ignore.case = TRUE) | grepl("^(Mix[0-9]+_)?(CAL|STD|S)[ _]?[0-9]+(-[0-9]+)?$", nm, ignore.case = TRUE) ~ "STD",
    is_pool ~ "SAMPLE",
    looks_sample ~ "SAMPLE",
    TRUE ~ "OTHER")

  # ---- samples: Custom ID -> manifest row. Order: exact name, name without stray characters, then the plate and well
  # read from the end of the name (the plate and well identify a manifest row on their own)
  hit <- match(d$custom_id, mf$custom_id)
  how <- ifelse(is.na(hit), NA_character_, "exact")
  i2 <- which(is.na(hit)); if (length(i2)) { h2 <- match(d$id_clean[i2], mf_key); hit[i2] <- h2; how[i2[!is.na(h2)]] <- "cleaned" }
  p2 <- grepl(rx2, d$id_clean)
  pl2 <- ifelse(p2, suppressWarnings(as.integer(sub(rx2, "\\4", d$id_clean))), NA_integer_)
  wl2 <- ifelse(p2, toupper(paste0(sub(rx2, "\\5", d$id_clean), sub(rx2, "\\6", d$id_clean))), NA_character_)
  i3 <- which(is.na(hit) & p2 & d$cls == "SAMPLE")
  if (length(i3)) { h3 <- match(paste(pl2[i3], wl2[i3]), paste(mf$plate, mf$well)); hit[i3] <- h3; how[i3[!is.na(h3)]] <- "plate and well" }
  fixed <- !is.na(hit) & !is.na(how) & how != "exact"
  d$name_fixed <- ifelse(fixed, how, NA_character_)
  d$custom_id[fixed] <- mf$custom_id[hit[fixed]]            # from here on the sample carries the manifest Custom ID
  parsed <- p2 & is.na(hit)
  lsn2 <- gsub("[^0-9]", "", sub(rx2, "\\2", d$id_clean))
  d$lsn   <- ifelse(!is.na(hit), mf$lsn[hit], ifelse(parsed, lsn2, NA_character_))
  d$plate <- ifelse(!is.na(hit), mf$plate[hit], ifelse(parsed, pl2, NA_integer_))
  d$well  <- ifelse(!is.na(hit), mf$well[hit], ifelse(parsed, wl2, NA_character_))
  d$in_manifest <- !is.na(hit)
  d$pool_other <- FALSE
  pjj <- rep(NA_integer_, nrow(d)); mem <- rep(FALSE, nrow(d))
  if (any(is_pool)) {                 # pooled injection -> source well of this peptide in that pool
    akey <- function(x) toupper(clean_id(x))           # peptide names may carry invisible characters (zero-width spaces)
    pjj <- match(paste(d$pool, akey(d$analyte)), paste(pp$pool, akey(pp$analyte)))
    mem <- is_pool & !is.na(pjj)
    plsn <- pep$lsn[dplyr::coalesce(match(d$analyte, pep$analyte), match(akey(d$analyte), akey(pep$analyte)))]
    d$lsn[mem] <- dplyr::coalesce(plsn[mem], pp$lsn[pjj[mem]])
    d$plate[mem] <- pp$plate[pjj[mem]]; d$well[mem] <- pp$well[pjj[mem]]
    mh <- match(paste(d$plate, d$well), paste(mf$plate, mf$well))
    d$custom_id[mem] <- ifelse(is.na(mh[mem]), paste0(d$pool[mem], ":", d$analyte[mem]), mf$custom_id[mh[mem]])
    d$in_manifest[mem] <- !is.na(mh[mem])
    oth <- is_pool & !mem
    d$pool_other[oth] <- TRUE
    d$lsn[oth] <- NA; d$plate[oth] <- NA; d$well[oth] <- NA
  }
  not_s <- d$cls != "SAMPLE"
  d$lsn[not_s] <- NA; d$plate[not_s] <- NA; d$well[not_s] <- NA
  d$well_row <- ifelse(is.na(d$well), NA_character_, sub("^[0-9]+", "", d$well))
  d$well_col <- ifelse(is.na(d$well), NA_integer_, suppressWarnings(as.integer(sub("[A-H]$", "", d$well))))
  d$owner <- pep$analyte[match(d$lsn, pep$lsn)]
  d$group <- pep$group[match(d$owner, pep$analyte)]
  if (any(d$pool_other)) d$owner[d$pool_other] <- paste0(d$pool[d$pool_other], " (pool)")

  # ---- plate map: expected peptide and side of the well
  pk <- paste(d$plate, d$well); pmk <- paste(pm$plate, pm$well)
  j <- match(pk, pmk)
  d$pm_analyte <- ifelse(d$cls == "SAMPLE", pm$pm_analyte[j], NA_character_)
  side_pm <- pm$pm_side[j]
  side_pl <- unname(settings$plate_side[as.character(d$plate)])
  d$side <- ifelse(d$cls == "SAMPLE", dplyr::coalesce(side_pm, side_pl), NA_character_)
  d$rep  <- ifelse(d$cls == "SAMPLE", (match(d$well_row, LETTERS) - 1) %% 4 + 1, NA_integer_)
  d$dil  <- ifelse(d$cls == "SAMPLE", ifelse(d$side %in% "APICAL", settings$dil_apical, settings$dil_basal), NA_real_)
  if (any(mem)) {                      # pooled wells: the plan factor replaces dil_apical / dil_basal (never both)
    d$side[mem] <- dplyr::coalesce(d$side[mem], pp$side[pjj[mem]])
    d$dil[mem] <- pp$factor[pjj[mem]]
  }
  if (any(d$pool_other)) { d$side[d$pool_other] <- pp$side[match(d$pool[d$pool_other], pp$pool)]; d$dil[d$pool_other] <- NA_real_ }

  # ---- standards: mix, nominal amount
  # "Mix2_CAL 3" = mix 2, level 3. A name without a Mix prefix ("CAL 3", "CAL 3-2") belongs to mix 1, one calibration
  # curve for all peptides. A "-n" suffix is the replicate of that level. A blank Level column is read from the name.
  has_mix <- grepl("^Mix[0-9]+_", nm, ignore.case = TRUE)
  d$mix <- ifelse(d$cls == "STD", ifelse(has_mix, sub("^Mix([0-9]+)_.*", "\\1", nm, ignore.case = TRUE), "1"), NA_character_)
  std_core <- sub("^Mix[0-9]+_", "", nm, ignore.case = TRUE)
  std_ok <- d$cls == "STD" & grepl("^(CAL|STD|S)[ _]?[0-9]+(-[0-9]+)?$", std_core, ignore.case = TRUE)
  lv_nm <- ifelse(std_ok, suppressWarnings(as.integer(sub("^(CAL|STD|S)[ _]?([0-9]+)(-[0-9]+)?$", "\\2", std_core, ignore.case = TRUE))), NA_integer_)
  d$level <- ifelse(d$cls == "STD" & is.na(d$level), lv_nm, d$level)
  d$std_rep <- ifelse(std_ok & grepl("-[0-9]+$", std_core), suppressWarnings(as.integer(sub("^.*-([0-9]+)$", "\\1", std_core))), NA_integer_)
  d$theo_export <- d$theo
  if (identical(settings$theo_source, "protocol")) {
    ok <- d$cls == "STD" & d$level %in% seq_along(settings$std_levels_nM)
    d$theo[ok] <- settings$std_levels_nM[d$level[ok]]
  }

  # ---- checks of the mapping
  ck <- list()
  add <- function(check, analyte = "", detail = "", severity = "note")
    ck[[length(ck) + 1]] <<- tibble::tibble(severity = severity, check = check, analyte = analyte, detail = detail)

  ign <- d %>% filter(cls == "OTHER") %>% distinct(name)
  if (nrow(ign)) add("Injections ignored (no rule matched)", "", paste(ign$name, collapse = ", "), "warning")

  s <- d %>% filter(cls == "SAMPLE", !pool_other)
  unk <- s %>% filter(is.na(owner)) %>% distinct(custom_id)
  if (nrow(unk)) add("Sample not linked to a peptide (LSN missing from Final Protocol)", "", paste(unk$custom_id, collapse = ", "), "error")
  fx <- s %>% filter(!is.na(name_fixed)) %>% distinct(name, custom_id, name_fixed)
  if (nrow(fx)) add("Sample name contained unexpected characters; mapped anyway", "",
                    paste0(fx$name, " -> ", fx$custom_id, " (matched by ", fx$name_fixed, ")", collapse = "; "), "warning")
  nof <- s %>% filter(!in_manifest) %>% distinct(custom_id)
  if (nrow(nof) && nrow(mf)) add("Sample name not found in the Manifest sheet", "", paste(nof$custom_id, collapse = ", "), "warning")
  dis <- s %>% filter(!is.na(owner), !is.na(pm_analyte), owner != pm_analyte) %>% distinct(custom_id, owner, pm_analyte)
  if (nrow(dis)) add("LSN peptide differs from the plate-map peptide", "",
                      paste0(dis$custom_id, " (LSN: ", dis$owner, ", plate map: ", dis$pm_analyte, ")", collapse = "; "), "error")
  nopm <- s %>% filter(is.na(pm_analyte)) %>% distinct(custom_id)
  if (nrow(nopm) && nrow(pm)) add("Well not found on the plate map", "", paste(nopm$custom_id, collapse = ", "), "warning")
  badside <- s %>% filter(is.na(side)) %>% distinct(custom_id)
  if (nrow(badside)) add("Side (apical / basal) could not be assigned", "", paste(badside$custom_id, collapse = ", "), "error")
  miss <- setdiff(mf$custom_id, d$custom_id[d$cls == "SAMPLE"])
  if (length(miss)) add("Manifest wells without an injection", "", paste(miss, collapse = ", "), "warning")

  own <- s %>% filter(!is.na(owner)) %>% distinct(owner, custom_id, .keep_all = TRUE)
  for (an in pep$analyte) {
    n_inj <- sum(s$owner %in% an & s$analyte == an)
    n_well <- dplyr::n_distinct(s$custom_id[s$owner %in% an & s$analyte == an])
    n_exp <- pep$n_expected[pep$analyte == an]
    if (!is.na(n_exp) && n_well != n_exp)
      add("Number of wells differs from the protocol", an, paste0(n_well, " wells, protocol lists ", n_exp), "warning")
    if (n_inj > n_well)
      add("Re-injected well", an, paste(unique(s$name[s$owner %in% an & s$analyte == an & s$reinj]), collapse = ", "), "note")
  }
  # pooled injections
  if (!is.null(pp) && nrow(pp)) {
    pl <- pooling_summary(d, pp)
    if (pl$n_injected == 0) {
      add("Pool plan given but no injection is named after a pool", "", paste0("expected names such as ", paste(head(unique(pp$pool), 3), collapse = ", ")), "warning")
    } else {
      add("Pooled injections mapped to their source wells", "",
          paste0(pl$n_injected, " of ", pl$n_pools, " pools injected, ", sum(mem & !d$reinj), " peptide results; back-calculation factor from the pool plan: apical ",
                 pl$factor_apical, "x, basal ", pl$factor_basal, "x (replaces dil_apical ", settings$dil_apical, " / dil_basal ", settings$dil_basal, " for pooled wells)"), "note")
      if (length(pl$not_injected)) add("Pool in the plan without an injection", "", paste(pl$not_injected, collapse = ", "), "warning")
      inj_p <- unique(d$pool[!is.na(d$pool)])
      nomem <- pp %>% filter(pool %in% inj_p, !paste(pool, toupper(clean_id(analyte))) %in% paste(d$pool, toupper(clean_id(d$analyte))))
      if (nrow(nomem)) add("Pooled peptide has no block in the raw file", "", paste(nomem$pool, nomem$analyte, collapse = ", "), "error")
      pdif <- c(APICAL = settings$dil_apical, BASAL = settings$dil_basal)
      bad <- pp %>% filter(is.finite(predilution), side %in% names(pdif), abs(predilution - pdif[side]) > 1e-9) %>% distinct(side, predilution)
      for (i in seq_len(nrow(bad)))
        add("Pool plan pre-dilution differs from the settings", "",
            paste0(tolower(bad$side[i]), ": plan ", bad$predilution[i], "x, settings ", pdif[bad$side[i]], "x. The plan value is used for pooled wells."), "warning")
    }
  }
  miss_pep <- setdiff(pep$analyte, d$analyte)
  if (length(miss_pep)) add("Peptide in the protocol has no block in the raw file", "", paste(miss_pep, collapse = ", "), "error")
  extra <- setdiff(unique(d$analyte), pep$analyte)
  if (length(extra)) add("Block in the raw file is not a protocol peptide", "", paste(extra, collapse = ", "), "warning")

  # standards whose export nominal differs from the protocol level list
  lv <- settings$std_levels_nM
  sd_ <- d %>% filter(cls == "STD", level %in% seq_along(lv), is.finite(theo_export)) %>%
    mutate(protocol_theo = lv[level]) %>% filter(abs(theo_export - protocol_theo) > 1e-9) %>%
    group_by(mix, level, theo_export, protocol_theo) %>%
    summarise(analytes = paste(sort(unique(analyte)), collapse = ", "), .groups = "drop")
  for (i in seq_len(nrow(sd_)))
    add("Theo. Amt in the export differs from the protocol level list", paste0("Mix", sd_$mix[i]),
        paste0("Level ", sd_$level[i], ": export ", sd_$theo_export[i], ", protocol ", sd_$protocol_theo[i], " (", sd_$analytes[i], "). ",
               if (identical(settings$theo_source, "protocol")) "Protocol value used." else "Export value used."), "warning")

  list(dat = d, checks = if (length(ck)) dplyr::bind_rows(ck) else tibble::tibble(severity = character(), check = character(), analyte = character(), detail = character()))
}

#' Add the response, own-mix flag, empty-well flag and comment to the mapped table
#' @noRd
prepare_responses <- function(dat, settings) {
  d <- dat
  d$ratio <- ifelse(is.finite(d$area) & is.finite(d$istd_area) & d$istd_area > 0, d$area / d$istd_area, NA_real_)
  d$response <- if (identical(settings$response, "area")) d$area else d$ratio

  # own mix of every peptide = mix whose standards carry a nominal amount
  own_mix <- d %>% filter(cls == "STD", is.finite(theo), !is.na(mix)) %>%
    count(analyte, mix) %>% group_by(analyte) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>%
    transmute(analyte, own_mix = mix)
  d <- d %>% left_join(own_mix, by = "analyte")
  d$nominal <- ifelse(d$cls == "STD" & !is.na(d$own_mix) & d$mix %in% d$own_mix & d$mix == d$own_mix, d$theo, NA_real_)

  # which rows belong on the peptide's own sheet
  d$own_row <- dplyr::case_when(
    d$cls == "STD"    ~ !is.na(d$own_mix) & d$mix == d$own_mix,
    d$cls == "SAMPLE" ~ !is.na(d$owner) & d$owner == d$analyte,
    d$cls == "OTHER"  ~ FALSE,
    TRUE ~ TRUE)

  med <- d %>% filter(cls == "SAMPLE", own_row) %>% group_by(analyte) %>%
    summarise(med_is = median(istd_area, na.rm = TRUE), .groups = "drop")
  d <- d %>% left_join(med, by = "analyte")
  d$empty_well <- d$cls == "SAMPLE" & d$own_row & (is.na(d$istd_area) | d$istd_area < settings$empty_istd_frac * d$med_is)
  d$med_is <- NULL
  d
}
