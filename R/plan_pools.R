# Pre-LC-MS pooling: pool scheme and bench worksheet ------------------------

#' Plan sample pools from a calibrator mix assignment
#'
#' For each mix and each plate row, the wells holding that mix's peptides
#' are pooled into one tube. Pool_1_A holds every Mix1 peptide sampled in
#' row A, across all plates. Rows already separate the compartments
#' (A-D apical, E-H basal in the standard layout); if a row ever holds both
#' compartments, the pool is split and the name gets a compartment suffix.
#'
#' Each peptide comes from exactly one well per pool, so a pool result maps
#' back to one well. The pooling factor for a well is the final pool volume
#' divided by the volume taken from that well. Apical samples are diluted
#' before pooling (100x by default, as in the current protocol), so the total
#' dilution factor for a well is pre-dilution x pooling factor.
#'
#' Calibrators can be diluted in step with the pools (for example 50 uL of
#' premixed calibrator taken to 450 uL with 50:50 PAPP buffer:plasma, a 9x
#' dilution). When the curve is then entered at the undiluted nominal
#' concentrations, that 9x cancels the 9x pooling dilution. The back-
#' calculation factor is therefore total dilution / `calibrator_dilution`.
#'
#' @param layout Well layout, from [read_pooling_inputs()]`$layout`.
#' @param mixes Mix assignment, from [assign_mixes()].
#' @param vol_uL Volume (uL) put into the pool for each well, by compartment.
#'   For a pre-diluted compartment this is volume of the diluted sample.
#' @param predilution Dilution applied to each sample before pooling, by
#'   compartment. Default 100x apical, neat basal.
#' @param extract_uL Volume of each pool taken for extraction. NULL (default)
#'   extracts the whole pool.
#' @param n_loads Number of loads needed to put the extracted volume on the
#'   SPE plate (for example 2 for an HLB microElution plate). Default 1.
#' @param calibrator_uL Volume of premixed calibrator taken per level.
#' @param calibrator_dilution Factor by which each calibrator is diluted to
#'   match the pools, when the curve is entered at undiluted nominal values.
#'   Default 1 (no parallel dilution).
#' @param calibrator_diluent Text naming the calibrator diluent.
#' @param diluent_uL Blank matrix or buffer (uL) added to each pool. Default 0.
#' @param prefix Pool name prefix.
#' @param name_with_compartment If TRUE, names always carry the compartment
#'   (Pool_1_A_AP, Pool_1_E_BL).
#' @param available_uL Well volume by compartment, used to warn when the
#'   pooling volume takes too much.
#' @return A list of class `pool_plan` with `bench` (one row per source
#'   well), `summary` (one row per pool), `mixes` and `settings`.
#' @export
plan_pools <- function(layout, mixes,
                       vol_uL = c(Apical = 10, Basal = 10),
                       predilution = c(Apical = 100, Basal = 1),
                       extract_uL = NULL, n_loads = 1,
                       calibrator_uL = 50, calibrator_dilution = 1,
                       calibrator_diluent = "50:50 PAPP buffer:plasma",
                       diluent_uL = 0, prefix = "Pool",
                       name_with_compartment = FALSE,
                       available_uL = c(Apical = 100, Basal = 200)) {
  need <- c("Subject", "PlateID", "Well", "Row", "Col", "Peptide", "Compartment")
  miss <- setdiff(need, names(layout))
  if (length(miss)) stop("layout is missing: ", paste(miss, collapse = ", "),
                         call. = FALSE)
  lay <- layout
  lay$Mix <- mixes$Mix[match(lay$Peptide, mixes$Peptide)]
  if (anyNA(lay$Mix)) {
    stop("No mix for peptide(s): ",
         paste(unique(lay$Peptide[is.na(lay$Mix)]), collapse = ", "), call. = FALSE)
  }
  if (!all(unique(lay$Compartment) %in% names(vol_uL))) {
    stop("vol_uL needs a value for each compartment: ",
         paste(unique(lay$Compartment), collapse = ", "), call. = FALSE)
  }
  abbrev <- c(Apical = "AP", Basal = "BL")

  grp <- paste(lay$Mix, lay$Row, sep = "_")
  mixed_rows <- tapply(lay$Compartment, grp, function(x) length(unique(x)) > 1)
  lay$Pool <- paste(prefix, lay$Mix, lay$Row, sep = "_")
  split_me <- name_with_compartment | mixed_rows[grp]
  lay$Pool[split_me] <- paste(lay$Pool[split_me],
                              ifelse(is.na(abbrev[lay$Compartment[split_me]]),
                                     lay$Compartment[split_me],
                                     abbrev[lay$Compartment[split_me]]),
                              sep = "_")
  if (any(mixed_rows) && !name_with_compartment) {
    warning("Some rows hold both compartments; those pools were split and ",
            "named with a compartment suffix.", call. = FALSE)
  }

  dup <- duplicated(paste(lay$Pool, lay$Peptide))
  if (any(dup)) {
    stop("A pool would hold the same peptide from two wells, so its result ",
         "could not be mapped back: ",
         paste(unique(paste(lay$Pool[dup], lay$Peptide[dup])), collapse = "; "),
         call. = FALSE)
  }

  if (!all(unique(lay$Compartment) %in% names(predilution))) {
    stop("predilution needs a value for each compartment.", call. = FALSE)
  }
  lay$Vol_uL <- unname(vol_uL[lay$Compartment])
  lay$Predilution <- unname(predilution[lay$Compartment])
  # neat volume drawn from the well (pre-dilution makes it smaller)
  over <- !is.na(available_uL[lay$Compartment]) &
    lay$Vol_uL / lay$Predilution > unname(available_uL[lay$Compartment])
  if (any(over)) stop("Pooling volume exceeds the well volume.", call. = FALSE)

  pool_tot <- tapply(lay$Vol_uL, lay$Pool, sum) + diluent_uL
  lay$Pool_total_uL <- as.numeric(pool_tot[lay$Pool])
  if (is.null(extract_uL)) {
    lay$Extract_uL <- lay$Pool_total_uL          # whole pool
    short <- character()
  } else {
    lay$Extract_uL <- extract_uL
    short <- unique(lay$Pool[lay$Pool_total_uL < extract_uL])
  }
  if (length(short)) {
    stop(sprintf("Pool volume is below the %s uL extraction volume for: %s",
                 extract_uL, paste(short, collapse = ", ")), call. = FALSE)
  }
  lay$Pooling_factor <- lay$Pool_total_uL / lay$Vol_uL
  lay$Total_dilution_factor <- lay$Predilution * lay$Pooling_factor
  lay$Back_calc_factor <- lay$Total_dilution_factor / calibrator_dilution
  lay$SPE_load <- if (n_loads > 1) {
    sprintf("%d x %s uL", n_loads, signif(lay$Extract_uL / n_loads, 4))
  } else sprintf("%s uL", lay$Extract_uL)

  row_rank <- match(lay$Row, LETTERS)
  lay <- lay[order(lay$Mix, row_rank, lay$Pool, as.integer(lay$PlateID),
                   lay$Col), , drop = FALSE]
  pools <- unique(lay$Pool)
  lay$Tube <- match(lay$Pool, pools)

  bench <- data.frame(
    Tube = lay$Tube, Pool = lay$Pool, Mix = paste0("Mix", lay$Mix),
    Compartment = lay$Compartment, Source_plate = paste("Plate", lay$PlateID),
    Well = lay$Well, Row = lay$Row, Col = lay$Col, Peptide = lay$Peptide,
    LSN = if ("LSN" %in% names(lay)) lay$LSN else NA_character_,
    Subject = lay$Subject,
    Sample_to_pool = ifelse(lay$Predilution > 1,
                            sprintf("%sx diluted", lay$Predilution), "Neat"),
    Predilution_factor = lay$Predilution, Volume_uL = lay$Vol_uL,
    Pool_total_uL = lay$Pool_total_uL, Extract_uL = lay$Extract_uL,
    Pooling_factor = lay$Pooling_factor,
    Total_dilution_factor = lay$Total_dilution_factor,
    Calibrator_dilution = calibrator_dilution,
    Back_calc_factor = lay$Back_calc_factor,
    stringsAsFactors = FALSE)
  rownames(bench) <- NULL

  summary <- do.call(rbind, lapply(split(bench, factor(bench$Pool, pools)),
                                   function(d) {
    data.frame(
      Tube = d$Tube[1], Pool = d$Pool[1], Mix = d$Mix[1], Row = d$Row[1],
      Compartment = paste(unique(d$Compartment), collapse = "/"),
      N_wells = nrow(d), Sample_to_pool = paste(unique(d$Sample_to_pool), collapse = "/"),
      Volume_per_well_uL = paste(unique(d$Volume_uL), collapse = "/"),
      Diluent_uL = diluent_uL, Pool_total_uL = d$Pool_total_uL[1],
      Extract_uL = d$Extract_uL[1], SPE_load = lay$SPE_load[match(d$Pool[1], lay$Pool)],
      Pooling_factor = paste(unique(signif(d$Pooling_factor, 4)), collapse = "/"),
      Total_dilution_factor = paste(unique(signif(d$Total_dilution_factor, 4)), collapse = "/"),
      Back_calc_factor = paste(unique(signif(d$Back_calc_factor, 4)), collapse = "/"),
      Plates = paste(unique(d$Source_plate), collapse = ", "),
      Peptides = paste(d$Peptide, collapse = ", "),
      Subjects = paste(d$Subject, collapse = ", "),
      stringsAsFactors = FALSE)
  }))
  rownames(summary) <- NULL

  structure(list(bench = bench, summary = summary, mixes = mixes,
                 settings = list(vol_uL = vol_uL, predilution = predilution,
                                 extract_uL = extract_uL, n_loads = n_loads,
                                 calibrator_uL = calibrator_uL,
                                 calibrator_dilution = calibrator_dilution,
                                 calibrator_diluent = calibrator_diluent,
                                 diluent_uL = diluent_uL,
                                 prefix = prefix,
                                 name_with_compartment = name_with_compartment)),
            class = "pool_plan")
}

#' @export
print.pool_plan <- function(x, ...) {
  cat(sprintf("Pool plan: %d pools from %d wells; %d peptides in %d mixes\n",
              nrow(x$summary), nrow(x$bench), nrow(x$mixes),
              length(unique(x$mixes$Mix))))
  print(x$summary[, c("Pool", "Compartment", "N_wells", "Pooling_factor",
                      "Total_dilution_factor", "Back_calc_factor")],
        row.names = FALSE)
  invisible(x)
}

#' Blank results template for a pool plan
#'
#' One row per pool and expected peptide, with an empty `Conc_nM` column, in
#' the long format that [backfill_pool_results()] reads.
#'
#' @param plan A `pool_plan`.
#' @return A data frame.
#' @export
pool_results_template <- function(plan) {
  b <- plan$bench
  data.frame(Pool = b$Pool, Peptide = b$Peptide, LSN = b$LSN,
             Conc_nM = NA_real_, stringsAsFactors = FALSE)
}

#' Draw the plates as 96-well grids on a worksheet, each well coloured by mix
#'
#' One grid per source plate (rows A-H, columns 1-12). A pooled well shows its pool and peptide
#' and is filled green (Mix1) or pink (Mix2); wells not in any pool are grey. A legend and a key
#' that lists the wells of each pool follow the grids.
#' @param wb openxlsx workbook.
#' @param bench the bench table of a `pool_plan`.
#' @param sheet sheet name.
#' @noRd
add_plate_map_sheet <- function(wb, bench, sheet = "Plate_Map") {
  openxlsx::addWorksheet(wb, sheet, gridLines = FALSE)
  cs <- function(...) openxlsx::createStyle(...)
  fills <- c(Mix1 = "#00A86B", Mix2 = "#FFD6E0")
  fonts <- c(Mix1 = "#FFFFFF", Mix2 = "#3A0D19")
  mixes <- sort(unique(bench$Mix))
  extra <- setdiff(mixes, names(fills))                      # more than two mixes: extra colours
  if (length(extra)) {
    pal <- c("#4C78A8", "#F2CF5B", "#B279A2", "#9D755D")
    fills[extra] <- pal[seq_along(extra)]; fonts[extra] <- "#0B0B0B"
  }
  st_title <- cs(fontSize = 14, textDecoration = "bold")
  st_head <- cs(fontSize = 10, textDecoration = "bold", halign = "center", valign = "center", fontColour = "#5A615D")
  st_side <- cs(fontSize = 9, halign = "left", valign = "center", fontColour = "#5A615D")
  st_empty <- cs(fgFill = "#EEF1EF", border = "TopBottomLeftRight", borderColour = "#FFFFFF")
  st_well <- lapply(names(fills), function(m) cs(fgFill = fills[[m]], fontColour = fonts[[m]], fontSize = 8,
                                                 halign = "center", valign = "center", wrapText = TRUE,
                                                 border = "TopBottomLeftRight", borderColour = "#FFFFFF"))
  names(st_well) <- names(fills)

  openxlsx::writeData(wb, sheet, "Plate map: which wells go into which pool", startRow = 1, startCol = 1)
  openxlsx::addStyle(wb, sheet, st_title, rows = 1, cols = 1)
  openxlsx::writeData(wb, sheet, "Each pooled well shows its pool and peptide. Pool_<mix>_<row> takes that row from every plate. Rows A-D apical, E-H basal.",
                      startRow = 2, startCol = 1)
  plates <- unique(bench$Source_plate)
  plates <- plates[order(suppressWarnings(as.integer(gsub("[^0-9]", "", plates))), plates)]
  wcol <- suppressWarnings(as.integer(bench$Col))
  wrow <- toupper(as.character(bench$Row))
  ncol_p <- max(12L, wcol, na.rm = TRUE)
  r <- 4
  for (pl in plates) {
    openxlsx::writeData(wb, sheet, pl, startRow = r, startCol = 1)
    openxlsx::addStyle(wb, sheet, cs(fontSize = 12, textDecoration = "bold"), rows = r, cols = 1)
    openxlsx::writeData(wb, sheet, t(seq_len(ncol_p)), startRow = r + 1, startCol = 3, colNames = FALSE)
    openxlsx::addStyle(wb, sheet, st_head, rows = r + 1, cols = 2 + seq_len(ncol_p), gridExpand = TRUE)
    for (i in seq_along(LETTERS[1:8])) {
      L <- LETTERS[i]; rr <- r + 1 + i
      openxlsx::writeData(wb, sheet, L, startRow = rr, startCol = 1)
      openxlsx::addStyle(wb, sheet, st_head, rows = rr, cols = 1)
      openxlsx::writeData(wb, sheet, if (i <= 4) "apical" else "basal", startRow = rr, startCol = 2)
      openxlsx::addStyle(wb, sheet, st_side, rows = rr, cols = 2)
      for (k in seq_len(ncol_p)) {
        j <- which(bench$Source_plate == pl & wrow == L & wcol == k)
        if (length(j)) {
          j <- j[1]
          openxlsx::writeData(wb, sheet, paste0(bench$Pool[j], "\n", bench$Peptide[j]), startRow = rr, startCol = 2 + k)
          openxlsx::addStyle(wb, sheet, st_well[[bench$Mix[j]]], rows = rr, cols = 2 + k)
        } else openxlsx::addStyle(wb, sheet, st_empty, rows = rr, cols = 2 + k)
      }
      openxlsx::setRowHeights(wb, sheet, rows = rr, heights = 34)
    }
    r <- r + 11
  }

  # legend
  openxlsx::writeData(wb, sheet, "Legend", startRow = r, startCol = 1)
  openxlsx::addStyle(wb, sheet, cs(fontSize = 12, textDecoration = "bold"), rows = r, cols = 1)
  for (m in mixes) {
    r <- r + 1
    openxlsx::writeData(wb, sheet, m, startRow = r, startCol = 3)
    openxlsx::addStyle(wb, sheet, st_well[[m]], rows = r, cols = 3)
    openxlsx::writeData(wb, sheet, paste(sort(unique(bench$Peptide[bench$Mix == m])), collapse = ", "), startRow = r, startCol = 4)
  }
  r <- r + 1
  openxlsx::addStyle(wb, sheet, st_empty, rows = r, cols = 3)
  openxlsx::writeData(wb, sheet, "Not pooled (empty, control or calibrator well)", startRow = r, startCol = 4)

  # key: wells of each pool
  key <- do.call(rbind, lapply(split(seq_len(nrow(bench)), factor(bench$Pool, levels = unique(bench$Pool))), function(ix) {
    b <- bench[ix, ]
    data.frame(Pool = b$Pool[1], Mix = b$Mix[1], Compartment = b$Compartment[1], Wells = length(ix),
               Source_wells = paste(vapply(split(b$Well, b$Source_plate), paste, "", collapse = " "), names(split(b$Well, b$Source_plate)),
                                    sep = " on ", collapse = "; "),
               stringsAsFactors = FALSE)
  }))
  r <- r + 2
  openxlsx::writeData(wb, sheet, "Wells in each pool", startRow = r, startCol = 1)
  openxlsx::addStyle(wb, sheet, cs(fontSize = 12, textDecoration = "bold"), rows = r, cols = 1)
  openxlsx::writeData(wb, sheet, key, startRow = r + 1, startCol = 1,
                      headerStyle = cs(textDecoration = "bold", fgFill = "#DDE6F0", border = "Bottom"))
  for (m in mixes) {
    ii <- which(key$Mix == m)
    if (length(ii)) openxlsx::addStyle(wb, sheet, cs(fgFill = fills[[m]], fontColour = fonts[[m]]), rows = r + 1 + ii, cols = 1)
  }
  openxlsx::setColWidths(wb, sheet, cols = 1:2, widths = c(10, 7))
  openxlsx::setColWidths(wb, sheet, cols = 2 + seq_len(ncol_p), widths = 10.5)
  openxlsx::pageSetup(wb, sheet, orientation = "landscape", fitToWidth = TRUE, fitToHeight = FALSE)
  invisible(wb)
}

#' Write the pooling plan to an Excel bench workbook
#'
#' Sheets: Bench_Worksheet (one line per transfer, with columns to initial),
#' Pool_Summary, Plate_Map (colour plate grids), Calibrator_Prep, Mix_Assignment, Conflicts, Results_Template, Notes.
#'
#' @param plan A `pool_plan` from [plan_pools()].
#' @param file Output .xlsx path.
#' @param source_file Name of the protocol workbook, recorded in Notes.
#' @param issues Character vector of input cross-check findings.
#' @return The file path, invisibly.
#' @export
write_pool_worksheet <- function(plan, file, source_file = NA_character_,
                                 issues = character()) {
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE6F0",
                              border = "Bottom", wrapText = TRUE)
  add <- function(name, df, widths = "auto") {
    openxlsx::addWorksheet(wb, name)
    openxlsx::writeData(wb, name, df, headerStyle = hs)
    openxlsx::freezePane(wb, name, firstRow = TRUE)
    openxlsx::setColWidths(wb, name, cols = seq_len(ncol(df)), widths = widths)
  }

  bench <- plan$bench
  bench$Transferred_initials <- ""
  bench$Date <- ""
  add("Bench_Worksheet", bench)
  # shade alternate pools for readability
  alt <- openxlsx::createStyle(fgFill = "#F3F6F9")
  rows <- which(bench$Tube %% 2 == 0) + 1
  if (length(rows)) {
    openxlsx::addStyle(wb, "Bench_Worksheet", alt, rows = rows,
                       cols = seq_len(ncol(bench)), gridExpand = TRUE)
  }

  sm <- plan$summary
  add("Pool_Summary", sm,
      widths = c(rep(12, ncol(sm) - 2), 60, 60))

  add_plate_map_sheet(wb, bench)

  ps <- plan$settings
  cal <- data.frame(
    Mix = paste0("Mix", sort(unique(plan$mixes$Mix))),
    Level = "Each calibrator and QC level",
    Premixed_calibrator_uL = ps$calibrator_uL,
    Diluent = ps$calibrator_diluent,
    Diluent_uL = ps$calibrator_uL * (ps$calibrator_dilution - 1),
    Final_uL = ps$calibrator_uL * ps$calibrator_dilution,
    Calibrator_dilution = ps$calibrator_dilution,
    Curve_entered_at = "Undiluted nominal concentration",
    stringsAsFactors = FALSE)
  add("Calibrator_Prep", cal)

  mx <- plan$mixes
  mx_out <- data.frame(
    Mix = paste0("Mix", mx$Mix), Peptide = mx$Peptide,
    LSN = if ("LSN" %in% names(mx)) mx$LSN else NA,
    Lot = if ("Lot" %in% names(mx)) mx$Lot else NA,
    MW = mx$MW, Charge = attr(mx, "settings")$z, Precursor_mz = round(mx$mz, 4),
    Nearest_in_mix_dmz = round(mx$Nearest_in_mix_dmz, 3),
    Conflicts_with = mx$Conflicts_with, stringsAsFactors = FALSE)
  add("Mix_Assignment", mx_out)

  cp <- attr(mx, "conflict_pairs")
  if (is.null(cp) || !nrow(cp)) cp <- data.frame(Note = "No conflicting pairs")
  else cp[c("mz_1", "mz_2", "dmz")] <- lapply(cp[c("mz_1", "mz_2", "dmz")], round, 4)
  add("Conflicts", cp)

  add("Results_Template", pool_results_template(plan))

  st <- attr(mx, "settings")
  notes <- data.frame(Item = c(
    "Source workbook", "Created", "Precursor charge", "Precursor m/z",
    "Conflict window (m/z)", "Mass shifts treated as conflicts (Da)",
    "Pinned peptides", "Pre-dilution before pooling",
    "Volume per well into pool (uL)", "Diluent per pool (uL)",
    "Extraction volume per pool (uL)", "SPE loads", "Calibrator prep",
    "Pool naming", "Pooling factor", "Total dilution factor",
    "Back-calculation factor", "Back-calculation", "Input checks"),
    Value = c(
      source_file, format(Sys.time(), "%Y-%m-%d %H:%M"), st$z,
      "(MW + z x 1.007276) / z, using the protocol MW",
      st$tol_mz,
      if (length(st$shift_da)) paste(st$shift_da, collapse = ", ") else "none",
      if (length(st$pin)) paste(names(st$pin), st$pin, sep = " -> Mix", collapse = "; ") else "none",
      paste0(names(plan$settings$predilution), " ", plan$settings$predilution,
             "x", collapse = "; "),
      paste(names(plan$settings$vol_uL), plan$settings$vol_uL, sep = " ", collapse = "; "),
      plan$settings$diluent_uL,
      if (is.null(plan$settings$extract_uL)) "whole pool" else plan$settings$extract_uL,
      plan$settings$n_loads,
      sprintf("%s uL premixed calibrator + %s uL %s (%sx)", ps$calibrator_uL,
              ps$calibrator_uL * (ps$calibrator_dilution - 1),
              ps$calibrator_diluent, ps$calibrator_dilution),
      "Pool_<mix>_<row>; Pool_1_A = all Mix1 peptides from row A across plates",
      "pool total volume / volume of that sample put into the pool",
      "pre-dilution x pooling factor",
      "total dilution factor / calibrator dilution",
      "well concentration = concentration read off the curve (at undiluted nominal values) x back-calculation factor",
      if (length(issues)) paste(issues, collapse = " | ") else "none"),
    stringsAsFactors = FALSE)
  add("Notes", notes, widths = c(34, 110))

  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
  invisible(file)
}
