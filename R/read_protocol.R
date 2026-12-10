# Reader for the client protocol workbook ------------------------------------------------------
# Sheets used (names are matched after trimming spaces, case ignored):
#   Final Protocol            group, peptide, number of samples, LSN, dose concentration, dose volume
#   Plate Map                 grids for plate 1 (apical) and plate 2 (basal): peptide name in every well
#   Manifest Concentration    Custom ID, plate and well of every sample
#   Compound List for Quantitation   molecular weight and lot per peptide (optional)

#' @noRd
pick_sheet <- function(sheets, rx) {
  s <- sheets[grepl(rx, trimws(sheets), ignore.case = TRUE)]
  if (length(s)) s[1] else NA_character_
}

# Return the sheet as a character matrix, header row found by a regex on its cells
#' @noRd
sheet_table <- function(mats, sheet, header_rx) {
  m <- mats[[sheet]]
  hr <- which(apply(m, 1, function(r) any(grepl(header_rx, r, ignore.case = TRUE))))[1]
  if (is.na(hr)) return(NULL)
  nm <- trimws(gsub("\u00a0", " ", m[hr, ]))
  body <- m[(hr + 1):nrow(m), , drop = FALSE]
  body[] <- trimws(gsub("\u00a0", " ", body))
  body <- body[rowSums(body != "") > 0, , drop = FALSE]
  colnames(body) <- nm
  as.data.frame(body, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Read the protocol workbook
#' @return list(peptides, manifest, platemap, volumes, doses, file)
#' @param path path of the protocol workbook (.xlsx)
#' @export
read_protocol <- function(path) {
  mats <- read_text_matrices(path)
  sh <- names(mats)

  ## Final Protocol -> peptides
  s_fp <- pick_sheet(sh, "^final protocol")
  if (is.na(s_fp)) stop("Sheet 'Final Protocol' not found in ", basename(path))
  fp <- sheet_table(mats, s_fp, "Peptide LSN|Treatment Description")
  if (is.null(fp)) stop("Header row ('Peptide LSN') not found on sheet '", s_fp, "'")
  g <- function(rx) { j <- find_col(names(fp), rx); if (is.na(j)) rep(NA_character_, nrow(fp)) else fp[[j]] }
  peptides <- tibble::tibble(
    group = suppressWarnings(as.integer(g("^subject group"))), analyte = g("^treatment desc"),
    n_expected = suppressWarnings(as.integer(g("^# of samples"))), lsn = gsub("[^0-9A-Za-z]", "", g("lsn")),
    dose_uM = num_clean(g("^dose conc")), dose_uL = num_clean(g("^dose vol")), route = g("^route")) %>%
    filter(!is.na(group), nzchar(analyte), grepl("^[0-9]+$", lsn))
  if (!nrow(peptides)) stop("No peptide rows found on sheet '", s_fp, "'")

  ## Compound list -> molecular weight and lot (optional)
  s_cl <- pick_sheet(sh, "^compound list")
  if (!is.na(s_cl)) {
    cl <- sheet_table(mats, s_cl, "^Compound")
    if (!is.null(cl) && !is.na(find_col(names(cl), "^compound"))) {
      jn <- find_col(names(cl), "^compound"); jm <- find_col(names(cl), "^molecular weight"); jl <- find_col(names(cl), "^lot")
      info <- tibble::tibble(analyte = trimws(cl[[jn]]),
                             MW_Da = if (!is.na(jm)) num_clean(cl[[jm]]) else NA_real_,
                             lot = if (!is.na(jl)) cl[[jl]] else NA_character_) %>%
        filter(nzchar(analyte)) %>% distinct(analyte, .keep_all = TRUE)
      peptides <- peptides %>% left_join(info, by = "analyte")
    }
  }
  if (!"MW_Da" %in% names(peptides)) { peptides$MW_Da <- NA_real_; peptides$lot <- NA_character_ }

  ## Manifest -> Custom ID, plate, well
  s_mf <- pick_sheet(sh, "^manifest")
  manifest <- tibble::tibble(custom_id = character(), lsn = character(), plate = integer(), well = character(),
                             group = integer(), dose_uM = numeric())
  manifest_full <- NULL
  if (!is.na(s_mf)) {
    mf <- sheet_table(mats, s_mf, "Custom ID")
    if (!is.null(mf)) {
      manifest_full <- mf
      gm <- function(rx) { j <- find_col(names(mf), rx); if (is.na(j)) rep(NA_character_, nrow(mf)) else mf[[j]] }
      du <- tolower(gm("^dose units")); dv <- num_clean(gm("^dose$"))
      dose_nM <- ifelse(is.na(dv) | is.na(du) | !nzchar(du), NA_real_, mapply(function(v, u) to_nM(v, u), dv, du))
      manifest <- tibble::tibble(custom_id = gm("^custom id"), lsn = gsub("[^0-9A-Za-z]", "", gm("^treatment compound")),
                                 plate = suppressWarnings(as.integer(gsub("\\D", "", gm("^plate")))),
                                 well = toupper(gsub("[^A-Za-z0-9]", "", gm("^well"))), group = suppressWarnings(as.integer(gm("^subject group"))),
                                 dose_uM = dose_nM / 1000) %>%
        filter(nzchar(custom_id)) %>% distinct(custom_id, .keep_all = TRUE)
    }
  }

  ## Plate map grids
  s_pm <- pick_sheet(sh, "^plate map")
  platemap <- tibble::tibble(plate = integer(), well = character(), row = character(), col = integer(),
                             label = character(), pm_analyte = character(), pm_side = character())
  volumes <- list()
  if (!is.na(s_pm)) {
    m <- mats[[s_pm]]
    tt <- which(matrix(grepl("^plate\\s*[0-9]+", m, ignore.case = TRUE), nrow(m)), arr.ind = TRUE)
    for (k in seq_len(nrow(tt))) {
      r <- tt[k, 1]; c0 <- tt[k, 2]; title <- m[r, c0]
      pl <- as.integer(sub("^plate\\s*([0-9]+).*", "\\1", title, ignore.case = TRUE))
      # header row of column numbers is the next row that holds 1..12
      hr <- r + 1
      while (hr <= min(r + 4, nrow(m)) && sum(grepl("^[0-9]+$", m[hr, ])) < 6) hr <- hr + 1
      if (hr > nrow(m) || sum(grepl("^[0-9]+$", m[hr, ])) < 6) next
      colidx <- which(grepl("^[0-9]+$", m[hr, ])); colnum <- as.integer(m[hr, colidx])
      uL <- suppressWarnings(as.numeric(sub(".*?([0-9.]+)\\s*[u\u00b5]L.*", "\\1", title, ignore.case = TRUE, perl = TRUE)))
      side_t <- if (grepl("apical", title, ignore.case = TRUE)) "apical" else if (grepl("basal", title, ignore.case = TRUE)) "basal" else NA
      if (is.finite(uL) && !is.na(side_t)) volumes[[side_t]] <- uL / 1000
      for (rr in (hr + 1):min(hr + 8, nrow(m))) {
        rl <- toupper(m[rr, hr * 0 + (colidx[1] - 1)])
        if (!rl %in% LETTERS[1:8]) next
        for (j in seq_along(colidx)) {
          lab <- m[rr, colidx[j]]
          if (!nzchar(lab)) next
          platemap <- bind_rows(platemap, tibble::tibble(
            plate = pl, well = paste0(colnum[j], rl), row = rl, col = colnum[j], label = lab,
            pm_analyte = trimws(sub("\\s*\\(.*\\)\\s*$", "", lab)),
            pm_side = if (grepl("\\(apical\\)", lab, ignore.case = TRUE)) "APICAL"
                      else if (grepl("\\(basal\\)", lab, ignore.case = TRUE)) "BASAL" else NA_character_))
        }
      }
    }
  }
  pp_msg("Protocol: ", nrow(peptides), " peptides, ", nrow(manifest), " manifest wells, ", nrow(platemap),
         " plate-map wells (plates ", paste(sort(unique(platemap$plate)), collapse = ", "), ")")
  list(peptides = peptides, manifest = manifest, manifest_full = manifest_full, platemap = platemap, volumes = volumes,
       file = path, sheets = sh)
}
