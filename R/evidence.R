# PRM evidence from Thermo .raw files ----------------------------------------------------------------
# Reads the raw files directly with the rawrr package (Thermo RawFileReader, no conversion to mzML),
# finds the MS2 scans of every PRM target, builds the summed fragment-ion trace and the apex MS2
# spectrum, and returns tables and figures that serve as evidence for the peptide identity and the
# peak shape. Nothing here feeds the quantitation.
#
# Backend functions pp_raw_index() and pp_raw_spectra() are the only places that touch rawrr. A test
# backend can be set with options(PeptidePapp.raw_backend = list(index = f, spectra = g)).

#' @noRd
ev_norm <- function(x) gsub("[^a-z0-9]", "", tolower(as.character(x)))

#' @noRd
check_rawrr <- function() {
  if (!requireNamespace("rawrr", quietly = TRUE))
    stop("The PRM evidence module reads Thermo .raw files with the 'rawrr' package.\n",
         "  install.packages('BiocManager'); BiocManager::install('rawrr')\n",
         "  rawrr::installRawFileReaderDLLs()   # once, accepts Thermo's licence\n",
         "  rawrr::installRawrrExe()            # once, builds rawrr.exe (needed on Windows)\n",
         "  Windows uses the installed .NET Framework; Linux and macOS also need Mono.", call. = FALSE)
  invisible(TRUE)
}

#' Scan index of a raw file: scan, scan_type, rt (min), prec_mz, ms_order, charge
#' @noRd
pp_raw_index <- function(file) {
  be <- getOption("PeptidePapp.raw_backend")
  idx <- if (!is.null(be)) be$index(file) else { check_rawrr(); rawrr::readIndex(file) }
  idx <- as.data.frame(idx, stringsAsFactors = FALSE); nm <- tolower(names(idx))
  g <- function(n) if (n %in% nm) idx[[which(nm == n)[1]]] else rep(NA, nrow(idx))
  tibble::tibble(scan = as.integer(g("scan")), scan_type = as.character(g("scantype")), rt = as.numeric(g("starttime")),
                 prec_mz = as.numeric(g("precursormass")), ms_order = as.character(g("msorder")),
                 charge = suppressWarnings(as.integer(g("charge"))))
}

#' Peaks (mz, int) of one rawrr spectrum. Centroid data are used when present, profile data are peak-picked.
#' @noRd
spec_peaks <- function(s) {
  mz <- s$centroid.mZ; it <- s$centroid.intensity
  if (is.null(mz) || length(mz) == 0) {
    mz <- s$mZ; it <- s$intensity
    if (length(mz) > 5000) {
      i <- which(it[-c(1, length(it))] > it[-c(length(it) - 1, length(it))] & it[-c(1, length(it))] >= it[-c(1, 2)] & it[-c(1, length(it))] > 0.01 * max(it)) + 1
      mz <- mz[i]; it <- it[i]
    }
  }
  d <- data.frame(mz = as.numeric(mz), int = as.numeric(it))
  d <- d[is.finite(d$mz) & is.finite(d$int) & d$int > 0, , drop = FALSE]
  d[order(d$mz), , drop = FALSE]
}

#' Peak lists for a set of scan numbers (list named by scan number)
#' @noRd
pp_raw_spectra <- function(file, scans) {
  be <- getOption("PeptidePapp.raw_backend")
  out <- list()
  for (ch in split(scans, ceiling(seq_along(scans) / 100))) {
    sp <- if (!is.null(be)) be$spectra(file, ch) else { check_rawrr(); rawrr::readSpectrum(file, scan = ch) }
    if (inherits(sp, "rawrrSpectrum") || (is.list(sp) && !is.null(sp$mZ))) sp <- list(sp)
    for (i in seq_along(sp)) {
      id <- sp[[i]]$scan; id <- if (is.null(id)) ch[i] else id
      out[[as.character(id)]] <- spec_peaks(sp[[i]])
    }
  }
  out
}

## ---- targets ------------------------------------------------------------------------------------

#' Precursor m/z of every peptide and of the internal standard.
#' Sources, in order of priority: settings$evidence_targets_file (analyte, precursor_mz, charge) and the
#' protocol molecular weights (precursor at z = 4).
#' @noRd
evidence_targets <- function(protocol, settings) {
  z <- as.integer(settings$evidence_charge %||% 4L); pr <- 1.007276466
  pep <- protocol$peptides; rows <- list()
  # precursor m/z of every peptide from the molecular weight in the protocol: (MW + z * proton) / z
  if (!is.null(pep) && "MW_Da" %in% names(pep)) {
    ok <- is.finite(pep$MW_Da)
    if (any(!ok)) pp_msg("PRM: no molecular weight in the protocol for ", paste(pep$analyte[!ok], collapse = ", "), "; no precursor target for them")
    if (any(ok)) rows$protocol <- tibble::tibble(name = pep$analyte[ok], mz = (pep$MW_Da[ok] + z * pr) / z, z = z, source = "protocol MW")
  }
  tf <- settings$evidence_targets_file
  if (!is.null(tf) && !is.na(tf) && file.exists(tf)) {
    t <- read.csv(tf, stringsAsFactors = FALSE); names(t) <- tolower(trimws(names(t)))
    rows$file <- tibble::tibble(name = as.character(t$analyte), mz = as.numeric(t$precursor_mz),
                                z = if ("charge" %in% names(t)) as.integer(t$charge) else NA_integer_, source = "targets file")
  }
  # the internal standard is the same in every batch, so its precursor m/z is a setting
  im <- suppressWarnings(as.numeric(settings$istd_mz %||% NA))
  if (is.finite(im) && nzchar(settings$istd_name %||% "")) rows$istd <- tibble::tibble(name = settings$istd_name, mz = im, z = as.integer(settings$istd_charge %||% z), source = "settings")
  t <- dplyr::bind_rows(rows)
  empty <- tibble::tibble(analyte = character(), mz = numeric(), z = integer(), is_istd = logical(), is_control = logical(), source = character())
  if (!nrow(t)) return(empty)
  t <- t[nzchar(trimws(t$name)) & is.finite(t$mz), ]
  key <- ev_norm(t$name); ik <- ev_norm(settings$istd_name)
  t$is_istd <- nzchar(ik) & key == ik
  t$analyte <- ifelse(t$is_istd, settings$istd_name, ifelse(key %in% ev_norm(pep$analyte), pep$analyte[match(key, ev_norm(pep$analyte))], trimws(t$name)))
  if ("targets file" %in% t$source) t <- t[!(t$source == "protocol MW" & t$analyte %in% t$analyte[t$source == "targets file"]), ]
  cp <- toupper(settings$control_prefix %||% "GG-")
  t$is_control <- !t$is_istd & nzchar(cp) & startsWith(toupper(t$analyte), cp)
  t %>% distinct(analyte, mz, .keep_all = TRUE) %>% arrange(is_istd, !is_control) %>% select(analyte, mz, z, is_istd, is_control, source)
}

#' Optional fragment lists: csv with analyte, fragment_mz (theoretical m/z, one row per fragment)
#' @noRd
evidence_fragments <- function(settings, raw_data = NULL) {
  out <- list()
  # default source: the Quant Ion column of the Chromeleon export (fragment m/z values per peptide)
  if (!is.null(raw_data) && "quant_ion" %in% names(raw_data)) {
    q <- raw_data[!is.na(raw_data$quant_ion) & nzchar(raw_data$quant_ion), c("analyte", "quant_ion")]
    for (an in unique(q$analyte)) {
      s <- names(sort(table(q$quant_ion[q$analyte == an]), decreasing = TRUE))[1]
      v <- suppressWarnings(as.numeric(trimws(strsplit(s, "[,;]")[[1]]))); v <- v[is.finite(v)]
      if (length(v)) out[[an]] <- data.frame(mz = v, label = "")
    }
  }
  # an analyst csv overrides the export per peptide
  ff <- settings$evidence_fragments_file
  if (!is.null(ff) && !is.na(ff) && file.exists(ff)) {
    f <- read.csv(ff, stringsAsFactors = FALSE); names(f) <- tolower(trimws(names(f)))
    lab <- if ("label" %in% names(f)) as.character(f$label) else rep("", nrow(f))
    sp <- split(data.frame(mz = as.numeric(f$fragment_mz), label = lab), f$analyte)
    out[names(sp)] <- sp
  }
  out
}

#' Table of the raw files with role (standard or sample) and label
#' @noRd
evidence_files_table <- function(files, settings) {
  files <- normalizePath(files, mustWork = TRUE)
  t <- tibble::tibble(file = files, raw_file = basename(files))
  t$role <- ifelse(grepl("std|stand|cal|mix", t$raw_file, ignore.case = TRUE), "standard", "sample")
  t$label <- tools::file_path_sans_ext(t$raw_file)
  mm <- regmatches(t$raw_file, regexec("mix[ _-]*([0-9]+)", t$raw_file, ignore.case = TRUE))
  t$mix <- vapply(mm, function(z) if (length(z) > 1) z[2] else NA_character_, "")
  mp <- settings$evidence_map
  if (!is.null(mp) && !is.na(mp) && file.exists(mp)) {
    m <- read.csv(mp, stringsAsFactors = FALSE); names(m) <- tolower(trimws(names(m)))
    j <- match(tolower(t$raw_file), tolower(basename(m$raw_file)))
    if ("role" %in% names(m))  t$role[!is.na(j)]  <- tolower(trimws(m$role[j[!is.na(j)]]))
    if ("label" %in% names(m)) t$label[!is.na(j) & nzchar(m$label[j])] <- m$label[j[!is.na(j) & nzchar(m$label[j])]]
    if ("mix" %in% names(m)) { k <- !is.na(j) & nzchar(as.character(m$mix[j])); t$mix[k] <- gsub("[^0-9]", "", as.character(m$mix[j[k]])) }
  }
  t[order(t$role != "standard"), ]
}

## ---- extraction --------------------------------------------------------------------------------

#' @noRd
pick_fragments <- function(peaks, prec, n, min_rel = 0.05, spacing = 1.2) {
  p <- peaks[abs(peaks$mz - prec) > 1.5 & peaks$mz > 100, , drop = FALSE]
  if (!nrow(p)) return(numeric())
  p <- p[p$int >= min_rel * max(p$int), , drop = FALSE]; p <- p[order(-p$int), , drop = FALSE]
  sel <- numeric()
  for (i in seq_len(nrow(p))) {
    if (all(abs(sel - p$mz[i]) >= spacing)) sel <- c(sel, p$mz[i])
    if (length(sel) >= n) break
  }
  sort(sel)
}

#' @noRd
ion_int <- function(peaks, mz, ppm) {
  w <- abs(peaks$mz - mz) <= mz * ppm * 1e-6
  if (any(w)) max(peaks$int[w]) else 0
}
#' @noRd
ion_obs <- function(peaks, mz, ppm) {
  w <- which(abs(peaks$mz - mz) <= mz * ppm * 1e-6)
  if (!length(w)) return(NA_real_)
  peaks$mz[w[which.max(peaks$int[w])]]
}

#' @noRd
peak_window <- function(rt, y, a, frac = 0.05, half_width = 1) {
  thr <- frac * y[a]; l <- a; r <- a
  while (l > 1 && y[l - 1] > thr && rt[a] - rt[l - 1] <= half_width) l <- l - 1
  while (r < length(y) && y[r + 1] > thr && rt[r + 1] - rt[a] <= half_width) r <- r + 1
  c(l, r)
}

#' @noRd
fwhm_min <- function(rt, y, a) {
  h <- y[a] / 2
  cross <- function(idx) {                       # idx: indices walking away from the apex
    prev <- a
    for (j in idx) { if (y[j] < h) return(rt[prev] + (rt[j] - rt[prev]) * (y[prev] - h) / (y[prev] - y[j])); prev <- j }
    rt[prev]
  }
  right <- cross(seq_len(length(y) - a) + a); left <- cross(rev(seq_len(a - 1)))
  right - left
}

#' Extract the PRM evidence of all targets from one raw file
#' @param file path of the Thermo .raw file
#' @param role role of the file in the evidence report (e.g. standard or sample)
#' @param label display label of the file
#' @param targets table of target peptides and precursor m/z
#' @param settings settings list from [load_settings()]
#' @param frag_user optional list of user-defined fragment m/z by analyte
#' @param frag_ref list keyed "analyte|mz" with fragment m/z and apex data of a reference (standard) file
evidence_extract <- function(file, role, label, targets, settings, frag_user = list(), frag_ref = list()) {
  idx <- pp_raw_index(file)
  ms2 <- idx[grepl("ms2", tolower(paste(idx$ms_order, idx$scan_type))) & is.finite(idx$prec_mz), ]
  ppm <- settings$evidence_ppm; res <- list()
  # each MS2 scan goes to the target whose precursor m/z is nearest (within the tolerance), so close targets do not share scans
  dmat <- abs(outer(ms2$prec_mz, targets$mz, "-")); if (!nrow(ms2)) dmat <- matrix(numeric(0), 0, nrow(targets))
  dmin <- if (nrow(dmat)) apply(dmat, 1, min) else numeric(0)
  for (i in seq_len(nrow(targets))) {
    tg <- targets[i, ]; key <- paste(tg$analyte, tg$mz)
    sel <- ms2[dmat[, i] <= settings$evidence_prec_tol_mz & dmat[, i] <= dmin + 1e-6, ]; sel <- sel[order(sel$rt), ]
    meta0 <- tibble::tibble(label = label, role = role, raw_file = basename(file), analyte = tg$analyte, type = if (isTRUE(tg$is_istd)) "internal standard" else if (isTRUE(tg$is_control)) "control" else "test", precursor_mz = tg$mz,
                            charge = tg$z, n_scans = nrow(sel), detected = FALSE, apex_scan = NA_integer_, apex_rt_min = NA_real_,
                            fwhm_min = NA_real_, points_across_peak = NA_integer_, apex_sum_intensity = NA_real_, area_sum = NA_real_,
                            fragments = NA_character_, cosine_vs_standard = NA_real_)
    if (nrow(sel) < 3) { res[[paste(label, key, sep = "|")]] <- list(meta = meta0, trace = NULL, key = key, tg = tg, label = label, role = role); next }
    pk <- pp_raw_spectra(file, sel$scan)
    sel <- sel[as.character(sel$scan) %in% names(pk), ]
    sig <- vapply(seq_len(nrow(sel)), function(k) { p <- pk[[as.character(sel$scan[k])]]; sum(p$int[abs(p$mz - tg$mz) > 1.5 & p$mz > 100]) }, 0)
    sm <- stats::filter(sig, rep(1/3, 3), sides = 2); sm[is.na(sm)] <- sig[is.na(sm)]
    a0 <- which.max(as.numeric(sm))
    # fragment list: analyst list, else reference (standard) list, else top fragments of the apex scan
    fr_theo <- frag_user[[tg$analyte]]
    if (!is.null(fr_theo)) { fmz <- fr_theo$mz; flab <- ifelse(nzchar(fr_theo$label), fr_theo$label, sprintf("%.4f", fr_theo$mz)); theo <- TRUE
    } else if (!is.null(frag_ref[[key]])) { fmz <- frag_ref[[key]]$mz; flab <- sprintf("%.4f", fmz); theo <- FALSE
    } else { fmz <- pick_fragments(pk[[as.character(sel$scan[a0])]], tg$mz, settings$evidence_n_fragments); flab <- sprintf("%.4f", fmz); theo <- FALSE }
    if (!length(fmz)) { res[[paste(label, key, sep = "|")]] <- list(meta = meta0, trace = NULL, key = key, tg = tg, label = label, role = role); next }
    M <- t(vapply(seq_len(nrow(sel)), function(k) vapply(fmz, function(m) ion_int(pk[[as.character(sel$scan[k])]], m, ppm), 0), numeric(length(fmz))))
    if (length(fmz) == 1) M <- matrix(M, ncol = 1)
    tr <- data.frame(scan = sel$scan, rt = sel$rt, M); names(tr)[-(1:2)] <- paste0("f", seq_along(fmz)); tr$sum <- rowSums(M)
    a <- which.max(tr$sum)
    w <- peak_window(tr$rt, tr$sum, a, half_width = settings$evidence_rt_window_min)
    npt <- w[2] - w[1] + 1
    area <- if (npt > 1) sum(diff(tr$rt[w[1]:w[2]]) * (tr$sum[w[1]:w[2]][-1] + tr$sum[w[1]:w[2]][-npt]) / 2) else NA_real_
    apex_pk <- pk[[as.character(tr$scan[a])]]
    obs <- vapply(fmz, function(m) ion_obs(apex_pk, m, ppm), 0)
    fr <- data.frame(label = flab, mz = fmz, observed_mz = obs, ppm_error = if (theo) 1e6 * (obs - fmz) / fmz else NA_real_,
                     apex_intensity = as.numeric(M[a, ]))
    det <- tr$sum[a] > 0 && tr$sum[a] >= settings$evidence_detect_ratio * stats::median(tr$sum[tr$sum > 0]) && npt >= 3
    ref <- frag_ref[[key]]; cosv <- NA_real_
    if (!is.null(ref) && role != "standard" && length(ref$int) == length(fr$apex_intensity) && sum(fr$apex_intensity) > 0)
      cosv <- sum(ref$int * fr$apex_intensity) / (sqrt(sum(ref$int^2)) * sqrt(sum(fr$apex_intensity^2)))
    meta <- meta0; meta$detected <- det; meta$apex_scan <- tr$scan[a]; meta$apex_rt_min <- tr$rt[a]
    meta$fwhm_min <- fwhm_min(tr$rt, tr$sum, a); meta$points_across_peak <- as.integer(npt)
    meta$apex_sum_intensity <- tr$sum[a]; meta$area_sum <- area; meta$fragments <- paste(sprintf("%.4f", fmz), collapse = "; ")
    meta$cosine_vs_standard <- cosv
    if (!det) { meta$cosine_vs_standard <- NA_real_; meta$fwhm_min <- NA_real_; meta$points_across_peak <- NA_integer_; meta$area_sum <- NA_real_; w <- c(NA_integer_, NA_integer_) }
    res[[paste(label, key, sep = "|")]] <- list(meta = meta, trace = tr, frags = fr, peaks = apex_pk, window = if (anyNA(w)) c(NA_real_, NA_real_) else tr$rt[w], key = key, tg = tg,
                                               label = label, role = role, apex_rt = tr$rt[a], theo = theo)
  }
  res
}

## ---- figures ------------------------------------------------------------------------------------

#' @noRd
evidence_title <- function(r) {
  m <- r$meta
  list(title = paste0(m$analyte, "   |   ", m$label, " (", m$role, ")"),
       sub = if (is.null(r$trace)) paste0("precursor m/z ", format(m$precursor_mz, nsmall = 4), ": ", m$n_scans, " MS2 scans in this file")
             else if (m$detected) sprintf("precursor m/z %.4f%s   apex %.2f min (scan %s)   FWHM %.2f min   %d points across the peak", m$precursor_mz,
                          if (is.finite(m$charge)) paste0(" (z=", m$charge, ")") else "", m$apex_rt_min, m$apex_scan, m$fwhm_min, m$points_across_peak)
             else sprintf("precursor m/z %.4f   NOT DETECTED (largest summed signal %.0f at %.2f min, %d MS2 scans)", m$precursor_mz, m$apex_sum_intensity, m$apex_rt_min, m$n_scans))
}

# Gaussian smoothing of a trace (display only; detection, area and FWHM use the raw points). n is the window in points
# (7 by default); sigma = (n - 1) / 6, so the window edges sit at three standard deviations. Edges are renormalised.
#' @noRd
gauss_smooth <- function(y, n = 7) {
  n <- as.integer(n)
  if (!is.finite(n) || n < 3 || length(y) < 3) return(y)
  if (n %% 2 == 0) n <- n + 1L
  h <- (n - 1) / 2; k <- exp(-0.5 * ((-h:h) / ((n - 1) / 6))^2)
  vapply(seq_along(y), function(i) { j <- (i - h):(i + h); ok <- j >= 1 & j <= length(y); sum(y[j[ok]] * k[ok]) / sum(k[ok]) }, 0)
}

#' @noRd
plot_prm_trace <- function(r, settings) {
  tt <- evidence_title(r)
  if (is.null(r$trace)) return(ggplot() + theme_void() + labs(title = tt$title, subtitle = tt$sub))
  tr <- r$trace; fc <- setdiff(names(tr), c("scan", "rt", "sum"))
  ns <- settings$evidence_smooth_points %||% 7
  for (cn in c(fc, "sum")) tr[[cn]] <- gauss_smooth(tr[[cn]], ns)
  long <- tidyr::pivot_longer(tr, dplyr::all_of(fc), names_to = "frag", values_to = "int")
  long$frag <- factor(long$frag, levels = fc, labels = r$frags$label)
  xl <- c(max(min(tr$rt), r$apex_rt - settings$evidence_rt_window_min), min(max(tr$rt), r$apex_rt + settings$evidence_rt_window_min))
  ggplot() +
    (if (anyNA(r$window)) NULL else annotate("rect", xmin = r$window[1], xmax = r$window[2], ymin = -Inf, ymax = Inf, fill = "#FFF2CC", alpha = 0.7)) +
    geom_line(data = long, aes(rt, int, colour = frag), linewidth = 0.4) +
    geom_line(data = tr, aes(rt, sum), linewidth = 0.8, colour = "black") +
    geom_point(data = tr, aes(rt, sum), size = 1) +
    coord_cartesian(xlim = xl) +
    scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_colour_discrete(name = "fragment m/z") +
    labs(x = "Retention time (min)", y = paste0("Intensity (summed fragments in black", if (ns >= 3) paste0("; Gaussian smoothing, ", ns, " points") else "", ")"), title = tt$title, subtitle = tt$sub) +
    ggpubr::theme_pubr(base_size = 9) + theme(legend.position = "right", plot.title = element_text(size = 10), plot.subtitle = element_text(size = 7))
}

#' Apex MS2 spectrum, mirrored against the reference (standard) spectrum when one is given
#' @noRd
plot_ms2_spectrum <- function(r, ref = NULL, settings) {
  if (is.null(r$trace)) return(ggplot() + theme_void())
  p <- r$peaks; p$rel <- 100 * p$int / max(p$int)
  fr <- r$frags
  p$hit <- vapply(p$mz, function(m) any(abs(m - fr$mz) <= m * settings$evidence_ppm * 1e-6) | any(!is.na(fr$observed_mz) & abs(m - fr$observed_mz) < 1e-6), logical(1))
  lab <- p[p$hit, ]
  g <- ggplot() + geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_segment(data = p, aes(x = mz, xend = mz, y = 0, yend = rel, colour = hit), linewidth = 0.35) +
    geom_vline(xintercept = r$meta$precursor_mz, linetype = 2, colour = "grey50") +
    ggrepel::geom_text_repel(data = lab, aes(mz, rel, label = sprintf("%.4f", mz)), size = 2.6, colour = "firebrick", min.segment.length = 0, nudge_y = 6, seed = 1) +
    scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"), guide = "none") +
    labs(x = "m/z", y = if (is.null(ref)) "Relative intensity (%)" else "Relative intensity (%), standard below",
         title = sprintf("Apex MS2 spectrum, scan %s, %.2f min (base peak %s)", r$meta$apex_scan, r$meta$apex_rt_min,
                         formatC(max(r$peaks$int), format = "e", digits = 2)),
         subtitle = if (!is.null(ref) && is.finite(r$meta$cosine_vs_standard)) sprintf("Fragment-pattern cosine similarity to the standard: %.3f", r$meta$cosine_vs_standard) else NULL) +
    ggpubr::theme_pubr(base_size = 9) + theme(plot.title = element_text(size = 9), plot.subtitle = element_text(size = 8))
  if (!is.null(ref) && !is.null(ref$peaks) && nrow(ref$peaks)) {
    q <- ref$peaks; q$rel <- -100 * q$int / max(q$int)
    q$hit <- vapply(q$mz, function(m) any(abs(m - ref$mz) <= m * settings$evidence_ppm * 1e-6), logical(1))
    g <- g + geom_segment(data = q, aes(x = mz, xend = mz, y = 0, yend = rel, colour = hit), linewidth = 0.35, alpha = 0.8)
  }
  g
}

#' @noRd
evidence_page <- function(r, ref, settings) {
  ggpubr::ggarrange(plot_prm_trace(r, settings), plot_ms2_spectrum(r, ref, settings), ncol = 1, heights = c(1, 1.15))
}

## ---- driver -------------------------------------------------------------------------------------

#' Run the evidence module
#' @return list(table, results, pdf, sheet_plots, unassigned) or NULL when no raw files are given
#' Which mixture(s) each peptide belongs to, from the calibration standards of the export (Mix1_CAL n, Mix2_CAL n).
#' Peptides with identical masses are kept in different mixtures, so a raw file only needs the targets of its own mix.
#' @noRd
peptide_mixes <- function(raw_data) {
  if (is.null(raw_data) || !all(c("name", "analyte", "theo") %in% names(raw_data))) return(list())
  d <- raw_data[grepl("^mix[ _-]*[0-9]+", raw_data$name, ignore.case = TRUE) & is.finite(raw_data$theo) & raw_data$theo > 0, ]
  if (!nrow(d)) return(list())
  d$mix <- sub("^mix[ _-]*([0-9]+).*$", "\\1", d$name, ignore.case = TRUE)
  split(d$mix, ev_norm(d$analyte)) %>% lapply(unique)
}

#' Targets that belong to one raw file: the internal standard, and the peptides of the file's mixture.
#' The mixture comes from the file name (Mix1, Mix2), the evidence_map csv (column mix), or the precursors found in the file.
#' @noRd
targets_for_file <- function(file, mix, targets, pm, settings) {
  if (!length(pm)) return(list(targets = targets, mix = mix))
  tm <- lapply(ev_norm(targets$analyte), function(k) pm[[k]])
  if (is.na(mix) || !nzchar(mix)) {
    idx <- pp_raw_index(file); ms2 <- idx[grepl("ms2", tolower(paste(idx$ms_order, idx$scan_type))) & is.finite(idx$prec_mz), ]
    mixes <- sort(unique(unlist(pm)))
    sc <- vapply(mixes, function(m) sum(vapply(seq_len(nrow(targets)), function(i) !targets$is_istd[i] && m %in% tm[[i]] &&
              sum(abs(ms2$prec_mz - targets$mz[i]) <= settings$evidence_prec_tol_mz) >= 3, logical(1))), 0)
    mix <- if (length(sc) && max(sc) > 0 && sum(sc == max(sc)) == 1) mixes[which.max(sc)] else NA_character_
  }
  if (is.na(mix)) return(list(targets = targets, mix = NA_character_))
  keep <- targets$is_istd | vapply(tm, function(v) is.null(v) || mix %in% v, logical(1))
  list(targets = targets[keep, ], mix = mix)
}

#' @noRd
evidence_run <- function(raw_files, protocol, settings, out_dir, plot_dir, study = "", raw_data = NULL) {
  if (is.null(raw_files) || !length(raw_files)) return(NULL)
  ft <- evidence_files_table(raw_files, settings)
  targets <- evidence_targets(protocol, settings)
  frag_user <- evidence_fragments(settings, raw_data)
  if (length(frag_user)) { hit <- match(ev_norm(names(frag_user)), ev_norm(targets$analyte)); names(frag_user)[!is.na(hit)] <- targets$analyte[hit[!is.na(hit)]] }
  nfr <- sum(names(frag_user) %in% targets$analyte)
  pp_msg("PRM fragments: ", nfr, " of ", nrow(targets), " targets have fragment m/z values from the export (the others use the most intense fragments of the standard injection)")
  pp_msg("PRM evidence: ", nrow(ft), " raw files, ", nrow(targets), " targets (", paste0(ft$label, " [", ft$role, "]", collapse = ", "), ")")
  if (!nrow(targets)) stop("No PRM targets known. The protocol needs a molecular weight per peptide (Compound List for Quantitation), or give settings evidence_targets_file (analyte, precursor_mz, charge).")

  pm <- peptide_mixes(raw_data)
  frag_ref <- list(); results <- list(); unassigned <- list()
  for (i in seq_len(nrow(ft))) {
    tf <- targets_for_file(ft$file[i], ft$mix[i], targets, pm, settings); tsub <- tf$targets
    pp_msg("PRM: ", ft$label[i], " is ", if (is.na(tf$mix)) "not assigned to a mixture (all targets used)" else paste0("Mix", tf$mix, " (", nrow(tsub), " targets incl. the internal standard)"))
    res <- evidence_extract(ft$file[i], ft$role[i], ft$label[i], tsub, settings, frag_user, frag_ref)
    res <- lapply(res, function(r) { r$meta$mix <- if (is.na(tf$mix)) NA_character_ else paste0("Mix", tf$mix); r })
    # standard files define the reference fragments and spectra for the other files
    if (ft$role[i] == "standard") for (r in res) if (!is.null(r$trace) && r$meta$detected && is.null(frag_ref[[r$key]]))
      frag_ref[[r$key]] <- list(mz = r$frags$mz, int = r$frags$apex_intensity, peaks = r$peaks, label = r$label)
    results <- c(results, res)
    # precursors in this file that belong to no target
    idx <- pp_raw_index(ft$file[i]); ms2 <- idx[grepl("ms2", tolower(paste(idx$ms_order, idx$scan_type))) & is.finite(idx$prec_mz), ]
    known <- vapply(ms2$prec_mz, function(m) any(abs(m - tsub$mz) <= settings$evidence_prec_tol_mz), logical(1))
    if (any(!known)) unassigned[[i]] <- tibble::tibble(precursor_mz = round(ms2$prec_mz[!known], 3), file = ft$label[i]) %>% count(precursor_mz, file, name = "n_scans")
  }
  tab <- dplyr::bind_rows(lapply(results, `[[`, "meta"))
  un <- dplyr::bind_rows(unassigned)
  if (nrow(un)) {
    pep <- protocol$peptides
    sugg <- function(m) { if (!all(is.finite(pep$MW_Da))) return(""); best <- NULL
      for (k in seq_len(nrow(pep))) for (z in 2:8) { d <- abs((pep$MW_Da[k] + z * 1.00728) / z - m); if (is.null(best) || d < best$d) best <- list(d = d, s = sprintf("%s (z=%d, %.2f m/z from average MW)", pep$analyte[k], z, d)) }
      if (!is.null(best) && best$d < 3) best$s else "" }
    tmpl <- un %>% group_by(precursor_mz) %>% summarise(n_scans = sum(n_scans), files = paste(unique(file), collapse = "; "), .groups = "drop") %>%
      mutate(analyte = "", charge = NA_integer_, suggestion = vapply(precursor_mz, sugg, "")) %>% select(analyte, precursor_mz, charge, n_scans, files, suggestion)
    f_t <- file.path(out_dir, "evidence_targets_template.csv"); utils::write.csv(tmpl, f_t, row.names = FALSE)
    pp_msg(nrow(tmpl), " precursor m/z in the raw files belong to no known target; template written to ", basename(f_t))
  }
  miss <- setdiff(protocol$peptides$analyte, tab$analyte[tab$n_scans >= 3])
  if (length(miss)) pp_msg("No PRM scans found for: ", paste(miss, collapse = ", "))

  # PDF with one page per target and file
  f_pdf <- file.path(out_dir, paste0(if (nzchar(study)) paste0(study, "_") else "", "PRM_evidence.pdf"))
  grDevices::pdf(f_pdf, width = 8.5, height = 9, onefile = TRUE)
  for (r in results) { if (is.null(r$trace)) next
    ref <- if (r$role != "standard") frag_ref[[r$key]] else NULL
    print(evidence_page(r, ref, settings)) }
  grDevices::dev.off()

  # figures for the compound sheets: the non-standard file when it has the peak, else the first file that does
  sheet <- list()
  for (an in protocol$peptides$analyte) {
    cand <- Filter(function(r) identical(r$meta$analyte, an) && !is.null(r$trace), results)
    if (!length(cand)) next
    pri <- Filter(function(r) r$role != "standard" && r$meta$detected, cand)
    r <- if (length(pri)) pri[[1]] else cand[[1]]
    ref <- if (r$role != "standard") frag_ref[[r$key]] else NULL
    nm <- gsub("[^A-Za-z0-9]", "_", an)
    f1 <- file.path(plot_dir, paste0("prm_xic_", nm, ".png")); f2 <- file.path(plot_dir, paste0("prm_ms2_", nm, ".png"))
    save_png(plot_prm_trace(r, settings), f1, width = 8, height = 3.4); save_png(plot_ms2_spectrum(r, ref, settings), f2, width = 8, height = 3.6)
    sheet[[an]] <- list(xic = f1, ms2 = f2)
  }
  # one trace figure per target and file, for the appendix of the Word report (standards first within a peptide)
  rp <- list()
  for (r in results) { if (is.null(r$trace)) next
    f1 <- file.path(plot_dir, paste0("prm_trace_", gsub("[^A-Za-z0-9]", "_", paste(r$meta$analyte, r$meta$label)), ".png"))
    save_png(plot_prm_trace(r, settings), f1, width = 7.2, height = 2.7)
    f2 <- sub("prm_trace_", "prm_ms2_rep_", f1, fixed = TRUE)
    ref <- if (r$role != "standard") frag_ref[[r$key]] else NULL
    save_png(plot_ms2_spectrum(r, ref, settings), f2, width = 7.2, height = 3.0)
    rp[[length(rp) + 1]] <- tibble::tibble(analyte = r$meta$analyte, label = r$meta$label, role = r$meta$role, detected = r$meta$detected, file = f1, file_ms2 = f2)
  }
  report_plots <- dplyr::bind_rows(rp)
  if (nrow(report_plots)) report_plots <- report_plots %>% arrange(factor(analyte, levels = protocol$peptides$analyte), role != "standard", label)
  utils::write.csv(tab, file.path(out_dir, "PRM_evidence_table.csv"), row.names = FALSE)
  list(table = tab, results = results, pdf = f_pdf, sheet_plots = sheet, report_plots = report_plots, unassigned = un, files = ft)
}

## ---- diagnostics --------------------------------------------------------------------------------
#' Step-by-step check of one Thermo raw file with rawrr. Prints what each step returns so that a failure can be located.
#' Usage: evidence_diagnose("C:/data/file.raw")
#' @noRd
evidence_diagnose <- function(raw_file) {
  check_rawrr()
  cat("rawrr version: ", as.character(utils::packageVersion("rawrr")), "\n", sep = "")
  cat("file: ", raw_file, "   exists: ", file.exists(raw_file), "\n", sep = "")
  idx <- tryCatch(rawrr::readIndex(raw_file), error = function(e) { cat("readIndex failed: ", conditionMessage(e), "\n", sep = ""); NULL })
  if (is.null(idx)) return(invisible(NULL))
  cat("scans in index: ", nrow(idx), "\ncolumns: ", paste(names(idx), collapse = ", "), "\n\nfirst rows:\n", sep = ""); print(utils::head(idx, 8))
  if ("scanType" %in% names(idx)) { cat("\nscan types:\n"); print(utils::head(sort(table(idx$scanType), decreasing = TRUE), 6)) }
  p <- tryCatch(pp_raw_index(raw_file), error = function(e) { cat("pp_raw_index failed: ", conditionMessage(e), "\n", sep = ""); NULL })
  if (is.null(p)) return(invisible(list(index = idx)))
  ms2 <- p[grepl("ms2", tolower(paste(p$ms_order, p$scan_type))) & is.finite(p$prec_mz), ]
  cat("\nMS2 scans with a precursor: ", nrow(ms2), "\nmost frequent precursor m/z values:\n", sep = "")
  if (nrow(ms2)) print(utils::head(sort(table(round(ms2$prec_mz, 3)), decreasing = TRUE), 15))
  if (!nrow(ms2)) return(invisible(list(index = idx, parsed = p)))
  one <- ms2$scan[1]
  sp <- tryCatch(rawrr::readSpectrum(raw_file, scan = one), error = function(e) { cat("readSpectrum failed: ", conditionMessage(e), "\n", sep = ""); NULL })
  if (!is.null(sp)) { cat("\nreadSpectrum returned class: ", paste(class(sp), collapse = ", "), ", length ", length(sp), "\n", sep = "")
    s1 <- if (is.list(sp) && is.null(sp$mZ)) sp[[1]] else sp; cat("fields: ", paste(names(s1), collapse = ", "), "\n", sep = "") }
  pk <- tryCatch(pp_raw_spectra(raw_file, ms2$scan[seq_len(min(5, nrow(ms2)))]), error = function(e) { cat("pp_raw_spectra failed: ", conditionMessage(e), "\n", sep = ""); NULL })
  if (!is.null(pk)) cat("peak lists parsed: ", length(pk), ", peaks in the first: ", if (length(pk)) nrow(pk[[1]]) else 0, "\n", sep = "")
  invisible(list(index = idx, parsed = p, ms2 = ms2))
}
