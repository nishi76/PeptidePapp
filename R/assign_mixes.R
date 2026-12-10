# Pre-LC-MS pooling: calibrator mix assignment ------------------------------

#' Precursor m/z for a given charge
#'
#' @param mw Molecular weight (Da), as listed in the protocol.
#' @param z Charge state.
#' @return m/z of the [M + zH]z+ ion.
#' @export
precursor_mz <- function(mw, z = 4) {
  (mw + z * 1.007276) / z
}

#' Split peptides into two calibrator mixes by precursor m/z
#'
#' Peptides whose precursor m/z lie within `tol_mz` of each other conflict
#' and go to different mixes, so co-isolation in PRM cannot mix their
#' signals. Identical masses always conflict. Optional `shift_da` adds
#' conflicts for pairs that differ by a known mass shift (for example
#' 15.995 Da for Met oxidation), within `shift_tol_mz`.
#'
#' The conflict graph is two-coloured; if any group of conflicts needs a
#' third mix the function stops and names the peptides. Mix sizes are then
#' balanced, and among balanced splits the one with the widest m/z spacing
#' inside each mix is kept.
#'
#' @param peptides Data frame with `Peptide` and `MW` (and optionally `LSN`,
#'   `Lot`).
#' @param z Precursor charge. Default 4.
#' @param tol_mz Conflict window in m/z. Default 2 (8 Da at z = 4), which
#'   covers the isotope envelope of 4-5 kDa peptides and a typical PRM
#'   isolation window.
#' @param shift_da Mass shifts (Da) that also count as conflicts.
#' @param shift_tol_mz Tolerance for `shift_da` matches, in m/z.
#' @param pin Optional named vector forcing peptides into a mix, e.g.
#'   `c("GG-427" = 1)`.
#' @return A data frame, one row per peptide, sorted by mix then m/z, with
#'   `mz`, `Mix`, `Conflicts_with` and `Nearest_in_mix_dmz`. The attribute
#'   `conflict_pairs` holds the conflict edges.
#' @export
assign_mixes <- function(peptides, z = 4, tol_mz = 2, shift_da = numeric(0),
                         shift_tol_mz = 0.1, pin = NULL) {
  stopifnot(all(c("Peptide", "MW") %in% names(peptides)))
  p <- peptides
  p$Peptide <- clean_text(p$Peptide)
  p$mz <- precursor_mz(as.numeric(p$MW), z)
  p <- p[order(p$mz, p$Peptide), , drop = FALSE]
  rownames(p) <- NULL
  n <- nrow(p)
  if (n < 2) stop("Need at least two peptides.", call. = FALSE)

  # conflict edges ---------------------------------------------------------
  edges <- list()
  adj <- vector("list", n)
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    d <- abs(p$mz[i] - p$mz[j])
    why <- character()
    if (d <= tol_mz) why <- c(why, sprintf("dm/z %.3f", d))
    for (s in shift_da) {
      if (abs(d - s / z) <= shift_tol_mz) why <- c(why, sprintf("~%.3f Da shift", s))
    }
    if (length(why)) {
      adj[[i]] <- c(adj[[i]], j)
      adj[[j]] <- c(adj[[j]], i)
      edges[[length(edges) + 1]] <- data.frame(
        Peptide_1 = p$Peptide[i], Peptide_2 = p$Peptide[j],
        mz_1 = p$mz[i], mz_2 = p$mz[j], dmz = d,
        Reason = paste(why, collapse = "; "), stringsAsFactors = FALSE)
    }
  }
  edges <- if (length(edges)) do.call(rbind, edges) else
    data.frame(Peptide_1 = character(), Peptide_2 = character(), mz_1 = numeric(),
               mz_2 = numeric(), dmz = numeric(), Reason = character())

  # two-colour each connected component ------------------------------------
  colour <- rep(NA_integer_, n)
  comp <- rep(NA_integer_, n)
  k <- 0L
  for (s in seq_len(n)) {
    if (!is.na(colour[s])) next
    k <- k + 1L
    colour[s] <- 0L; comp[s] <- k
    queue <- s
    while (length(queue)) {
      u <- queue[1]; queue <- queue[-1]
      for (v in adj[[u]]) {
        if (is.na(colour[v])) {
          colour[v] <- 1L - colour[u]; comp[v] <- k; queue <- c(queue, v)
        } else if (colour[v] == colour[u]) {
          members <- p$Peptide[which(comp == k)]
          stop("These peptides cannot be split into two mixes without a ",
               "conflict (a third mix or a smaller tol_mz is needed): ",
               paste(members, collapse = ", "), call. = FALSE)
        }
      }
    }
  }

  # pins fix a component's orientation -------------------------------------
  ncomp <- k
  orient <- rep(NA_integer_, ncomp)  # 0: colour0 -> Mix1, 1: colour0 -> Mix2
  if (!is.null(pin)) {
    names(pin) <- clean_text(names(pin))
    bad <- setdiff(names(pin), p$Peptide)
    if (length(bad)) stop("Pinned peptide(s) not found: ", paste(bad, collapse = ", "),
                          call. = FALSE)
    for (nm in names(pin)) {
      i <- match(nm, p$Peptide)
      want <- as.integer(pin[[nm]])
      if (!want %in% 1:2) stop("pin values must be 1 or 2", call. = FALSE)
      o <- if ((colour[i] == 0L) == (want == 1L)) 0L else 1L
      if (!is.na(orient[comp[i]]) && orient[comp[i]] != o) {
        stop("Pins conflict for the group containing ", nm, call. = FALSE)
      }
      orient[comp[i]] <- o
    }
  }

  mix_of <- function(orient) {
    m <- integer(n)
    for (i in seq_len(n)) {
      m[i] <- if (xor(colour[i] == 1L, orient[comp[i]] == 1L)) 2L else 1L
    }
    m
  }

  # balance by dynamic programming over free components --------------------
  n0 <- tabulate(comp[colour == 0L], ncomp)
  n1 <- tabulate(comp[colour == 1L], ncomp)
  fixed <- !is.na(orient)
  base <- sum(ifelse(orient[fixed] == 0L, n0[fixed], n1[fixed]))
  free <- which(!fixed)
  reach <- list(setNames(list(integer(0)), as.character(base)))
  for (cmp in free) {
    prev <- reach[[length(reach)]]
    nxt <- list()
    for (key in names(prev)) {
      tot <- as.integer(key)
      for (o in 0:1) {
        t2 <- as.character(tot + if (o == 0L) n0[cmp] else n1[cmp])
        if (is.null(nxt[[t2]])) nxt[[t2]] <- c(prev[[key]], o)
      }
    }
    reach[[length(reach) + 1]] <- nxt
  }
  final <- reach[[length(reach)]]
  totals <- as.integer(names(final))
  best <- totals[which.min(abs(totals - n / 2))]
  orient[free] <- final[[as.character(best)]]
  target <- best

  # improve spacing inside mixes while keeping counts ----------------------
  spacing_key <- function(m) {
    g <- c()
    for (mx in 1:2) {
      v <- sort(p$mz[m == mx])
      if (length(v) > 1) g <- c(g, diff(v))
    }
    sort(g)
  }
  better <- function(a, b) {   # TRUE if gap vector a beats b
    for (i in seq_len(min(length(a), length(b)))) {
      if (a[i] > b[i] + 1e-9) return(TRUE)
      if (a[i] < b[i] - 1e-9) return(FALSE)
    }
    FALSE
  }
  delta <- function(cc, o) {     # change in Mix1 count when flipping c
    now <- if (o == 0L) n0[cc] else n1[cc]
    new <- if (o == 0L) n1[cc] else n0[cc]
    new - now
  }
  improved <- TRUE
  iter <- 0
  while (improved && iter < 200 && length(free)) {
    improved <- FALSE
    iter <- iter + 1
    cur <- spacing_key(mix_of(orient))
    cand <- list()
    for (a in free) {
      if (delta(a, orient[a]) == 0) cand[[length(cand) + 1]] <- a
      for (b in free) if (b > a &&
                          delta(a, orient[a]) + delta(b, orient[b]) == 0) {
        cand[[length(cand) + 1]] <- c(a, b)
      }
    }
    for (cc in cand) {
      o2 <- orient
      o2[cc] <- 1L - o2[cc]
      m2 <- mix_of(o2)
      if (sum(m2 == 1L) != target) next
      key <- spacing_key(m2)
      if (better(key, cur)) { orient <- o2; cur <- key; improved <- TRUE }
    }
  }

  p$Mix <- mix_of(orient)
  p$Conflicts_with <- vapply(seq_len(n), function(i) {
    if (!length(adj[[i]])) return("")
    paste(sprintf("%s (Mix%d, dm/z %.3f)", p$Peptide[adj[[i]]], p$Mix[adj[[i]]],
                  abs(p$mz[adj[[i]]] - p$mz[i])), collapse = "; ")
  }, character(1))
  p$Nearest_in_mix_dmz <- vapply(seq_len(n), function(i) {
    o <- p$mz[p$Mix == p$Mix[i] & seq_len(n) != i]
    if (!length(o)) NA_real_ else min(abs(o - p$mz[i]))
  }, numeric(1))
  bad <- p$Nearest_in_mix_dmz <= tol_mz
  if (any(bad, na.rm = TRUE)) {
    stop("Internal check failed: conflict left inside a mix.", call. = FALSE)
  }
  p <- p[order(p$Mix, p$mz), , drop = FALSE]
  rownames(p) <- NULL
  attr(p, "conflict_pairs") <- edges
  attr(p, "settings") <- list(z = z, tol_mz = tol_mz, shift_da = shift_da,
                              shift_tol_mz = shift_tol_mz, pin = pin)
  p
}
