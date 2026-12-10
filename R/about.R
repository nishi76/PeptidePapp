# Author credit, disclosure and citation text. One place, used by the console banner,
# peptidepapp_about() and the docs.

#' @noRd
.pp_version <- function() {
  v <- tryCatch(as.character(utils::packageVersion("PeptidePapp")), error = function(e) NA_character_)
  if (is.na(v)) "1.0.0" else v
}

#' Credit, disclosure and citation for PeptidePapp
#'
#' Prints the author, the independent-project disclosure, the research-use statement,
#' the license and the citation. \code{quiet = TRUE} returns the text without printing.
#' @param quiet return the lines invisibly instead of printing them
#' @return the text lines, invisibly
#' @export
peptidepapp_about <- function(quiet = FALSE) {
  x <- c(
    paste0("PeptidePapp ", .pp_version(), "  |  peptide permeability (Papp) from LC-MS/MS peak areas"),
    "",
    "Author       Nishikant Wase, PhD (ORCID 0000-0002-8955-3300)",
    "             Research Scientist, Thermo Fisher Scientific",
    "",
    "Disclosure   PeptidePapp is an independent personal project of the author. It is not a",
    "             Thermo Fisher Scientific product, and it was not supplied, reviewed, endorsed",
    "             or approved by Thermo Fisher Scientific or any other company.",
    "Use          Research use only. Verify results under your own validated procedures before",
    "             they support any regulated decision.",
    "License      MIT, Copyright (c) 2026 Nishikant Wase",
    "Cite         Wase N (2026). PeptidePapp: Peptide Permeability (Papp) Data Analysis from",
    paste0("             LC-MS/MS Peak Areas. R package version ", .pp_version(), ".")
  )
  if (!quiet) cat(x, sep = "\n")
  invisible(x)
}

# short banner for the console
#' @noRd
pp_banner <- function() {
  cat("\n================================================================================\n",
      " PeptidePapp ", .pp_version(), " : peptide permeability (Papp) analysis\n",
      " Author: Nishikant Wase, PhD. Independent personal project, research use only.\n",
      " Not a Thermo Fisher Scientific product. peptidepapp_about() prints the full notice.\n",
      "================================================================================\n\n", sep = "")
}
