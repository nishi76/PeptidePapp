# Tests for pre-LC-MS pooling: mix assignment, pool plan, back-population.

mock_peptides <- function() {
  data.frame(
    Peptide = c("P1", "P2", "P3", "P4", "P5", "P6"),
    LSN     = c("101", "102", "103", "104", "105", "106"),
    MW      = c(4700, 4700, 4900, 4904, 5100, 5300),
    stringsAsFactors = FALSE)
}

mock_layout <- function(peps) {
  rows <- LETTERS[1:8]
  lay <- expand.grid(Row = rows, i = seq_len(nrow(peps)), stringsAsFactors = FALSE)
  data.frame(
    Subject = sprintf("S%03d", seq_len(nrow(lay))),
    PlateID = "1", Well = paste0(lay$i, lay$Row), Row = lay$Row, Col = lay$i,
    Peptide = peps$Peptide[lay$i], LSN = peps$LSN[lay$i],
    Compartment = ifelse(lay$Row %in% LETTERS[1:4], "Apical", "Basal"),
    stringsAsFactors = FALSE)
}

test_that("precursor m/z uses the proton mass", {
  expect_equal(precursor_mz(4000, 4), (4000 + 4 * 1.007276) / 4)
})

test_that("well labels parse in both orders", {
  w <- parse_well(c("1A", "12H", "B3"))
  expect_equal(w$Row, c("A", "H", "B"))
  expect_equal(w$Col, c(1L, 12L, 3L))
  expect_error(parse_well("Z99"))
})

test_that("clean_text strips zero-width and non-breaking spaces", {
  x <- c(paste0("TG-3169", intToUtf8(0x200B)), paste0(intToUtf8(0xA0), "AMY"))
  expect_equal(clean_text(x), c("TG-3169", "AMY"))
  expect_equal(pool_clean_id(c("5894694", "4086940.0")), c("5894694", "4086940"))
})

test_that("identical and close masses land in different mixes", {
  m <- assign_mixes(mock_peptides(), tol_mz = 2)
  mix <- setNames(m$Mix, m$Peptide)
  expect_false(mix["P1"] == mix["P2"])   # identical MW
  expect_false(mix[["P3"]] == mix[["P4"]])  # 1 m/z apart
  expect_equal(as.vector(table(m$Mix)), c(3, 3))
  expect_true(all(m$Nearest_in_mix_dmz > 2, na.rm = TRUE))
})

test_that("a conflict needing a third mix stops with the peptide names", {
  p <- data.frame(Peptide = c("X", "Y", "Z"), MW = c(5000, 5000, 5000))
  expect_error(assign_mixes(p), "X, Y, Z")
})

test_that("mass-shift conflicts are honoured", {
  p <- data.frame(Peptide = c("A", "Aox", "B", "C"),
                  MW = c(4700, 4715.995, 5200, 5600))
  m <- assign_mixes(p, shift_da = 15.995)
  mix <- setNames(m$Mix, m$Peptide)
  expect_false(mix[["A"]] == mix[["Aox"]])
})

test_that("pins force a peptide into a mix", {
  m <- assign_mixes(mock_peptides(), pin = c(P5 = 2))
  expect_equal(m$Mix[m$Peptide == "P5"], 2L)
})

test_that("pools are named by mix and row and hold one well per peptide", {
  peps <- mock_peptides()
  m <- assign_mixes(peps)
  plan <- plan_pools(mock_layout(peps), m, vol_uL = c(Apical = 10, Basal = 20),
                     extract_uL = 20)
  expect_setequal(unique(plan$bench$Pool),
                  c(paste0("Pool_1_", LETTERS[1:8]), paste0("Pool_2_", LETTERS[1:8])))
  expect_true(all(table(plan$bench$Pool) == 3))
  expect_true(all(plan$bench$Pooling_factor == 3))
  a <- plan$bench[plan$bench$Pool == "Pool_1_A", ]
  expect_equal(unique(a$Compartment), "Apical")
  expect_equal(unique(a$Pool_total_uL), 30)
  e <- plan$bench[plan$bench$Pool == "Pool_1_E", ]
  expect_equal(unique(e$Compartment), "Basal")
  expect_equal(unique(e$Pool_total_uL), 60)
})

test_that("diluent changes the pooling factor", {
  peps <- mock_peptides()
  plan <- plan_pools(mock_layout(peps), assign_mixes(peps),
                     vol_uL = c(Apical = 10, Basal = 10), diluent_uL = 30)
  # 3 x 10 + 30 = 60 uL pools, so the 50 uL extraction fits
  expect_true(all(plan$bench$Pooling_factor == 6))
})

test_that("duplicate peptide in one pool is refused", {
  peps <- mock_peptides()
  lay <- mock_layout(peps)
  lay$Peptide[lay$Peptide == "P6" & lay$Row == "A"] <- "P5"
  expect_error(plan_pools(lay, assign_mixes(peps), extract_uL = 20), "same peptide")
})

test_that("back-population recovers well concentrations and flags crosstalk", {
  peps <- mock_peptides()
  lay <- mock_layout(peps)
  plan <- plan_pools(lay, assign_mixes(peps), extract_uL = 20)
  set.seed(1)
  truth <- setNames(round(runif(nrow(lay), 5, 500), 2), lay$Subject)
  b <- plan$bench
  res <- data.frame(Pool = b$Pool, Peptide = b$LSN,          # keyed by LSN
                    Conc_nM = truth[b$Subject] / b$Total_dilution_factor)
  # one BLQ value and one unexpected peptide
  res$Conc_nM[1] <- 0.1
  other <- setdiff(peps$Peptide, b$Peptide[b$Pool == "Pool_1_A"])[1]
  res <- rbind(res, data.frame(Pool = "Pool_1_A", Peptide = other, Conc_nM = 2))
  bf <- backfill_pool_results(plan, res, lloq_nM = 0.5)
  w <- bf$wells
  ok <- w$Flag == ""
  expect_equal(w$Well_conc_nM[ok], unname(truth[w$Subject[ok]]),
               tolerance = 1e-3)
  expect_equal(w$Flag[1], "BLQ")
  expect_match(w$Comment[1], "well-equivalent LLOQ 150 nM")   # 0.5 x 3 x 100 (apical)
  expect_equal(nrow(bf$crosstalk), 1)
  expect_equal(bf$crosstalk$Peptide, other)
})

test_that("wide results and missing values are handled", {
  peps <- mock_peptides()
  plan <- plan_pools(mock_layout(peps), assign_mixes(peps), extract_uL = 20,
                     predilution = c(Apical = 1, Basal = 1))
  long <- pool_results_template(plan)
  long$Conc_nM <- 10
  wide <- reshape(long[, c("Pool", "Peptide", "Conc_nM")], idvar = "Pool",
                  timevar = "Peptide", direction = "wide")
  names(wide) <- sub("^Conc_nM\\.", "", names(wide))
  wide[1, 2] <- "ND"
  bf <- backfill_pool_results(plan, wide)
  expect_true(any(bf$wells$Flag == "ND"))
  expect_true(all(bf$wells$Well_conc_nM[bf$wells$Flag == ""] == 30))
  expect_equal(nrow(bf$crosstalk), 0)   # NA cells in wide form are not crosstalk
})

test_that("apical pre-dilution enters the total dilution factor", {
  peps <- mock_peptides()
  plan <- plan_pools(mock_layout(peps), assign_mixes(peps), extract_uL = 20)
  b <- plan$bench
  expect_true(all(b$Total_dilution_factor[b$Compartment == "Apical"] == 300))
  expect_true(all(b$Total_dilution_factor[b$Compartment == "Basal"] == 3))
  expect_true(all(b$Sample_to_pool[b$Compartment == "Apical"] == "100x diluted"))
  res <- pool_results_template(plan)
  res$Conc_nM <- 1
  bf <- backfill_pool_results(plan, res)
  expect_true(all(bf$wells$Well_conc_nM[bf$wells$Compartment == "Apical"] == 300))
  bf2 <- backfill_pool_results(plan, res, include_predilution = FALSE)
  expect_true(all(bf2$wells$Well_conc_nM == 3))
})

test_that("pools smaller than the extraction volume are refused", {
  peps <- mock_peptides()
  expect_error(plan_pools(mock_layout(peps), assign_mixes(peps), extract_uL = 50),
               "extraction volume")
})

test_that("whole-pool extraction and matched calibrator dilution", {
  peps <- mock_peptides()
  plan <- plan_pools(mock_layout(peps), assign_mixes(peps),
                     vol_uL = c(Apical = 50, Basal = 50), n_loads = 2,
                     calibrator_dilution = 3)
  b <- plan$bench
  expect_true(all(b$Extract_uL == 150))
  expect_true(all(plan$summary$SPE_load == "2 x 75 uL"))
  expect_true(all(b$Back_calc_factor[b$Compartment == "Apical"] == 100))
  expect_true(all(b$Back_calc_factor[b$Compartment == "Basal"] == 1))
  res <- pool_results_template(plan); res$Conc_nM <- 2
  bf <- backfill_pool_results(plan, res)
  expect_true(all(bf$wells$Well_conc_nM[bf$wells$Compartment == "Basal"] == 2))
  expect_true(all(bf$wells$Well_conc_nM[bf$wells$Compartment == "Apical"] == 200))
})

test_that("the workbook has a plate map with every pooled well coloured by mix", {
  peps <- mock_peptides()
  plan <- plan_pools(mock_layout(peps), assign_mixes(peps), extract_uL = 20)
  f <- tempfile(fileext = ".xlsx")
  write_pool_worksheet(plan, f)
  sh <- readxl::excel_sheets(f)
  expect_true("Plate_Map" %in% sh)
  expect_equal(which(sh == "Plate_Map"), which(sh == "Pool_Summary") + 1)
  pm <- suppressMessages(readxl::read_excel(f, "Plate_Map", col_names = FALSE, col_types = "text"))
  cells <- unlist(pm)
  expect_equal(sum(grepl("^Pool_", cells) & grepl("\n", cells)), nrow(plan$bench))
  expect_true(read_pool_plan(f)$factor[1] > 0)                # bench sheet still read back
})
