test_that("NCA of a one-compartment extravascular profile", {
  t <- c(0.5, 1, 2, 4, 8, 12, 24); k <- 0.2; ka <- 1.5
  cc <- 100 * (exp(-k * t) - exp(-ka * t))
  r <- tk_nca_one(t, cc, rep(FALSE, length(t)), dose = 1, route = "Subcutaneous", dose_units = "mg/kg", min_r2 = 0.8)
  expect_equal(r$Tmax, 2)
  expect_equal(r$t_half, log(2) / k, tolerance = 0.02)
  expect_true(r$AUCinf > r$AUClast)
  expect_true(is.finite(r$CL))
})

test_that("sample and calibrator names are parsed, DIL tag and override applied", {
  raw <- tibble::tibble(inj_no = 1:6, name = c("CAL1-A", "CAL2-A", "1501_4h", "2501_1h DIL50", "3502_12h", "Blank"), theo = c(1, 2, NA, NA, NA, NA),
                        area = 1, istd_area = 1, analyte = "X")
  p <- tk_parse_injections(raw, c("3502" = 50))
  expect_equal(nrow(p$std), 2); expect_equal(nrow(p$samples), 3)
  expect_equal(p$samples$dil, c(1, 50, 50)); expect_equal(p$samples$hour, c(4, 1, 12))
  expect_true(is.na(p$samples$dil_tag[1]))
})
