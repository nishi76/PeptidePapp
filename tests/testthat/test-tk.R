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

test_that("replicate standards are averaged per level and a high replicate CV fails the curve", {
  settings <- list(model = "linear", weight_pow = 2, weight_var = "x", tol_std = 0.35, tol_lloq = 0.35, tol_cv = 0.35, min_levels = 3, min_frac = 0.75, thin_levels = 6, auto_drop = TRUE, cv_action = "flag")
  lev <- c(10, 50, 100, 500, 1000, 5000)
  std <- rbind(data.frame(analyte = "X", set = "A", nominal = lev, response = 2 * lev + 5, inj_no = 1:6, area = 2 * lev + 5, name = "a"),
               data.frame(analyte = "X", set = "B", nominal = lev, response = 1 * lev + 5, inj_no = 7:12, area = 1 * lev + 5, name = "b"))
  sm <- data.frame(inj_no = 20, name = "1501_1h", subject = "1501", hour = 1, dil = 1, area = 1.5 * 200 + 5, response = 1.5 * 200 + 5, analyte = "X")
  q <- tk_quantify(std, sm, settings, "average", 0)
  expect_equal(nrow(q$levels), 6)
  expect_equal(q$levels$response[1], 1.5 * 10 + 5)
  expect_equal(q$samples$conc, 200, tolerance = 0.05)
  expect_false(q$curves[[1]]$ok)            # A and B differ by a factor of two, replicate CV about 47%
})
