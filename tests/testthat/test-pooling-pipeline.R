# Pooled injections in the analysis: plan reading, mapping back to wells, no double dilution

bench <- data.frame(Pool = c("Pool_1_A", "Pool_1_A", "Pool_1_E"), Mix = "Mix1", Compartment = c("Apical", "Apical", "Basal"),
                    Source_plate = "Plate 1", Well = c("A1", "A3", "E1"), Peptide = c("PEP1", "PEP2", "PEP1"),
                    LSN = c("111", "222", "111"), Predilution_factor = c(100, 100, 1), Pooling_factor = 9,
                    Calibrator_dilution = 9, stringsAsFactors = FALSE)

test_that("read_pool_plan converts wells and computes the back-calculation factor", {
  pp <- read_pool_plan(bench)
  expect_equal(pp$well, c("1A", "3A", "1E"))
  expect_equal(pp$side, c("APICAL", "APICAL", "BASAL"))
  expect_equal(pp$factor, c(100, 100, 1))
  b2 <- bench; b2$Back_calc_factor <- c(50, 50, 2)
  expect_equal(read_pool_plan(b2)$factor, c(50, 50, 2))
  expect_null(read_pool_plan(NULL)); expect_null(read_pool_plan(""))
  expect_error(read_pool_plan(rbind(bench, bench[1, ])), "twice in one pool")
})

proto <- list(
  peptides = tibble::tibble(group = 1:2, analyte = c("PEP1", "PEP2"), lsn = c("111", "222"), n_expected = 2L),
  manifest = tibble::tibble(custom_id = c("1_111_0.33_Plate 1_1A", "2_222_0.33_Plate 1_3A", "1_111_0.33_Plate 1_1E"),
                            lsn = c("111", "222", "111"), plate = 1L, well = c("1A", "3A", "1E"), group = c(1L, 2L, 1L), dose_uM = 30),
  platemap = tibble::tibble(plate = 1L, well = c("1A", "3A", "1E"), row = c("A", "A", "E"), col = c(1L, 3L, 1L),
                            label = "", pm_analyte = c("PEP1", "PEP2", "PEP1"), pm_side = c("APICAL", "APICAL", "BASAL")))
raw <- tibble::tibble(inj_no = rep(1:3, each = 2), name = rep(c("Mix1_CAL1", "Pool_1_A", "Pool_1_E"), each = 2),
                      type = rep(c("Calibration Standard", "Unknown", "Unknown"), each = 2), level = rep(c(1, NA, NA), each = 2),
                      analyte = rep(c("PEP1", "PEP2"), 3), rt = 3, area = c(100, 100, 2400, 2600, 300, 5), amount = NA,
                      theo = c(2, 2, NA, NA, NA, NA), istd_area = 1e6, raw_comment = NA, quant_ion = NA, vial = NA, inj_vol = NA, units = "nM")
st <- list(dil_apical = 100, dil_basal = 1, plate_side = c("1" = "APICAL"), theo_source = "export", empty_istd_frac = 0.05,
           std_levels_nM = c(2, 4))

test_that("pooled injections map to source wells and take the plan factor once", {
  st$pool_plan_tbl <- read_pool_plan(bench)
  m <- map_injections(raw, proto, st)$dat
  a <- m[m$name == "Pool_1_A", ]
  expect_true(all(a$cls == "SAMPLE"))
  expect_equal(a$well[a$analyte == "PEP2"], "3A")
  expect_equal(a$owner, c("PEP1", "PEP2"))
  expect_equal(a$dil, c(100, 100))                     # 100 x 9 / 9, not 100 x 100
  e <- m[m$name == "Pool_1_E", ]
  expect_equal(e$dil[e$analyte == "PEP1"], 1)
  expect_true(e$pool_other[e$analyte == "PEP2"])       # PEP2 is not in Pool_1_E: crosstalk row
  expect_equal(e$owner[e$analyte == "PEP2"], "Pool_1_E (pool)")
  pl <- pooling_summary(m, st$pool_plan_tbl)
  expect_true(pl$used); expect_equal(pl$factor_apical, 100); expect_equal(pl$factor_basal, 1)
  expect_length(pooling_text(pl), 5)
})

test_that("without a plan nothing changes", {
  m <- map_injections(raw, proto, st)$dat
  expect_true(all(is.na(m$pool)))
  expect_false(pooling_summary(m, NULL)$used)
  expect_length(pooling_text(list(used = FALSE)), 0)
})
