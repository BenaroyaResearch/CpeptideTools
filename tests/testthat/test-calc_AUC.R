test_that("AUC-01: wide format with defaults gives the hand-calculated 2-hour AUC", {
  expect_equal(calc_AUC(make_mmtt_wide()), auc_2_hour_expected)
})

test_that("AUC-02: 4-hour timeframe includes the 180 and 240 minute draws", {
  expect_equal(calc_AUC(make_mmtt_wide(), auc_timeframe = "4-hour"), auc_4_hour_expected)
})

test_that("AUC-03: 4-hour AUC is NA for a visit that only has 2 hours of data", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[1, c("pep180", "pep240")] <- NA
  expect_equal(calc_AUC(mmtt_wide, auc_timeframe = "4-hour"), c(NA, 457.5))
})

test_that("AUC-04: tibble input gives the same plain numeric vector", {
  auc_values <- calc_AUC(dplyr::as_tibble(make_mmtt_wide()))
  expect_equal(auc_values, auc_2_hour_expected)
  expect_type(auc_values, "double")
  expect_null(dim(auc_values))
})

test_that("AUC-05: long format gives the same result as wide format", {
  expect_equal(calc_AUC(make_mmtt_long(), input_format = "long"), auc_2_hour_expected)
})

test_that("AUC-06: long format works with non-default column names", {
  mmtt_long <- make_mmtt_long(pep_colname = "conc", timepoint_colname = "minute")
  auc_values <- calc_AUC(
    mmtt_long, input_format = "long", pep_colname = "conc", timepoint_colname = "minute")
  expect_equal(auc_values, auc_2_hour_expected)
})

test_that("AUC-07: initial_timepoint = 'average' averages the pre-meal and 0 minute draws", {
  # visit 2: the 0 minute value becomes mean(1, 3) = 2, so the first trapezoid is 30, not 37.5
  expect_equal(calc_AUC(make_mmtt_wide(), initial_timepoint = "average"), c(345, 330))
})

test_that("AUC-08 [known defect D5]: 'average' without a pre-meal column gives an informative error", {
  mmtt_wide_no_pre_meal <- make_mmtt_wide()
  mmtt_wide_no_pre_meal$pep_10 <- NULL
  expect_error(
    calc_AUC(mmtt_wide_no_pre_meal, initial_timepoint = "average"),
    regexp = "timepoint", ignore.case = TRUE)
})

test_that("AUC-09: unrecognized initial_timepoint is an error", {
  expect_error(calc_AUC(make_mmtt_wide(), initial_timepoint = "mean"), regexp = "not recognized")
})

test_that("AUC-10: treat_missing = 'drop' returns NA for a visit with a missing draw", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  expect_equal(calc_AUC(mmtt_wide), c(NA, 337.5))
})

test_that("AUC-11 [known defect D1]: 'weighted_average' draws a straight line across unequally spaced neighbors", {
  # visit 1 with the 30 minute draw missing: a straight line from 15 (value 2) to 60 (value 4)
  # gives (2 + 4) / 2 * 45 = 135, so the AUC is 22.5 + 135 + 105 + 75 = 337.5
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  expect_equal(calc_AUC(mmtt_wide, treat_missing = "weighted_average"), c(337.5, 337.5))
})

test_that("AUC-12: 'weighted_average' draws a straight line across equally spaced neighbors", {
  # visit 2 with the 15 minute draw missing: a straight line from 0 (value 3) to 30 (value 4)
  # gives (3 + 4) / 2 * 30 = 105 in place of 37.5 + 45 = 82.5, so the AUC is 337.5 + 22.5 = 360
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep15[2] <- NA
  expect_equal(calc_AUC(mmtt_wide, treat_missing = "weighted_average"), c(345, 360))
})

test_that("AUC-13: 'weighted_average' cannot fill the first or last timepoint", {
  mmtt_wide_first_missing <- make_mmtt_wide()
  mmtt_wide_first_missing$pep0[1] <- NA
  expect_equal(calc_AUC(mmtt_wide_first_missing, treat_missing = "weighted_average"), c(NA, 337.5))

  mmtt_wide_last_missing <- make_mmtt_wide()
  mmtt_wide_last_missing$pep120[1] <- NA
  expect_equal(calc_AUC(mmtt_wide_last_missing, treat_missing = "weighted_average"), c(NA, 337.5))
})

test_that("AUC-14: 'weighted_average' cannot fill two consecutive missing timepoints", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[1, c("pep30", "pep60")] <- NA
  expect_equal(calc_AUC(mmtt_wide, treat_missing = "weighted_average"), c(NA, 337.5))
})

test_that("AUC-15 [known defect D2]: unrecognized auc_timeframe is an error", {
  expect_error(calc_AUC(make_mmtt_wide(), auc_timeframe = "2hr"))
})

test_that("AUC-16 [known defect D3]: columns that merely end in the prefix are ignored", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$othercpep60 <- 100
  expect_equal(calc_AUC(mmtt_wide), auc_2_hour_expected)
})

test_that("AUC-17 [known defect D4]: underscore-separated column names never silently return nothing", {
  # Acceptable outcomes: the correct AUC, or an error. Not acceptable: numeric(0).
  # If "pep_15" is meant to be read as minus 15, this should become an error.
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep_10 <- NULL
  colnames(mmtt_wide) <- c("id", paste0("pep_", c(0, 15, 30, 60, 90, 120, 180, 240)))

  auc_values <- tryCatch(calc_AUC(mmtt_wide), error = function(e) "error")
  if (identical(auc_values, "error")) {
    succeed()
  } else {
    expect_equal(auc_values, auc_2_hour_expected)
  }
})

test_that("AUC-18: column order does not matter", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide_shuffled <- mmtt_wide[, rev(colnames(mmtt_wide))]
  expect_equal(calc_AUC(mmtt_wide_shuffled), auc_2_hour_expected)
})

test_that("AUC-19: AUC scales linearly with the values", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide_tripled <- mmtt_wide
  timepoint_columns <- setdiff(colnames(mmtt_wide), "id")
  mmtt_wide_tripled[, timepoint_columns] <- mmtt_wide[, timepoint_columns] * 3
  expect_equal(calc_AUC(mmtt_wide_tripled), 3 * auc_2_hour_expected)
})

test_that("AUC-20: a constant curve has AUC equal to value times duration", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[, setdiff(colnames(mmtt_wide), "id")] <- 2.5
  expect_equal(calc_AUC(mmtt_wide), rep(120 * 2.5, 2))
  expect_equal(calc_AUC(mmtt_wide, auc_timeframe = "4-hour"), rep(240 * 2.5, 2))
})

test_that("AUC-21: a single-row input returns a single value", {
  expect_equal(calc_AUC(make_mmtt_wide()[1, ]), 345)
})

test_that("AUC-22: unrecognized input_format is an error", {
  expect_error(calc_AUC(make_mmtt_wide(), input_format = "tall"))
})
