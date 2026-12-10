# Equation under test: expected = -0.191 + 0.812 * ln(baseline + 1) + 0.00638 * age

test_that("EXP-01: baseline 0 and age 0 give the intercept", {
  input_data <- data.frame(auc_mean = 0, age_years = 0)
  expect_equal(calc_AUC_expected_QR(input_data), -0.191)
})

test_that("EXP-02: hand-calculated value", {
  # ln(baseline + 1) = 1, so expected = -0.191 + 0.812 + 0.0638 = 0.6848
  input_data <- data.frame(auc_mean = exp(1) - 1, age_years = 10)
  expect_equal(calc_AUC_expected_QR(input_data), 0.6848)
})

test_that("EXP-03: non-default column names", {
  input_data <- data.frame(baseline_auc = exp(1) - 1, age_at_visit = 10)
  expected_value <- calc_AUC_expected_QR(
    input_data, cpeptide_baseline_colname = "baseline_auc", age_colname = "age_at_visit")
  expect_equal(expected_value, 0.6848)
})

test_that("EXP-04: only the 12 month timepoint is supported", {
  input_data <- data.frame(auc_mean = 1, age_years = 10)
  expect_error(calc_AUC_expected_QR(input_data, timepoint = 24), regexp = "Only timepoint = 12")
})

test_that("EXP-05: invalid input is an error", {
  # missing age column
  expect_error(calc_AUC_expected_QR(data.frame(auc_mean = 1)))
  # age stored as text
  expect_error(calc_AUC_expected_QR(data.frame(auc_mean = 1, age_years = "10")))
  # not a data frame
  expect_error(calc_AUC_expected_QR(list(auc_mean = 1, age_years = 10)))
})

test_that("EXP-06: NA baseline gives NA for that subject only", {
  input_data <- data.frame(auc_mean = c(NA, exp(1) - 1), age_years = c(10, 10))
  expect_equal(calc_AUC_expected_QR(input_data), c(NA, 0.6848))
})
