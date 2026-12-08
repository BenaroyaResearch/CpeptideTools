# Equation under test:
# QR = ln(timepoint + 1) - (-0.191 + 0.812 * ln(baseline + 1) + 0.00638 * age)

make_calc_qr_input <- function() {
  data.frame(
    auc_mean_baseline = c(exp(1) - 1, 0.5, 1.2),
    auc_mean          = c(exp(1) - 1, 0.4, 0.3),
    age_years         = c(10, 8, 25)
  )
}

test_that("QR-01: hand-calculated value", {
  # subject 1: ln(timepoint + 1) = 1, expected = 0.6848, so QR = 0.3152
  expect_equal(calc_QR(make_calc_qr_input())[1], 0.3152)
})

test_that("QR-02: QR is the observed log AUC minus the expected value", {
  input_data <- make_calc_qr_input()
  expected_under_model <- calc_AUC_expected_QR(
    input_data, cpeptide_baseline_colname = "auc_mean_baseline")
  expect_equal(calc_QR(input_data), log(input_data$auc_mean + 1) - expected_under_model)
})

test_that("QR-03: a higher AUC at the timepoint gives a higher QR", {
  input_data <- make_calc_qr_input()
  input_data_higher <- input_data
  input_data_higher$auc_mean <- input_data$auc_mean + 0.1
  expect_true(all(calc_QR(input_data_higher) > calc_QR(input_data)))
})

test_that("QR-04: non-default column names", {
  input_data <- make_calc_qr_input()
  renamed_data <- setNames(input_data, c("auc_start", "auc_end", "age"))
  qr_values <- calc_QR(
    renamed_data,
    cpeptide_baseline_colname = "auc_start",
    cpeptide_timepoint_colname = "auc_end",
    age_colname = "age")
  expect_equal(qr_values, calc_QR(input_data))
})

test_that("QR-05: invalid input is an error", {
  input_data <- make_calc_qr_input()
  expect_error(calc_QR(input_data[, c("auc_mean_baseline", "age_years")]))
  expect_error(calc_QR(input_data, timepoint = 6), regexp = "Only timepoint = 12")
})

test_that("QR-06 [known defect D15]: columns can be given by number, as documented", {
  # If the decision is to change the documentation to "character" only, delete this test.
  input_data <- make_calc_qr_input()
  qr_values <- calc_QR(
    input_data,
    cpeptide_baseline_colname = 1,
    cpeptide_timepoint_colname = 2,
    age_colname = 3)
  expect_equal(qr_values, calc_QR(input_data))
})
