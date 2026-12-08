# Equation under test (Diabetes Prevention Trial-Type 1 Risk Score, DPTRS):
# DPTRS = 1.57 * ln(body mass index) - 0.06 * age + 0.81 * (glucose sum / 100)
#         - 0.85 * (C-peptide sum / 10) + 0.48 * ln(fasting C-peptide)
# where the sums are over the 30, 60, 90, and 120 minute draws.

# One subject: body mass index exp(3), age 10, glucose sum 600, C-peptide sum 20, fasting C-peptide 1
# DPTRS = 4.71 - 0.6 + 4.86 - 1.7 + 0 = 7.27
make_dptrs_input <- function() {
  data.frame(
    pep0   = 1,
    pep30  = 4, pep60 = 6, pep90 = 6, pep120 = 4,
    glu30  = 140, glu60 = 170, glu90 = 160, glu120 = 130,
    pep_sum = 20,
    glu_sum = 600,
    bmi    = exp(3),
    age    = 10
  )
}

test_that("DPT-01: hand-calculated value using pre-computed sums", {
  dptrs_value <- calc_dptrs(
    make_dptrs_input(), cpeptide_sum_colname = "pep_sum", glucose_sum_colname = "glu_sum")
  expect_equal(dptrs_value, 7.27)
})

test_that("DPT-02: same value when the sums are built from the timepoint columns", {
  dptrs_value <- calc_dptrs(
    make_dptrs_input(), cpeptide_colname_prefix = "pep", glucose_colname_prefix = "glu")
  expect_equal(dptrs_value, 7.27)
})

test_that("DPT-03: exactly one of sum column and prefix must be given", {
  input_data <- make_dptrs_input()
  # C-peptide: neither, then both
  expect_error(calc_dptrs(input_data, glucose_sum_colname = "glu_sum"), regexp = "but not both")
  expect_error(
    calc_dptrs(input_data, cpeptide_sum_colname = "pep_sum", cpeptide_colname_prefix = "pep",
               glucose_sum_colname = "glu_sum"),
    regexp = "but not both")
  # glucose: neither, then both
  expect_error(calc_dptrs(input_data, cpeptide_sum_colname = "pep_sum"), regexp = "but not both")
  expect_error(
    calc_dptrs(input_data, cpeptide_sum_colname = "pep_sum",
               glucose_sum_colname = "glu_sum", glucose_colname_prefix = "glu"),
    regexp = "but not both")
})

test_that("DPT-04: a missing timepoint column is an error", {
  input_data <- make_dptrs_input()
  input_data$pep90 <- NULL
  expect_error(
    calc_dptrs(input_data, cpeptide_colname_prefix = "pep", glucose_sum_colname = "glu_sum"),
    regexp = "cpeptide_colname_prefix")
})

test_that("DPT-05: a non-numeric timepoint column is an error", {
  input_data <- make_dptrs_input()
  input_data$glu60 <- "170"
  expect_error(
    calc_dptrs(input_data, cpeptide_sum_colname = "pep_sum", glucose_colname_prefix = "glu"),
    regexp = "numeric")
})

test_that("DPT-06: a missing body mass index or age column is an error", {
  input_data <- make_dptrs_input()
  expect_error(
    calc_dptrs(input_data[, colnames(input_data) != "bmi"],
               cpeptide_sum_colname = "pep_sum", glucose_sum_colname = "glu_sum"))
  expect_error(
    calc_dptrs(input_data[, colnames(input_data) != "age"],
               cpeptide_sum_colname = "pep_sum", glucose_sum_colname = "glu_sum"))
})

test_that("DPT-07: NA in a timepoint column gives NA for that row only", {
  input_data <- rbind(make_dptrs_input(), make_dptrs_input())
  input_data$pep60[1] <- NA
  dptrs_values <- calc_dptrs(
    input_data, cpeptide_colname_prefix = "pep", glucose_colname_prefix = "glu")
  expect_equal(dptrs_values, c(NA, 7.27))
})
