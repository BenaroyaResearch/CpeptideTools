# Equation under test:
# Index60 = 0.3695 * ln(fasting C-peptide) + 0.0165 * (60 minute glucose) - 0.3644 * (60 minute C-peptide)

make_index60_input <- function() {
  data.frame(
    pep0  = c(1, 2),
    pep60 = c(1, 5),
    glu60 = c(100, 180)
  )
}

# subject 1: 0.3695 * 0 + 1.65 - 0.3644 = 1.2856
# subject 2: 0.3695 * ln(2) + 2.97 - 1.822
index60_expected <- c(1.2856, 0.3695 * log(2) + 0.0165 * 180 - 0.3644 * 5)

test_that("I60-01: hand-calculated values", {
  expect_equal(calc_index60(make_index60_input()), index60_expected)
})

test_that("I60-02: columns can be given by number", {
  index60_values <- calc_index60(
    make_index60_input(),
    cpeptide_fasting_colname = 1, cpeptide_60min_colname = 2, glucose_60min_colname = 3)
  expect_equal(index60_values, index60_expected)
})

test_that("I60-03: non-default column names", {
  renamed_data <- setNames(make_index60_input(), c("cpep_fast", "cpep_60", "gluc_60"))
  index60_values <- calc_index60(
    renamed_data,
    cpeptide_fasting_colname = "cpep_fast",
    cpeptide_60min_colname = "cpep_60",
    glucose_60min_colname = "gluc_60")
  expect_equal(index60_values, index60_expected)
})

test_that("I60-04: invalid input is an error", {
  input_data <- make_index60_input()
  expect_error(calc_index60(input_data[, c("pep0", "pep60")]))

  input_data$glu60 <- as.character(input_data$glu60)
  expect_error(calc_index60(input_data))
})

test_that("I60-05: NA input gives NA for that row only", {
  input_data <- make_index60_input()
  input_data$glu60[1] <- NA
  expect_equal(calc_index60(input_data), c(NA, index60_expected[2]))
})
