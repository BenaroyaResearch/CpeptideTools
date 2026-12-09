# Column arguments documented as "character or numeric" accept a column name or a column number,
# and give an informative error naming the argument for an unknown name or out-of-range number
# (defect D15). Each case below calls one function, with its column arguments given as names.

# Column numbers matching the given column names of `data`.
column_numbers <- function(data, column_names) {
  stats::setNames(as.list(match(unlist(column_names), colnames(data))), names(column_names))
}

column_argument_cases <- list(
  calc_QR = list(
    run = function(column_arguments) do.call(calc_QR, c(list(input_data = make_calc_qr_input_for_columns()), column_arguments)),
    data = function() make_calc_qr_input_for_columns(),
    columns = list(
      cpeptide_baseline_colname = "auc_mean_baseline",
      cpeptide_timepoint_colname = "auc_mean",
      age_colname = "age_years")),
  calc_AUC_expected_QR = list(
    run = function(column_arguments) do.call(calc_AUC_expected_QR, c(list(input_data = make_calc_qr_input_for_columns()), column_arguments)),
    data = function() make_calc_qr_input_for_columns(),
    columns = list(cpeptide_baseline_colname = "auc_mean_baseline", age_colname = "age_years")),
  calc_index60 = list(
    run = function(column_arguments) do.call(calc_index60, c(list(input_data = make_index60_input_for_columns()), column_arguments)),
    data = function() make_index60_input_for_columns(),
    columns = list(
      cpeptide_fasting_colname = "pep0",
      cpeptide_60min_colname = "pep60",
      glucose_60min_colname = "glu60")),
  calc_dptrs = list(
    run = function(column_arguments) do.call(calc_dptrs, c(list(input_data = make_dptrs_input_for_columns()), column_arguments)),
    data = function() make_dptrs_input_for_columns(),
    columns = list(
      cpeptide_fasting_colname = "pep0",
      cpeptide_sum_colname = "pep_sum",
      glucose_sum_colname = "glu_sum",
      bmi_colname = "bmi",
      age_colname = "age")),
  prev_visit_at_threshold = list(
    run = function(column_arguments) do.call(prev_visit_at_threshold, c(list(cpeptide_auc_data = make_visits(), threshold = 0.1), column_arguments)),
    data = function() make_visits(),
    columns = list(identifier_colname = "subject", sort_colname = "visit", auc_colname = "auc")),
  calc_Cpeptide_rates = list(
    run = function(column_arguments) do.call(calc_Cpeptide_rates, c(list(cpeptide_auc_data = make_rates_linear(), model_type = "independent"), column_arguments))$independent$rates,
    data = function() make_rates_linear(),
    columns = list(identifier_colname = "subject", time_colname = "day", auc_colname = "auc")),
  calc_AUC_long = list(
    run = function(column_arguments) do.call(calc_AUC, c(list(input_data = make_mmtt_long(), input_format = "long"), column_arguments)),
    data = function() make_mmtt_long(),
    columns = list(pep_colname = "pep", timepoint_colname = "timepoint"))
)

make_calc_qr_input_for_columns <- function() {
  data.frame(auc_mean_baseline = c(1.7, 0.5), auc_mean = c(1.7, 0.4), age_years = c(10, 8))
}
make_index60_input_for_columns <- function() {
  data.frame(pep0 = c(1, 2), pep60 = c(1, 5), glu60 = c(100, 180))
}
make_dptrs_input_for_columns <- function() {
  data.frame(pep0 = 1, pep_sum = 20, glu_sum = 600, bmi = exp(3), age = 10)
}

test_that("COL-01: column numbers give the same result as column names, for every function (fixed defect D15)", {
  for (function_name in names(column_argument_cases)) {
    case <- column_argument_cases[[function_name]]
    by_name <- case$run(case$columns)
    by_number <- case$run(column_numbers(case$data(), case$columns))
    expect_equal(by_number, by_name, info = function_name)
  }
})

test_that("COL-02: an out-of-range column number is an error naming the argument and the column count", {
  for (function_name in names(column_argument_cases)) {
    case <- column_argument_cases[[function_name]]
    for (argument_name in names(case$columns)) {
      column_arguments <- case$columns
      column_arguments[[argument_name]] <- 99
      expect_error(
        case$run(column_arguments),
        regexp = paste0("`", argument_name, "` is column number 99, but .* has ", ncol(case$data()), " column"),
        info = paste(function_name, argument_name))
    }
  }
})

test_that("COL-03: a column name not in the data is an error naming the argument and listing the columns", {
  for (function_name in names(column_argument_cases)) {
    case <- column_argument_cases[[function_name]]
    for (argument_name in names(case$columns)) {
      column_arguments <- case$columns
      column_arguments[[argument_name]] <- "not_a_column"
      expect_error(
        case$run(column_arguments),
        regexp = paste0("`", argument_name, "` is \"not_a_column\", which is not a column.*Columns of"),
        info = paste(function_name, argument_name))
    }
  }
})

test_that("COL-04: a column number that is not a single whole number is an error", {
  case <- column_argument_cases[["calc_index60"]]
  for (bad_number in list(1.5, 0, -1, c(1, 2), NA_real_)) {
    column_arguments <- case$columns
    column_arguments$cpeptide_fasting_colname <- bad_number
    expect_error(
      case$run(column_arguments), regexp = "cpeptide_fasting_colname", info = format(bad_number))
  }
})

test_that("COL-05: calc_AUC in wide format requires pep_colname as a text prefix", {
  expect_error(
    calc_AUC(make_mmtt_wide(), pep_colname = 2),
    regexp = "wide.*`pep_colname` must be the text prefix")
})
