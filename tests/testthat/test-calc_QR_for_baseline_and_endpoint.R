run_qr_baseline_endpoint <- function(qr_data, endpoint = "365", baseline = "0") {
  calc_QR_for_baseline_and_endpoint(
    qr_data,
    current_response_time = endpoint,
    baseline_date         = baseline,
    mean_auc_baseline_col = "base",
    mean_auc_response_col = "resp",
    age_at_baseline_col   = "age")
}

test_that("QRB-01: QR equals observed log AUC minus the stored model's prediction", {
  qr_data <- make_qr_data()
  model_coefficients <- get_stored_qr_models()[["baseline: 0 endpoint: 365"]]$coef

  placebo_prediction <-
    model_coefficients[["(Intercept)"]] +
    model_coefficients[["log_mean_AUC_baseline"]] * log(qr_data$base + 1) +
    model_coefficients[["Age_At_Screening"]] * qr_data$age
  expected_qr <- log(qr_data$resp + 1) - placebo_prediction

  result <- run_qr_baseline_endpoint(qr_data)
  expect_equal(result$lm_placebo_estimates, placebo_prediction)
  expect_equal(result$QR, expected_qr)
})

test_that("QRB-02: the input is returned unchanged with four added columns", {
  qr_data <- make_qr_data()
  result <- run_qr_baseline_endpoint(qr_data)

  added_columns <- c("log_mean_AUC_baseline", "log_mean_AUC_response", "lm_placebo_estimates", "QR")
  expect_equal(colnames(result), c(colnames(qr_data), added_columns))
  expect_equal(result[, colnames(qr_data)], qr_data)
  expect_equal(result$log_mean_AUC_baseline, log(qr_data$base + 1))
  expect_equal(result$log_mean_AUC_response, log(qr_data$resp + 1))
})

test_that("QRB-03: an unknown baseline or endpoint is an error listing the available models", {
  qr_data <- make_qr_data()
  expect_error(run_qr_baseline_endpoint(qr_data, endpoint = "12 months"), regexp = "Available models")
  expect_error(run_qr_baseline_endpoint(qr_data, baseline = "randomization"), regexp = "No model found")
})

test_that("QRB-04: every stored model with complete coefficients gives finite QR values", {
  qr_data <- make_qr_data()
  stored_models <- get_stored_qr_models()

  for (model_name in names(stored_models)) {
    if (anyNA(stored_models[[model_name]]$coef)) next
    baseline <- sub("^baseline: (\\d+) endpoint: (\\d+)$", "\\1", model_name)
    endpoint <- sub("^baseline: (\\d+) endpoint: (\\d+)$", "\\2", model_name)
    result <- run_qr_baseline_endpoint(qr_data, endpoint = endpoint, baseline = baseline)
    expect_true(all(is.finite(result$QR)), info = model_name)
  }
})

test_that("QRB-05: tibble input gives a tibble with the same values", {
  qr_data <- make_qr_data()
  result_tibble <- run_qr_baseline_endpoint(dplyr::as_tibble(qr_data))
  expect_s3_class(result_tibble, "tbl_df")
  expect_equal(result_tibble$QR, run_qr_baseline_endpoint(qr_data)$QR)
})

test_that("QRB-06: a missing baseline AUC, response AUC or age gives NA for that subject, with a warning (fixed defect D9)", {
  complete_qr <- run_qr_baseline_endpoint(make_qr_data())$QR

  for (column in c("base", "resp", "age")) {
    qr_data <- make_qr_data()
    qr_data[[column]][2] <- NA
    expected_qr <- complete_qr
    expected_qr[2] <- NA
    expect_warning(
      result <- run_qr_baseline_endpoint(qr_data),
      regexp = paste0("1 of 4 observation.*QR is NA.*`", column, "`.*row 2"),
      info = column)
    expect_equal(result$QR, expected_qr, info = column)
    expect_equal(nrow(result), 4, info = column)
  }
})

test_that("QRB-08: missing values in several subjects and columns are counted per column (fixed defect D9)", {
  qr_data <- make_qr_data()
  qr_data$base[1] <- NA
  qr_data$age[c(1, 3)] <- NA
  expect_warning(
    result <- run_qr_baseline_endpoint(qr_data),
    regexp = "2 of 4.*baseline AUC \\(`base`\\) missing in 1, age at baseline \\(`age`\\) missing in 2.*row 1, row 3")
  expect_equal(is.na(result$QR), c(TRUE, FALSE, TRUE, FALSE))
})

test_that("QRB-09: when all but one subject is missing age, the remaining prediction is not reused for the others (fixed defect D9)", {
  # Previously model.matrix() dropped the incomplete rows, leaving one fitted value, which was then
  # silently recycled to every row.
  qr_data <- make_qr_data()
  qr_data$age[2:4] <- NA
  expect_warning(result <- run_qr_baseline_endpoint(qr_data), regexp = "3 of 4")
  expect_equal(is.na(result$lm_placebo_estimates), c(FALSE, TRUE, TRUE, TRUE))
  expect_equal(is.na(result$QR), c(FALSE, TRUE, TRUE, TRUE))
  expect_equal(result$QR[1], run_qr_baseline_endpoint(make_qr_data())$QR[1])
})

test_that("QRB-10: complete data gives no warning", {
  expect_no_warning(run_qr_baseline_endpoint(make_qr_data()))
})

test_that("QRB-07 [known defect D10]: an incomplete stored model is reported, not returned as silent NA", {
  # The stored model "baseline: 365 endpoint: 90" has an NA age coefficient.
  expect_true(signals_error_or_warning(
    run_qr_baseline_endpoint(make_qr_data(), endpoint = "90", baseline = "365")))
})
