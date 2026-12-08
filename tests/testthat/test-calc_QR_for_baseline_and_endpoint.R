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

test_that("QRB-06 [known defect D9]: a subject with missing age gets NA, and the others are unaffected", {
  qr_data <- make_qr_data()
  expected_qr <- run_qr_baseline_endpoint(qr_data)$QR
  expected_qr[2] <- NA

  qr_data$age[2] <- NA
  expect_equal(run_qr_baseline_endpoint(qr_data)$QR, expected_qr)
})

test_that("QRB-07 [known defect D10]: an incomplete stored model is reported, not returned as silent NA", {
  # The stored model "baseline: 365 endpoint: 90" has an NA age coefficient.
  expect_true(signals_error_or_warning(
    run_qr_baseline_endpoint(make_qr_data(), endpoint = "90", baseline = "365")))
})
