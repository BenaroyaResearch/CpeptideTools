run_qr_baseline_endpoint <- function(qr_data, endpoint = "365", baseline = "0") {
  calc_QR_for_baseline_and_endpoint(
    qr_data,
    current_response_time = endpoint,
    baseline_date         = baseline,
    mean_auc_baseline_colname = "base",
    mean_auc_response_colname = "resp",
    age_at_baseline_colname   = "age")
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

test_that("QRB-03: an unrecognized baseline or endpoint is an error listing the accepted visits", {
  qr_data <- make_qr_data()
  expect_error(
    run_qr_baseline_endpoint(qr_data, endpoint = "24 months"),
    regexp = "`current_response_time` must be one of .*90, 180, 365 days; got \"24 months\"")
  expect_error(
    run_qr_baseline_endpoint(qr_data, baseline = "90"),
    regexp = "`baseline_date` must be one of .*0, 180, 365 days.*randomization")
  # day 0 is a baseline, not a response time
  expect_error(
    run_qr_baseline_endpoint(qr_data, endpoint = "baseline"),
    regexp = "`current_response_time` must be one of")
})

test_that("QRB-11: visits can be given as days, months, weeks, years or day-0 names (D15)", {
  qr_data <- make_qr_data()
  reference_qr <- run_qr_baseline_endpoint(qr_data, endpoint = "365", baseline = "0")$QR

  for (endpoint in list(365, "365", "365 days", "365days", "12 months", "12 Mo", "12mos",
                        "52 weeks", "52_wks", "52wk", "1 year", "1 YR", "1yrs", " 12 months ")) {
    expect_equal(
      run_qr_baseline_endpoint(qr_data, endpoint = endpoint, baseline = "0")$QR, reference_qr,
      info = format(endpoint))
  }
  for (baseline in list(0, "0", "0 days", "baseline", "Study Baseline", "study_baseline",
                        "randomization", "screening", "day 0")) {
    expect_equal(
      run_qr_baseline_endpoint(qr_data, endpoint = "365", baseline = baseline)$QR, reference_qr,
      info = format(baseline))
  }

  # 3 and 6 months, 13 and 26 weeks, and 180 days as a baseline
  expect_equal(
    run_qr_baseline_endpoint(qr_data, endpoint = "3 months", baseline = "6 mo")$QR,
    run_qr_baseline_endpoint(qr_data, endpoint = "90", baseline = "180")$QR)
  expect_equal(
    run_qr_baseline_endpoint(qr_data, endpoint = "26 wks", baseline = "12 months")$QR,
    run_qr_baseline_endpoint(qr_data, endpoint = "180", baseline = "365")$QR)
  expect_equal(
    run_qr_baseline_endpoint(qr_data, endpoint = "13 weeks", baseline = "180 days")$QR,
    run_qr_baseline_endpoint(qr_data, endpoint = "90", baseline = "180")$QR)
})

test_that("QRB-12: days must be exact, and other durations are not rounded", {
  qr_data <- make_qr_data()
  for (endpoint in list(364, "364 days", "91", 365.25, "2 years", "11 months", "50 weeks",
                        "twelve months", "12 month s", "12 months later", NA, c(90, 180))) {
    expect_error(
      run_qr_baseline_endpoint(qr_data, endpoint = endpoint),
      regexp = "current_response_time",
      info = format(endpoint))
  }
})

test_that("QRB-04: every stored model with complete coefficients gives finite QR values, and the others an error", {
  qr_data <- make_qr_data()
  stored_models <- get_stored_qr_models()

  for (model_name in names(stored_models)) {
    baseline <- sub("^baseline: (\\d+) endpoint: (\\d+)$", "\\1", model_name)
    endpoint <- sub("^baseline: (\\d+) endpoint: (\\d+)$", "\\2", model_name)
    if (anyNA(stored_models[[model_name]]$coef)) {
      expect_error(
        run_qr_baseline_endpoint(qr_data, endpoint = endpoint, baseline = baseline),
        regexp = "could not be fully estimated", info = model_name)
      next
    }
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

test_that("QRB-07: an incomplete stored model is an informative error, not silent NA (fixed defect D10)", {
  # The stored model "baseline: 365 endpoint: 90" has no age coefficient (too little data to fit).
  expect_error(
    run_qr_baseline_endpoint(make_qr_data(), endpoint = "90", baseline = "365"),
    regexp = paste0(
      "baseline at 365 days and a response 90 days after baseline could not be fully estimated.*",
      "Missing: age coefficient\\. .*baseline 365 days: response 180, 365 days"))
  # the same timing written another way gives the same error
  expect_error(
    run_qr_baseline_endpoint(make_qr_data(), endpoint = "3 months", baseline = "12 months"),
    regexp = "could not be fully estimated")
})

test_that("QRB-13: a missing residual SD stops prediction intervals but not the QR estimate", {
  complete_model <- list(
    coef = c("(Intercept)" = -0.1, "log_mean_AUC_baseline" = 0.9, "Age_At_Screening" = 0.003),
    sigma_hat = 0.1)
  no_sigma_model <- complete_model
  no_sigma_model$sigma_hat <- NaN
  test_models <- list(
    "baseline: 0 endpoint: 365" = complete_model,
    "baseline: 0 endpoint: 180" = no_sigma_model)

  expect_identical(
    CpeptideTools:::select_QR_model("0", "180", require_sigma = FALSE, models = test_models),
    no_sigma_model)
  expect_error(
    CpeptideTools:::select_QR_model("0", "180", require_sigma = TRUE, models = test_models),
    regexp = paste0(
      "does not allow QR prediction intervals.*Missing: residual standard deviation.*",
      "Timings with complete models: baseline 0 days: response 365 days\\."))
  expect_identical(
    CpeptideTools:::select_QR_model("0", "365", require_sigma = TRUE, models = test_models),
    complete_model)
})
