# Column arguments renamed to end in "_colname" still accept their old names for now, with a
# deprecation warning, and give the same result.

test_that("DEP-01: calc_Cpeptide_rates accepts the old *_column names with a warning", {
  rates_data <- make_rates_simulated()
  new_names <- calc_Cpeptide_rates(
    rates_data, model_type = "grouped_random_effect",
    identifier_colname = "subject", time_colname = "day", auc_colname = "auc",
    group_colname = "arm")$grouped_random_effect$rates
  for (old_name in c("identifier_column", "time_column", "auc_column", "group_column")) {
    arguments <- list(
      identifier_colname = "subject", time_colname = "day", auc_colname = "auc",
      group_colname = "arm")
    new_name <- sub("_column$", "_colname", old_name)
    arguments[[new_name]] <- NULL
    arguments[[old_name]] <- unlist(list(
      identifier_column = "subject", time_column = "day", auc_column = "auc",
      group_column = "arm")[old_name])
    expect_warning(
      old_names <- do.call(
        calc_Cpeptide_rates,
        c(list(rates_data, model_type = "grouped_random_effect"), arguments))$grouped_random_effect$rates,
      regexp = paste0("argument `", old_name, "` is deprecated; use `", new_name, "`"),
      class = "deprecatedWarning")
    expect_equal(old_names, new_names, info = old_name)
  }
})

test_that("DEP-02: prev_visit_at_threshold accepts the old names, including sort_column = NULL", {
  visits <- make_visits()
  expected <- prev_visit_at_threshold(visits, threshold = 0.1)
  # two deprecated names give two warnings
  expect_warning(expect_warning(
    old_names <- prev_visit_at_threshold(
      visits, threshold = 0.1, identifier_column = "subject", auc_column = "auc"),
    regexp = "`identifier_column` is deprecated", class = "deprecatedWarning"),
    regexp = "`auc_column` is deprecated", class = "deprecatedWarning")
  expect_identical(old_names, expected)

  # NULL is a real value for sort_column (rows already in visit order), not "not given"
  visits_no_visit_column <- visits[, c("subject", "auc")]
  expect_warning(
    old_null <- prev_visit_at_threshold(visits_no_visit_column, threshold = 0.1, sort_column = NULL),
    regexp = "`sort_column` is deprecated",
    class = "deprecatedWarning")
  expect_identical(
    old_null,
    prev_visit_at_threshold(visits_no_visit_column, threshold = 0.1, sort_colname = NULL))
})

test_that("DEP-03: the QR functions accept the old *_col names with a warning", {
  qr_data <- make_qr_data()
  expected <- calc_QR_for_baseline_and_endpoint(
    qr_data, "365", "0", mean_auc_baseline_colname = "base",
    mean_auc_response_colname = "resp", age_at_baseline_colname = "age")
  # with several deprecated names, each gives its own warning
  expect_warning(expect_warning(expect_warning(
    old_names <- calc_QR_for_baseline_and_endpoint(
      qr_data, "365", "0", mean_auc_baseline_col = "base",
      mean_auc_response_col = "resp", age_at_baseline_col = "age"),
    class = "deprecatedWarning"), class = "deprecatedWarning"), class = "deprecatedWarning")
  expect_equal(old_names, expected)

  local_null_device()
  expect_warning(
    old_name_plots <- make_QR_prediction_intervals(
      qr_data, "365", "0", mean_auc_baseline_col = "base",
      mean_auc_response_colname = "resp", age_at_baseline_colname = "age"),
    regexp = "`mean_auc_baseline_col` is deprecated; use `mean_auc_baseline_colname`",
    class = "deprecatedWarning")
  expect_equal(nrow(old_name_plots$plot_data), 4 * 3)
})

test_that("DEP-04: giving both the old and new name is an error", {
  expect_error(
    prev_visit_at_threshold(
      make_visits(), threshold = 0.1, auc_colname = "auc", auc_column = "auc"),
    regexp = "`auc_column` is the deprecated name of `auc_colname`; give only `auc_colname`")
})

test_that("DEP-05: the old names do not appear in the help pages' usage", {
  for (topic in c("calc_Cpeptide_rates", "prev_visit_at_threshold",
                  "calc_QR_for_baseline_and_endpoint", "make_QR_prediction_intervals")) {
    rd_file <- file.path(test_path("..", ".."), "man", paste0(topic, ".Rd"))
    skip_if_not(file.exists(rd_file), "help source files not available")
    rd_text <- paste(readLines(rd_file), collapse = "\n")
    expect_no_match(rd_text, "_column\\b|_col\\b", info = topic)
  }
})
