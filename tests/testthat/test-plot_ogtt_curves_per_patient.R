run_plot_ogtt <- function(ogtt_data, file_name, ogtt_subset = "C-peptide", blocks = 2, ...) {
  plot_ogtt_curves_per_patient(
    ogtt_data, ogtt_subset = ogtt_subset, id_var = "pid",
    file_name = file_name, blocks = blocks, ...)
}

local_pdf_path <- function(test_environment = parent.frame()) {
  file.path(withr::local_tempdir(.local_envir = test_environment), "ogtt_curves.pdf")
}

test_that("OGT-01: a PDF is written and the data are returned invisibly", {
  pdf_path <- local_pdf_path()
  expect_invisible(run_plot_ogtt(make_ogtt_long(), pdf_path))
  expect_true(file.exists(pdf_path))
  expect_gt(file.size(pdf_path), 0)
})

test_that("OGT-02: the returned data are the input rows plus three plotting columns", {
  ogtt_long <- make_ogtt_long()
  result <- run_plot_ogtt(ogtt_long, local_pdf_path())
  expect_equal(nrow(result), 30)
  expect_setequal(
    colnames(result),
    c(colnames(ogtt_long), "DRAW_DT_date", "curve_id", "dates_numeric"))
  expect_s3_class(result$DRAW_DT_date, "Date")
  expect_identical(result$curve_id, paste(result$pid, result$DRAW_DT, sep = "_"))
})

test_that("OGT-03: dates_numeric is the number of days since each patient's first draw", {
  result <- run_plot_ogtt(make_ogtt_long(), local_pdf_path())
  # 2020-01-01 to 2020-07-01 is 182 days (2020 is a leap year)
  expect_true(all(result$dates_numeric[result$DRAW_DT == "2020-01-01"] == 0))
  expect_true(all(result$dates_numeric[result$DRAW_DT == "2020-07-01"] == 182))
})

test_that("OGT-04: only the requested measurement type is kept", {
  cpeptide_rows <- make_ogtt_long()
  glucose_rows <- make_ogtt_long()
  glucose_rows$ogtt_type <- "Glucose"

  result <- run_plot_ogtt(rbind(cpeptide_rows, glucose_rows), local_pdf_path())
  expect_equal(nrow(result), 30)
  expect_identical(unique(result$ogtt_type), "C-peptide")
})

test_that("OGT-05: rows with a missing value, time, or date are dropped", {
  ogtt_long <- make_ogtt_long()
  ogtt_long$Ogtt_data[1]    <- NA
  ogtt_long$time_numeric[2] <- NA
  ogtt_long$DRAW_DT[3]      <- NA
  result <- run_plot_ogtt(ogtt_long, local_pdf_path())
  expect_equal(nrow(result), 27)
})

test_that("OGT-06: a missing required column is an error that names the column", {
  ogtt_long <- make_ogtt_long()
  ogtt_long$time_numeric <- NULL
  expect_error(run_plot_ogtt(ogtt_long, local_pdf_path()), regexp = "time_numeric")
})

test_that("OGT-07: no remaining rows is an error", {
  ogtt_long <- make_ogtt_long()
  # On zero rows, the function also emits a harmless "no non-missing arguments to min" warning
  # before its own error (minor defect D18). It is suppressed so this test checks only the error.
  expect_error(
    suppressWarnings(run_plot_ogtt(ogtt_long, local_pdf_path(), ogtt_subset = "Insulin")),
    regexp = "No rows remain after filtering")

  ogtt_long$Ogtt_data <- NA_real_
  expect_error(
    run_plot_ogtt(ogtt_long, local_pdf_path()),
    regexp = "No complete rows remain")
})

test_that("OGT-08 [known defect D13]: all patients can be put on a single page", {
  pdf_path <- local_pdf_path()
  expect_no_error(run_plot_ogtt(make_ogtt_long(), pdf_path, blocks = 1))
  expect_true(file.exists(pdf_path))
})

test_that("OGT-09 [known defect D14]: the caller's random number stream is not changed", {
  # If resetting the seed is intended behavior, delete this test.
  withr::local_preserve_seed()

  set.seed(42)
  expected_next_random_number <- runif(1)

  set.seed(42)
  run_plot_ogtt(make_ogtt_long(), local_pdf_path())
  expect_equal(runif(1), expected_next_random_number)
})

test_that("OGT-10: no graphics device is left open, even when plotting fails", {
  devices_before <- count_open_devices()

  run_plot_ogtt(make_ogtt_long(), local_pdf_path())
  expect_equal(count_open_devices(), devices_before)

  # a character time column passes the column checks but fails once the PDF is open
  ogtt_long <- make_ogtt_long()
  ogtt_long$time_numeric <- as.character(ogtt_long$time_numeric)
  expect_error(run_plot_ogtt(ogtt_long, local_pdf_path()))
  expect_equal(count_open_devices(), devices_before)
})

test_that("OGT-11: more pages requested than patients is not an error", {
  expect_no_error(run_plot_ogtt(make_ogtt_long(), local_pdf_path(), blocks = 16))
})
