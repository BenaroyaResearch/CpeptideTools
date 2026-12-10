# The function is deprecated; its deprecation warning is muffled here so these tests check its
# behavior (OGT-15 checks the warning itself).
run_plot_ogtt <- function(ogtt_data, file_name, ogtt_subset = "C-peptide", blocks = 2, ...) {
  withCallingHandlers(
    plot_ogtt_curves_per_patient(
      ogtt_data, ogtt_subset = ogtt_subset, id_var = "pid",
      file_name = file_name, blocks = blocks, ...),
    deprecatedWarning = function(warning_condition) invokeRestart("muffleWarning"))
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

test_that("OGT-02: the returned data are the input rows plus four plotting columns", {
  ogtt_long <- make_ogtt_long()
  result <- run_plot_ogtt(ogtt_long, local_pdf_path())
  expect_equal(nrow(result), 30)
  expect_setequal(
    colnames(result),
    c(colnames(ogtt_long), "DRAW_DT_date", "curve_id", "dates_numeric", "page"))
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

test_that("OGT-08: blocks = 1 puts all patients on a single page (fixed defect D13)", {
  pdf_path <- local_pdf_path()
  result <- run_plot_ogtt(make_ogtt_long(), pdf_path, blocks = 1)
  expect_true(file.exists(pdf_path))
  expect_true(all(result$page == 1))
})

test_that("OGT-09: the same seed always gives the same pages (D14)", {
  withr::local_preserve_seed()
  ogtt_long <- make_ogtt_long(paste0("patient_", 1:40))
  pages_for_seed <- function(seed) {
    result <- run_plot_ogtt(ogtt_long, local_pdf_path(), blocks = 4, seed = seed)
    result$page[match(paste0("patient_", 1:40), result$pid)]
  }

  set.seed(99)  # the caller's own seed must not matter
  pages_seed_1 <- pages_for_seed(1)
  runif(10)
  expect_identical(pages_for_seed(1), pages_seed_1)
  expect_false(identical(pages_for_seed(2), pages_seed_1))

  # four pages of ten patients each
  expect_equal(as.vector(table(pages_seed_1)), c(10, 10, 10, 10))
})

test_that("OGT-12: pages match those of earlier versions for the same seed", {
  # earlier versions: set.seed(seed); sample(ids, length(ids)); split by cut(..., breaks = blocks)
  withr::local_preserve_seed()
  patient_ids <- paste0("patient_", 1:23)
  set.seed(7)
  shuffled_ids <- sample(patient_ids, length(patient_ids))
  earlier_pages <- cut(seq_along(shuffled_ids), breaks = 5, labels = FALSE)

  result <- run_plot_ogtt(make_ogtt_long(patient_ids), local_pdf_path(), blocks = 5, seed = 7)
  expect_identical(
    as.integer(result$page[match(shuffled_ids, result$pid)]),
    as.integer(earlier_pages))
})

test_that("OGT-13: a single patient with a numeric identifier is plotted (sample() quirk)", {
  # sample(1001, 1) would draw from 1:1001 rather than return 1001
  result <- run_plot_ogtt(make_ogtt_long(1001), local_pdf_path(), blocks = 1)
  expect_true(all(result$page == 1))
  expect_true(all(result$pid == 1001))
})

test_that("OGT-14: blocks must be a whole number of 1 or more", {
  for (bad_blocks in list(0, -1, 1.5, "2", c(2, 3), NA)) {
    expect_error(
      run_plot_ogtt(make_ogtt_long(), local_pdf_path(), blocks = bad_blocks),
      regexp = "blocks",
      info = format(bad_blocks))
  }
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

test_that("OGT-15: calling the function gives a deprecation warning naming its replacement", {
  expect_warning(
    plot_ogtt_curves_per_patient(
      make_ogtt_long(), ogtt_subset = "C-peptide", id_var = "pid", file_name = local_pdf_path(),
      blocks = 2),
    regexp = "deprecated; use plot_test_curves_by_subject",
    class = "deprecatedWarning")
})
