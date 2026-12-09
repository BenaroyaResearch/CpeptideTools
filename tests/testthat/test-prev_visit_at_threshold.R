test_that("PVT-01: visits after a visit at the threshold are flagged", {
  # subject a: 5, 0.1, 3 -> only the third visit follows a visit at the threshold
  # subject b: 5, 5      -> never at the threshold
  expect_identical(
    prev_visit_at_threshold(make_visits(), threshold = 0.1),
    c(FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that("PVT-02: a value just above the threshold does not count", {
  expect_identical(prev_visit_at_threshold(make_visits(), threshold = 0.09), rep(FALSE, 5))
})

test_that("PVT-03: the result follows the row order of the input", {
  visits <- make_visits()
  shuffled_order <- c(3, 5, 1, 4, 2)
  result_original <- prev_visit_at_threshold(visits, threshold = 0.1)
  result_shuffled <- prev_visit_at_threshold(visits[shuffled_order, ], threshold = 0.1)
  expect_identical(result_shuffled, result_original[shuffled_order])
})

test_that("PVT-04: once flagged, later visits stay flagged even if AUC recovers", {
  visits <- data.frame(subject = "a", visit = 1:4, auc = c(5, 0.1, 3, 4))
  expect_identical(
    prev_visit_at_threshold(visits, threshold = 0.1),
    c(FALSE, FALSE, TRUE, TRUE))
})

test_that("PVT-05: a missing AUC is not treated as below threshold, but earlier flags carry forward", {
  visits_missing_only <- data.frame(subject = "a", visit = 1:3, auc = c(5, NA, 3))
  expect_identical(
    prev_visit_at_threshold(visits_missing_only, threshold = 0.1),
    c(FALSE, FALSE, FALSE))

  visits_flag_then_missing <- data.frame(subject = "a", visit = 1:3, auc = c(0.1, NA, 3))
  expect_identical(
    prev_visit_at_threshold(visits_flag_then_missing, threshold = 0.1),
    c(FALSE, TRUE, TRUE))
})

test_that("PVT-06: columns by number, non-default names, and Date sort columns all work", {
  visits <- make_visits()
  expected_flags <- c(FALSE, FALSE, TRUE, FALSE, FALSE)

  expect_identical(
    prev_visit_at_threshold(
      visits, threshold = 0.1, identifier_colname = 1, sort_colname = 2, auc_colname = 3),
    expected_flags)

  renamed_visits <- setNames(visits, c("participant", "study_day", "cpeptide_auc"))
  expect_identical(
    prev_visit_at_threshold(
      renamed_visits, threshold = 0.1,
      identifier_colname = "participant", sort_colname = "study_day", auc_colname = "cpeptide_auc"),
    expected_flags)

  visits$visit <- as.Date("2020-01-01") + 30 * visits$visit
  expect_identical(prev_visit_at_threshold(visits, threshold = 0.1), expected_flags)
})

test_that("PVT-07: sort_colname = NULL uses the existing row order (fixed defect D8)", {
  expect_identical(
    prev_visit_at_threshold(make_visits(), threshold = 0.1, sort_colname = NULL),
    c(FALSE, FALSE, TRUE, FALSE, FALSE))

  # the rows really are used as given, not sorted: subject a's rows reversed (AUC 3, 0.1, 5)
  # now flag only the last row, which follows the 0.1 row
  visits_reversed <- make_visits()[c(3, 2, 1, 4, 5), ]
  expect_identical(
    prev_visit_at_threshold(visits_reversed, threshold = 0.1, sort_colname = NULL),
    c(FALSE, FALSE, TRUE, FALSE, FALSE))
  # whereas sorting by visit restores the original visit order (flag on visit 3, the first row)
  expect_identical(
    prev_visit_at_threshold(visits_reversed, threshold = 0.1),
    c(TRUE, FALSE, FALSE, FALSE, FALSE))

  # the data need not contain a "visit" column at all
  visits_no_visit_column <- make_visits()
  visits_no_visit_column$visit <- NULL
  expect_identical(
    prev_visit_at_threshold(visits_no_visit_column, threshold = 0.1, sort_colname = NULL),
    c(FALSE, FALSE, TRUE, FALSE, FALSE))
})

test_that("PVT-08: a column that does not exist is an error naming the argument", {
  visits <- make_visits()
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, identifier_colname = "nope"),
    regexp = "identifier_colname")
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, identifier_colname = 9),
    regexp = "identifier_colname")
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, sort_colname = "nope"),
    regexp = "sort_colname")
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, sort_colname = 9),
    regexp = "sort_colname")
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, auc_colname = "nope"),
    regexp = "auc_colname")
  expect_error(
    prev_visit_at_threshold(visits, threshold = 0.1, auc_colname = 9),
    regexp = "auc_colname")
})

test_that("PVT-09: a subject with a single visit is never flagged", {
  visits <- data.frame(subject = "a", visit = 1, auc = 0.01)
  expect_identical(prev_visit_at_threshold(visits, threshold = 0.1), FALSE)
})
