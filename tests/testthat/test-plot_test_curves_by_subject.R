# Tests for plot_test_curves_by_subject(). Plots are checked for structure only (pages, panels,
# layers), not appearance.

# Long-format MMTT data: subjects a-e, two visits each, timepoints 0-120 minutes.
make_curves_long <- function(subject_ids = c("a", "b", "c", "d", "e")) {
  curves_long <- expand.grid(
    timepoint        = c(0, 30, 60, 90, 120),
    visit            = as.Date(c("2020-01-01", "2020-07-01")),
    subject          = subject_ids,
    stringsAsFactors = FALSE)
  curves_long <- curves_long[, c("subject", "visit", "timepoint")]
  # deterministic values, no random numbers needed
  curves_long$value <- 0.5 + (seq_len(nrow(curves_long)) %% 7) / 10
  curves_long
}

# The same data in wide format, with timepoint columns pep0 ... pep120.
make_curves_wide <- function() {
  curves_long <- make_curves_long()
  curves_wide <- unique(curves_long[, c("subject", "visit")])
  for (minute in c(0, 30, 60, 90, 120)) {
    rows_for_minute <- curves_long[curves_long$timepoint == minute, ]
    curves_wide[[paste0("pep", minute)]] <- rows_for_minute$value[
      match(paste(curves_wide$subject, curves_wide$visit),
            paste(rows_for_minute$subject, rows_for_minute$visit))]
  }
  curves_wide
}

sort_curve_data <- function(curve_data) {
  curve_data <- curve_data[order(curve_data$subject, curve_data$visit, curve_data$timepoint), ]
  rownames(curve_data) <- NULL
  curve_data
}

test_that("SUB-01: returns an invisible list of one plot per page and the plotted data", {
  expect_invisible(result <- plot_test_curves_by_subject(make_curves_long()))
  expect_named(result, c("plots", "data"))
  expect_named(result$plots, "page 1")
  expect_s3_class(result$plots[[1]], "ggplot")
  expect_named(
    result$data,
    c("subject", "visit", "timepoint", "value", "time_since_first_visit", "page"))
  expect_equal(nrow(result$data), 50)
})

test_that("SUB-02: wide input gives the same data as long input", {
  from_long <- plot_test_curves_by_subject(make_curves_long())$data
  from_wide <- plot_test_curves_by_subject(
    make_curves_wide(), input_format = "wide", value_colname = "pep")$data
  expect_equal(sort_curve_data(from_wide), sort_curve_data(from_long))
})

test_that("SUB-03: wide timepoint columns follow the calc_AUC naming rules", {
  curves_wide <- make_curves_wide()
  curves_wide$pep_10 <- 0.3
  curves_wide <- curves_wide[, c("subject", "visit", "pep_10", "pep0", "pep30", "pep60", "pep90", "pep120")]
  result <- plot_test_curves_by_subject(curves_wide, input_format = "wide", value_colname = "pep")
  expect_setequal(unique(result$data$timepoint), c(-10, 0, 30, 60, 90, 120))

  # columns at 0 minutes or later may be in any order
  shuffled <- make_curves_wide()[, c("subject", "visit", "pep120", "pep0", "pep60", "pep30", "pep90")]
  expect_equal(
    plot_test_curves_by_subject(shuffled, input_format = "wide", value_colname = "pep")$data,
    plot_test_curves_by_subject(make_curves_wide(), input_format = "wide", value_colname = "pep")$data)

  # a pre-0 column after a 0-or-later column (pep_15 read as -15 minutes after pep0) is an error
  out_of_order <- make_curves_wide()
  out_of_order$pep_15 <- 1
  expect_error(
    plot_test_curves_by_subject(out_of_order, input_format = "wide", value_colname = "pep"),
    regexp = "plot_test_curves_by_subject found timepoint column\\(s\\) read as before 0 minutes placed after a column at 0 minutes or later: 'pep_15'")

  malformed <- make_curves_wide()
  malformed$`pep:150` <- 1
  expect_error(
    plot_test_curves_by_subject(malformed, input_format = "wide", value_colname = "pep"),
    regexp = "could not read a minute value.*pep:150")

  expect_error(
    plot_test_curves_by_subject(make_curves_wide(), input_format = "wide", value_colname = "glu"),
    regexp = "found no timepoint columns named with the prefix 'glu'")
  expect_error(
    plot_test_curves_by_subject(make_curves_wide(), input_format = "wide", value_colname = 3),
    regexp = "`value_colname` must be the text prefix")
})

test_that("SUB-04: subjects are split into pages of subjects_per_page", {
  result <- plot_test_curves_by_subject(make_curves_long(), subjects_per_page = 2)
  expect_named(result$plots, c("page 1", "page 2", "page 3"))
  subjects_per_page <- tapply(result$data$subject, result$data$page, function(x) length(unique(x)))
  expect_equal(as.vector(subjects_per_page), c(2, 2, 1))

  # each plot shows only its page's subjects
  page_2_subjects <- unique(result$data$subject[result$data$page == 2])
  expect_setequal(as.character(unique(result$plots[["page 2"]]$data$subject)), page_2_subjects)

  one_per_page <- plot_test_curves_by_subject(make_curves_long(), subjects_per_page = 1)
  expect_length(one_per_page$plots, 5)

  for (bad_value in list(0, 1.5, "2", c(1, 2), NA)) {
    expect_error(
      plot_test_curves_by_subject(make_curves_long(), subjects_per_page = bad_value),
      regexp = "subjects_per_page", info = format(bad_value))
  }
})

test_that("SUB-05: random order is reproducible with the seed; sorted and as_given orders work", {
  withr::local_preserve_seed()
  curves_long <- make_curves_long(paste0("subject_", 1:30))
  subject_order_of <- function(result) unique(result$data$subject)

  set.seed(99)  # the caller's own seed must not matter
  random_seed_1 <- subject_order_of(plot_test_curves_by_subject(curves_long, seed = 1))
  runif(5)
  expect_identical(subject_order_of(plot_test_curves_by_subject(curves_long, seed = 1)), random_seed_1)
  expect_false(identical(
    subject_order_of(plot_test_curves_by_subject(curves_long, seed = 2)), random_seed_1))

  reversed <- curves_long[nrow(curves_long):1, ]
  expect_identical(
    subject_order_of(plot_test_curves_by_subject(reversed, subject_order = "sorted")),
    sort(paste0("subject_", 1:30)))
  expect_identical(
    subject_order_of(plot_test_curves_by_subject(reversed, subject_order = "as_given")),
    paste0("subject_", 30:1))
  expect_error(plot_test_curves_by_subject(curves_long, subject_order = "alphabetical"))
})

test_that("SUB-06: date visits are colored by days since the subject's first visit", {
  result <- plot_test_curves_by_subject(make_curves_long())
  # 2020-01-01 to 2020-07-01 is 182 days (2020 is a leap year)
  expect_setequal(unique(result$data$time_since_first_visit), c(0, 182))
  expect_identical(result$plots[[1]]$labels$colour, "Days since first visit")
})

test_that("SUB-07: numeric visits are colored by time since first visit; labels by visit", {
  numeric_visits <- make_curves_long()
  numeric_visits$visit <- ifelse(numeric_visits$visit == as.Date("2020-01-01"), 10, 190)
  numeric_visits$visit[numeric_visits$subject == "a"] <-
    numeric_visits$visit[numeric_visits$subject == "a"] + 5
  result <- plot_test_curves_by_subject(numeric_visits)
  expect_setequal(unique(result$data$time_since_first_visit), c(0, 180))
  expect_identical(result$plots[[1]]$labels$colour, "visit since first visit")

  label_visits <- make_curves_long()
  label_visits$visit <- ifelse(label_visits$visit == as.Date("2020-01-01"), "baseline", "6 months")
  result <- plot_test_curves_by_subject(label_visits)
  expect_true(all(is.na(result$data$time_since_first_visit)))
  expect_identical(result$plots[[1]]$labels$colour, "visit")
})

test_that("SUB-08: rows with missing values are dropped with a message", {
  curves_long <- make_curves_long()
  curves_long$value[1] <- NA
  curves_long$timepoint[2] <- NA
  curves_long$visit[3] <- NA
  expect_message(
    result <- plot_test_curves_by_subject(curves_long),
    regexp = "dropped 3 of 50 row")
  expect_equal(nrow(result$data), 47)
  expect_no_message(plot_test_curves_by_subject(make_curves_long()))
})

test_that("SUB-09: no complete rows is an error, with no stray warning (D18)", {
  curves_long <- make_curves_long()
  curves_long$value <- NA_real_
  expect_no_warning(
    expect_error(
      suppressMessages(plot_test_curves_by_subject(curves_long)),
      regexp = "no complete rows to plot"))
  expect_error(
    plot_test_curves_by_subject(make_curves_long()[0, ]),
    regexp = "no complete rows to plot")
})

test_that("SUB-10: a PDF is written only when file_name is given, and no device is left open", {
  devices_before <- count_open_devices()
  pdf_path <- file.path(withr::local_tempdir(), "curves.pdf")

  plot_test_curves_by_subject(make_curves_long(), subjects_per_page = 2, file_name = pdf_path)
  expect_true(file.exists(pdf_path))
  expect_gt(file.size(pdf_path), 0)
  expect_equal(count_open_devices(), devices_before)

  plot_test_curves_by_subject(make_curves_long())
  expect_equal(count_open_devices(), devices_before)
})

test_that("SUB-11: a reference line is drawn only when requested", {
  has_reference_line <- function(plot) {
    any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomHline"), logical(1)))
  }
  expect_false(has_reference_line(plot_test_curves_by_subject(make_curves_long())$plots[[1]]))
  expect_true(has_reference_line(
    plot_test_curves_by_subject(make_curves_long(), reference_line = 0.2)$plots[[1]]))
  expect_error(plot_test_curves_by_subject(make_curves_long(), reference_line = "0.2"))
})

test_that("SUB-12: columns can be given by name or number, with informative errors", {
  curves_long <- make_curves_long()
  colnames(curves_long) <- c("pid", "draw_date", "minute", "cpeptide")
  by_name <- plot_test_curves_by_subject(
    curves_long, subject_colname = "pid", visit_colname = "draw_date",
    timepoint_colname = "minute", value_colname = "cpeptide")$data
  by_number <- plot_test_curves_by_subject(
    curves_long, subject_colname = 1, visit_colname = 2, timepoint_colname = 3, value_colname = 4)$data
  expect_equal(by_number, by_name)

  expect_error(
    plot_test_curves_by_subject(curves_long, subject_colname = "subject"),
    regexp = "`subject_colname` is \"subject\", which is not a column of `data`")
  expect_error(
    plot_test_curves_by_subject(curves_long, subject_colname = 1, visit_colname = 9),
    regexp = "`visit_colname` is column number 9")
})

test_that("SUB-13: non-numeric timepoints or values are errors", {
  curves_long <- make_curves_long()
  curves_long$value <- as.character(curves_long$value)
  expect_error(plot_test_curves_by_subject(curves_long), regexp = "must be numbers")

  curves_long <- make_curves_long()
  curves_long$timepoint <- paste0(curves_long$timepoint, " min")
  expect_error(plot_test_curves_by_subject(curves_long), regexp = "`timepoint_colname` must contain numbers")
})

test_that("SUB-14: a single subject with a numeric identifier is plotted", {
  # sample(1001) would shuffle 1:1001 rather than return 1001
  result <- plot_test_curves_by_subject(make_curves_long(1001))
  expect_true(all(result$data$subject == 1001))
  expect_length(result$plots, 1)
})
