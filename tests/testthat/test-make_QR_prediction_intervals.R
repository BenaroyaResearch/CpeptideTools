run_qr_prediction_intervals <- function(qr_data, ...) {
  make_QR_prediction_intervals(
    qr_data,
    current_response_time = "365",
    baseline_date         = "0",
    mean_auc_baseline_colname = "base",
    mean_auc_response_colname = "resp",
    age_at_baseline_colname   = "age",
    ...)
}

# Two studies with two subjects each.
make_two_study_qr_data <- function() {
  qr_data <- make_qr_data()
  qr_data$Study_label <- c("S1", "S1", "S2", "S2")
  qr_data
}

plot_has_text_annotation <- function(plot) {
  any(vapply(plot$layers, function(layer) inherits(layer$geom, "GeomText"), logical(1)))
}

test_that("QPI-01: returns an invisible list of plots, PNG files, and plot data", {
  local_null_device()
  expect_invisible(run_qr_prediction_intervals(make_qr_data()))
  result <- run_qr_prediction_intervals(make_qr_data())
  expect_named(result, c("plots", "png_files", "plot_data"))
  expect_identical(result$png_files, character(0))
})

test_that("QPI-02: plot data has one row per subject per prediction level", {
  local_null_device()
  result <- run_qr_prediction_intervals(make_qr_data())
  expect_equal(nrow(result$plot_data), 4 * 3)
  expect_setequal(
    unique(result$plot_data$QR_level),
    paste0("QR ", c("65", "80", "95"), " prediction interval"))
})

test_that("QPI-03: the QR estimate matches calc_QR_for_baseline_and_endpoint", {
  local_null_device()
  qr_data <- make_qr_data()
  qr_from_calc_function <- calc_QR_for_baseline_and_endpoint(
    qr_data, "365", "0", "base", "resp", "age")$QR

  plot_data <- run_qr_prediction_intervals(qr_data)$plot_data
  plot_data_95 <- plot_data[plot_data$QR_level == "QR 95 prediction interval", ]
  expect_equal(plot_data_95$QR_estimate[match(qr_data$ID, plot_data_95$ID)], qr_from_calc_function)
})

test_that("QPI-04: interval bounds are the estimate plus or minus z times the residual SD", {
  local_null_device()
  residual_sd <- get_stored_qr_models()[["baseline: 0 endpoint: 365"]]$sigma_hat
  z_by_level <- c("95" = 1.960, "80" = 1.281, "65" = 0.935)

  plot_data <- run_qr_prediction_intervals(make_qr_data())$plot_data
  for (level in names(z_by_level)) {
    level_data <- plot_data[plot_data$QR_level == paste0("QR ", level, " prediction interval"), ]
    half_width <- z_by_level[[level]] * residual_sd
    expect_equal(level_data$QR_lower, level_data$QR_estimate - half_width, info = level)
    expect_equal(level_data$QR_upper, level_data$QR_estimate + half_width, info = level)
  }
})

test_that("QPI-05: a responder is a subject whose whole interval is above zero", {
  local_null_device()
  plot_data <- run_qr_prediction_intervals(make_qr_data())$plot_data
  expect_identical(plot_data$Responder, plot_data$QR_lower > 0)

  # a responder at the strictest level (95) must also be a responder at 80 and 65
  responders_by_level <- split(plot_data$ID[plot_data$Responder], plot_data$QR_level[plot_data$Responder])
  responders_95 <- responders_by_level[["QR 95 prediction interval"]]
  responders_80 <- responders_by_level[["QR 80 prediction interval"]]
  responders_65 <- responders_by_level[["QR 65 prediction interval"]]
  expect_true(all(responders_95 %in% responders_80))
  expect_true(all(responders_80 %in% responders_65))
})

test_that("QPI-06: one named ggplot per study and level, ordered from widest interval to narrowest", {
  local_null_device()
  plots <- run_qr_prediction_intervals(make_qr_data())$plots
  expect_named(plots, paste0("S | QR ", c("95", "80", "65"), " prediction interval"))
  for (plot in plots) {
    expect_s3_class(plot, "ggplot")
  }
})

test_that("QPI-07: 'Active' is relabeled 'Treated'", {
  local_null_device()
  qr_data <- make_qr_data()
  plot_data <- run_qr_prediction_intervals(qr_data)$plot_data
  expect_identical(levels(plot_data$Active_versus_Placebo), c("Placebo", "Treated"))

  active_ids <- qr_data$ID[qr_data$Active_versus_Placebo == "Active"]
  expect_true(all(plot_data$Active_versus_Placebo[plot_data$ID %in% active_ids] == "Treated"))
  expect_true(all(plot_data$Active_versus_Placebo[!plot_data$ID %in% active_ids] == "Placebo"))
})

test_that("QPI-08: study_label restricts the output to one study", {
  local_null_device()
  result <- run_qr_prediction_intervals(make_two_study_qr_data(), study_label = "S2")
  expect_identical(unique(result$plot_data$Study_label), "S2")
  expect_equal(nrow(result$plot_data), 2 * 3)
  expect_true(all(startsWith(names(result$plots), "S2 | ")))
})

test_that("QPI-09: a study_label that is not in the data is an error", {
  local_null_device()
  expect_error(
    run_qr_prediction_intervals(make_qr_data(), study_label = "not a study"),
    regexp = "No data remained")
})

test_that("QPI-10: invalid prediction levels or y-axis limits are errors", {
  local_null_device()
  qr_data <- make_qr_data()
  expect_error(run_qr_prediction_intervals(qr_data, QR_prediction_levels = "99"), regexp = "QR_prediction_levels")
  expect_error(run_qr_prediction_intervals(qr_data, ylim = c(-1, 0, 1)), regexp = "ylim")
  expect_error(run_qr_prediction_intervals(qr_data, ylim = c("a", "b")), regexp = "ylim")
  expect_error(run_qr_prediction_intervals(qr_data, ylim = c(-Inf, 1)), regexp = "ylim")
})

test_that("QPI-11: PDF and PNG files are written and no graphics device is left open", {
  local_null_device()
  output_directory <- withr::local_tempdir()
  pdf_file   <- file.path(output_directory, "qr_plots.pdf")
  png_prefix <- file.path(output_directory, "qr_plot")
  devices_before <- count_open_devices()

  # small, low-resolution PNG files keep the test fast
  result <- run_qr_prediction_intervals(
    make_qr_data(),
    pdf_file = pdf_file, png_prefix = png_prefix,
    width = 4, height = 3, png_dpi = 50)

  expect_true(file.exists(pdf_file))
  expect_gt(file.size(pdf_file), 0)
  expect_length(result$png_files, length(result$plots))
  expect_true(all(file.exists(result$png_files)))
  expect_setequal(basename(result$png_files), paste0("qr_plot_S_QR_", c("95", "80", "65"), ".png"))
  expect_equal(count_open_devices(), devices_before)
})

test_that("QPI-12: a subject missing baseline AUC, response AUC or age is left out of the plots, with a warning naming it (fixed defect D9)", {
  local_null_device()
  for (column in c("base", "resp", "age")) {
    qr_data <- make_qr_data()
    qr_data[[column]][2] <- NA
    expect_warning(
      result <- run_qr_prediction_intervals(qr_data),
      regexp = paste0("1 of 4 observation.*left out of the plots.*`", column, "`.*Affected: p2\\."),
      info = column)
    expect_equal(nrow(result$plot_data), 3 * 3, info = column)
    expect_false("p2" %in% result$plot_data$ID, info = column)
  }
})

test_that("QPI-15: the missing-value warning reports only subjects in the selected study", {
  local_null_device()
  qr_data <- make_two_study_qr_data()
  qr_data$age[3] <- NA   # p3 is in study S2
  expect_no_warning(run_qr_prediction_intervals(qr_data, study_label = "S1"))
  expect_warning(
    run_qr_prediction_intervals(qr_data, study_label = "S2"),
    regexp = "1 of 2 .*Affected: p3\\.")
})

test_that("QPI-13: more than one study label is an error (fixed defect D17)", {
  # Previously `Study_label == study_label` recycled the two labels down the rows,
  # so only alternating rows were kept and half the subjects silently disappeared.
  local_null_device()
  for (bad_label in list(c("S1", "S2"), character(0), NA_character_, 1)) {
    expect_error(
      run_qr_prediction_intervals(make_two_study_qr_data(), study_label = bad_label),
      regexp = "`study_label` must be NULL .* or a single study label",
      info = format(bad_label))
  }
  # NULL plots every study, with every subject
  result <- run_qr_prediction_intervals(make_two_study_qr_data())
  expect_equal(nrow(result$plot_data), 4 * 3)
})

test_that("QPI-14: the text annotation can be switched off", {
  local_null_device()
  qr_data <- make_qr_data()
  plots_with_annotation <- run_qr_prediction_intervals(qr_data)$plots
  plots_without_annotation <- run_qr_prediction_intervals(
    qr_data, show_sd = FALSE, groups_to_plot = character(0))$plots

  expect_true(plot_has_text_annotation(plots_with_annotation[[1]]))
  expect_false(plot_has_text_annotation(plots_without_annotation[[1]]))
})
