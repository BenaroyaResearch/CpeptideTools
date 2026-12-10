# Shared fixtures and helpers for the CpeptideTools test suite.
#
# All data here are small, synthetic, and hand-checkable. Nothing is real subject data.
# Test names start with an identifier (for example "AUC-11") that matches the test design document.
# Tests marked "[known defect Dn]" assert the intended behavior and fail until the function is fixed.

# ---- mixed-meal tolerance test (MMTT) data ---------------------------------------------------

# Two visits, with a draw 10 minutes before the meal ("pep_10") and a 4-hour tail.
# Hand-calculated trapezoidal area under the curve (AUC):
#   visit 1, 2-hour: 22.5 + 37.5 + 105 + 105 + 75 = 345;   4-hour: 345 + 90 + 60 = 495
#   visit 2, 2-hour: 37.5 + 45 + 120 + 90 + 45 = 337.5;    4-hour: 337.5 + 60 + 60 = 457.5
make_mmtt_wide <- function() {
  data.frame(
    id     = c(1, 2),
    pep_10 = c(1, 1),
    pep0   = c(1, 3),
    pep15  = c(2, 2),
    pep30  = c(3, 4),
    pep60  = c(4, 4),
    pep90  = c(3, 2),
    pep120 = c(2, 1),
    pep180 = c(1, 1),
    pep240 = c(1, 1)
  )
}

auc_2_hour_expected <- c(345, 337.5)
auc_4_hour_expected <- c(495, 457.5)

# The same data in long format (one row per visit per timepoint), without the pre-meal draw.
make_mmtt_long <- function(pep_colname = "pep", timepoint_colname = "timepoint") {
  mmtt_wide <- make_mmtt_wide()
  timepoint_minutes <- c(0, 15, 30, 60, 90, 120, 180, 240)
  mmtt_long <- data.frame(
    id        = rep(mmtt_wide$id, times = length(timepoint_minutes)),
    timepoint = rep(timepoint_minutes, each = nrow(mmtt_wide)),
    pep       = unlist(mmtt_wide[, paste0("pep", timepoint_minutes)], use.names = FALSE)
  )
  colnames(mmtt_long) <- c("id", timepoint_colname, pep_colname)
  mmtt_long
}

# ---- quantitative response (QR) data ---------------------------------------------------------

make_qr_data <- function() {
  data.frame(
    ID                    = paste0("p", 1:4),
    Study_label           = "S",
    Active_versus_Placebo = c("Active", "Placebo", "Active", "Placebo"),
    base                  = c(0.5, 0.8, 1.0, 0.6),
    resp                  = c(0.4, 0.9, 0.7, 0.2),
    age                   = c(10, 20, 15, 12),
    stringsAsFactors      = FALSE
  )
}

# The pre-fitted placebo models stored inside the package.
get_stored_qr_models <- function() {
  get("base_QR_models_minimal", envir = asNamespace("CpeptideTools"))
}

# ---- visit data for prev_visit_at_threshold ---------------------------------------------------

make_visits <- function() {
  data.frame(
    subject          = c("a", "a", "a", "b", "b"),
    visit            = c(1, 2, 3, 1, 2),
    auc              = c(5, 0.1, 3, 5, 5),
    stringsAsFactors = FALSE
  )
}

# ---- data for calc_Cpeptide_rates --------------------------------------------------------------

# Subjects with exactly linear AUC over four visits, so slopes and intercepts are known exactly.
make_rates_linear <- function(subject_ids = c("A", "B", "C")) {
  true_intercepts <- c(1, 2, 3)
  true_slopes     <- c(-0.001, -0.002, -0.003)
  visit_days      <- c(0, 100, 200, 300)

  rates_linear <- data.frame(
    subject          = rep(subject_ids, each = length(visit_days)),
    day              = rep(visit_days, times = length(subject_ids)),
    stringsAsFactors = FALSE
  )
  subject_index <- match(rates_linear$subject, subject_ids)
  rates_linear$auc <- true_intercepts[subject_index] + true_slopes[subject_index] * rates_linear$day
  rates_linear
}

rates_linear_true_slopes     <- c(-0.001, -0.002, -0.003)
rates_linear_true_intercepts <- c(1, 2, 3)

# 30 subjects in 2 groups with noisy linear decline. "placebo" declines faster than "treated".
make_rates_simulated <- function() {
  withr::local_seed(20240101)
  n_subjects <- 30
  visit_days <- c(0, 90, 180, 270, 360)

  subjects <- data.frame(
    subject          = sprintf("subj%02d", seq_len(n_subjects)),
    arm              = rep(c("placebo", "treated"), each = n_subjects / 2),
    stringsAsFactors = FALSE
  )
  subjects$true_intercept <- rnorm(n_subjects, mean = 0, sd = 0.3)
  subjects$true_slope <-
    ifelse(subjects$arm == "placebo", -0.003, -0.001) + rnorm(n_subjects, mean = 0, sd = 0.0008)

  rates_simulated <- merge(subjects, data.frame(day = visit_days))
  rates_simulated <- rates_simulated[order(rates_simulated$subject, rates_simulated$day), ]
  rates_simulated$auc <-
    rates_simulated$true_intercept +
    rates_simulated$true_slope * rates_simulated$day +
    rnorm(nrow(rates_simulated), mean = 0, sd = 0.05)
  rownames(rates_simulated) <- NULL
  rates_simulated
}

# ---- oral glucose tolerance test (OGTT) data for plotting --------------------------------------

# 3 patients x 2 draw dates x 5 timepoints = 30 rows.
make_ogtt_long <- function(patient_ids = c("a", "b", "c")) {
  ogtt_long <- expand.grid(
    pid              = patient_ids,
    DRAW_DT          = c("2020-01-01", "2020-07-01"),
    time_numeric     = c(0, 30, 60, 90, 120),
    stringsAsFactors = FALSE
  )
  ogtt_long$ogtt_type <- "C-peptide"
  # deterministic values, no random numbers needed
  ogtt_long$Ogtt_data <- 0.5 + (seq_len(nrow(ogtt_long)) %% 7) / 10
  ogtt_long
}

# ---- helpers ---------------------------------------------------------------------------------

# Open a graphics device that draws nowhere, and close it when the calling test finishes.
# Both plotting functions print() their plots; without this, tests would write a stray Rplots.pdf.
local_null_device <- function(test_environment = parent.frame()) {
  grDevices::pdf(NULL)
  null_device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(null_device), envir = test_environment)
  invisible(null_device)
}

count_open_devices <- function() {
  length(grDevices::dev.list())
}

# Run an expression and report whether it signalled an error or a warning.
signals_error_or_warning <- function(expression_to_run) {
  tryCatch(
    {
      force(expression_to_run)
      FALSE
    },
    warning = function(w) TRUE,
    error   = function(e) TRUE
  )
}
