# Fit only the "independent" model and return the rates table, ordered to match `subject_ids`.
get_independent_rates <- function(rates_data, subject_ids, ...) {
  rates <- calc_Cpeptide_rates(
    rates_data, model_type = "independent", time_colname = "day", ...)$independent$rates
  rates[match(as.character(subject_ids), as.character(rates$subject)), ]
}

expect_linear_rates_recovered <- function(rates) {
  expect_equal(rates$slope, rates_linear_true_slopes, tolerance = 1e-8)
  expect_equal(rates$intercept, rates_linear_true_intercepts, tolerance = 1e-8)
}

# ---- "independent" model ------------------------------------------------------------------------

test_that("RAT-01: exact slopes and intercepts are recovered from perfectly linear data", {
  rates <- get_independent_rates(make_rates_linear(), c("A", "B", "C"))
  expect_linear_rates_recovered(rates)
})

test_that("RAT-02: the result is a list per model type, each with a model and a rates table", {
  result <- calc_Cpeptide_rates(make_rates_linear(), model_type = "independent", time_colname = "day")
  expect_named(result, "independent")
  expect_named(result$independent, c("model", "rates"))
  expect_s3_class(result$independent$model, "lm")
  expect_named(result$independent$rates, c("subject", "slope", "intercept"))
  expect_equal(nrow(result$independent$rates), 3)
})

test_that("RAT-03: slopes are in units of the time column; intercepts do not depend on it", {
  rates_in_days <- make_rates_linear()
  rates_in_years <- rates_in_days
  rates_in_years$day <- rates_in_days$day / 365.25

  result_days  <- get_independent_rates(rates_in_days, c("A", "B", "C"))
  result_years <- get_independent_rates(rates_in_years, c("A", "B", "C"))
  expect_equal(result_years$slope, result_days$slope * 365.25, tolerance = 1e-8)
  expect_equal(result_years$intercept, result_days$intercept, tolerance = 1e-8)
})

test_that("RAT-04: subjects without enough data get NA, and the others are unaffected", {
  rates_data <- rbind(
    make_rates_linear(),
    # subject D has a single visit; subject E has no measured AUC
    data.frame(subject = "D", day = 0, auc = 1.5),
    data.frame(subject = "E", day = c(0, 100), auc = c(NA, NA)))

  rates <- get_independent_rates(rates_data, c("A", "B", "C", "D", "E"))
  expect_equal(rates$slope[1:3], rates_linear_true_slopes, tolerance = 1e-8)
  expect_true(all(is.na(rates$slope[4:5])))
  expect_true(all(is.na(rates$intercept[4:5])))
})

test_that("RAT-05: an identifier contained in another identifier still gets rates (fixed defect D11)", {
  subject_ids <- c("S1", "S10", "S2")
  rates <- get_independent_rates(make_rates_linear(subject_ids), subject_ids)
  expect_linear_rates_recovered(rates)
})

test_that("RAT-06: numeric identifiers are coerced with a warning and all get rates (fixed defect D11)", {
  subject_ids <- c(1, 10, 2)
  rates_data <- make_rates_linear(subject_ids)
  expect_warning(
    rates <- get_independent_rates(rates_data, subject_ids),
    regexp = "numeric")
  expect_linear_rates_recovered(rates)
})

test_that("RAT-07: a factor identifier column works (fixed defect D11)", {
  rates_data <- make_rates_linear()
  rates_data$subject <- factor(rates_data$subject)
  rates <- get_independent_rates(rates_data, c("A", "B", "C"))
  expect_linear_rates_recovered(rates)
})

test_that("RAT-08: identifiers with punctuation work (fixed defect D11)", {
  subject_ids <- c("A.1", "A-1", "(1)")
  rates <- get_independent_rates(make_rates_linear(subject_ids), subject_ids)
  expect_linear_rates_recovered(rates)
})

test_that("RAT-16: rates follow the subject, whatever the order of rows or factor levels", {
  # factor levels in reverse of the data order, an unused level, and rows shuffled
  subject_ids <- c("S1", "S10", "S2")
  rates_data <- make_rates_linear(subject_ids)
  rates_data$subject <- factor(rates_data$subject, levels = c("unused", "S2", "S10", "S1"))
  rates_data <- rates_data[c(7, 1, 12, 4, 9, 2, 11, 5, 3, 10, 6, 8), ]
  rates <- get_independent_rates(rates_data, subject_ids)
  expect_linear_rates_recovered(rates)
  expect_false("unused" %in% as.character(
    calc_Cpeptide_rates(rates_data, model_type = "independent", time_colname = "day")$independent$rates$subject))
})

test_that("RAT-17: a single-visit subject whose identifier is contained in another's gets NA, not the other's rates", {
  rates_data <- rbind(
    make_rates_linear(c("S10", "S2", "S3")),
    data.frame(subject = "S1", day = 0, auc = 5))
  rates <- get_independent_rates(rates_data, c("S10", "S2", "S3", "S1"))
  expect_equal(rates$slope[1:3], rates_linear_true_slopes, tolerance = 1e-8)
  expect_true(is.na(rates$slope[4]))
  expect_true(is.na(rates$intercept[4]))
})

test_that("RAT-15: columns can be given by number", {
  rates <- calc_Cpeptide_rates(
    make_rates_linear(), model_type = "independent",
    identifier_colname = 1, time_colname = 2, auc_colname = 3)$independent$rates
  expect_linear_rates_recovered(rates[match(c("A", "B", "C"), rates$subject), ])
})

# ---- mixed-effects models -----------------------------------------------------------------------

test_that("RAT-09: 'random_effect' slopes match a direct lme4 fit on the same data", {
  rates_simulated <- make_rates_simulated()
  rates <- calc_Cpeptide_rates(
    rates_simulated, model_type = "random_effect", time_colname = "day")$random_effect$rates

  # the function divides time by its standard deviation before fitting, then converts slopes back
  day_sd <- sd(rates_simulated$day)
  rates_simulated$day_scaled <- rates_simulated$day / day_sd
  direct_fit <- lme4::lmer(
    auc ~ 1 + (1 | subject) + day_scaled + (day_scaled - 1 | subject),
    data = rates_simulated)
  direct_coefficients <- coef(direct_fit)$subject

  expect_equal(
    rates$slope,
    direct_coefficients[rates$subject, "day_scaled"] / day_sd,
    tolerance = 1e-6)
  expect_equal(
    rates$intercept,
    direct_coefficients[rates$subject, "(Intercept)"],
    tolerance = 1e-6)
})

test_that("RAT-10: 'random_effect' slopes track the simulated slopes", {
  rates_simulated <- make_rates_simulated()
  rates <- calc_Cpeptide_rates(
    rates_simulated, model_type = "random_effect", time_colname = "day")$random_effect$rates

  true_slopes <- rates_simulated$true_slope[match(rates$subject, rates_simulated$subject)]
  expect_gt(cor(rates$slope, true_slopes), 0.9)
})

test_that("RAT-11: 'grouped_random_effect' reports the group and separates the groups' slopes", {
  rates_simulated <- make_rates_simulated()
  rates <- calc_Cpeptide_rates(
    rates_simulated, model_type = "grouped_random_effect",
    time_colname = "day", group_colname = "arm")$grouped_random_effect$rates

  expect_named(rates, c("subject", "arm", "slope", "intercept"))
  expect_equal(nrow(rates), 30)
  expect_false(anyNA(rates$slope))

  # simulated mean slopes: placebo -0.003, treated -0.001
  mean_slope_by_arm <- tapply(rates$slope, rates$arm, mean)
  expect_equal(mean_slope_by_arm[["placebo"]], -0.003, tolerance = 0.2)
  expect_equal(mean_slope_by_arm[["treated"]], -0.001, tolerance = 0.2)
})

test_that("RAT-12: the default fits the independent and random effect models", {
  result <- calc_Cpeptide_rates(make_rates_simulated(), time_colname = "day")
  expect_named(result, c("independent", "random_effect"))
  expect_s4_class(result$random_effect$model, "lmerMod")
})

# ---- argument checks ----------------------------------------------------------------------------

test_that("RAT-13: 'grouped_random_effect' without a valid group_colname is an informative error (fixed defect D12)", {
  expect_error(
    calc_Cpeptide_rates(
      make_rates_simulated(), model_type = "grouped_random_effect", time_colname = "day"),
    regexp = "grouped_random_effect.*needs `group_colname`")
  expect_error(
    calc_Cpeptide_rates(
      make_rates_simulated(), model_type = "grouped_random_effect", time_colname = "day",
      group_colname = "treatment_arm"),
    regexp = "`group_colname` is \"treatment_arm\", which is not a column.*Columns of")
  # group_colname is not needed by the other models
  expect_no_error(
    calc_Cpeptide_rates(make_rates_linear(), model_type = "independent", time_colname = "day"))
})

test_that("RAT-14: an unrecognized model_type is an error", {
  expect_error(
    calc_Cpeptide_rates(make_rates_linear(), model_type = "bayesian", time_colname = "day"))
})
