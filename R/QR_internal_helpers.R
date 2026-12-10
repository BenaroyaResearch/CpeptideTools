# Internal helpers shared by calc_QR_for_baseline_and_endpoint() and make_QR_prediction_intervals().

# Fitted placebo values (the expected log response AUC under placebo) for each row of `data`.
#
# Computed directly from the stored model coefficients rather than with model.matrix():
# model.matrix() drops rows with a missing baseline AUC or age, so its output no longer lined up
# with the rows of `data` (defect D9). Plain arithmetic keeps every row, giving NA where an input
# is missing.
calc_QR_placebo_estimates <- function(data, coefs, mean_auc_baseline_colname, age_at_baseline_colname) {
  log_mean_AUC_baseline <- log(data[[mean_auc_baseline_colname]] + 1)
  age_at_baseline <- data[[age_at_baseline_colname]]

  coefs[["(Intercept)"]] +
    coefs[["log_mean_AUC_baseline"]] * log_mean_AUC_baseline +
    coefs[["Age_At_Screening"]] * age_at_baseline
}

# Warn when any row is missing a value needed for QR (baseline AUC, response AUC or age), so that
# its QR is NA. Returns, invisibly, a logical vector marking those rows.
#   function_name: name of the calling function, to start the warning
#   observation_labels: labels used to list the affected rows (row numbers or subject IDs)
#   consequence: what happens to those rows, e.g. "their QR is NA"
warn_missing_QR_inputs <- function(data, mean_auc_baseline_colname, mean_auc_response_colname,
                                   age_at_baseline_colname, function_name, observation_labels,
                                   consequence) {
  input_columns <- c(
    "baseline AUC" = mean_auc_baseline_colname,
    "response AUC" = mean_auc_response_colname,
    "age at baseline" = age_at_baseline_colname)
  missing_by_column <- vapply(input_columns, function(column) is.na(data[[column]]),
                              logical(nrow(data)))
  # vapply returns a vector rather than a matrix when there is a single row
  missing_by_column <- matrix(missing_by_column, nrow = nrow(data),
                              dimnames = list(NULL, names(input_columns)))
  row_has_missing <- rowSums(missing_by_column) > 0

  if (any(row_has_missing)) {
    count_by_column <- colSums(missing_by_column)
    count_by_column <- count_by_column[count_by_column > 0]
    column_summary <- paste0(
      names(count_by_column), " (`", input_columns[names(count_by_column)], "`) missing in ",
      count_by_column,
      collapse = ", ")

    affected_labels <- observation_labels[row_has_missing]
    max_labels_shown <- 10
    labels_shown <- paste(affected_labels[seq_len(min(length(affected_labels), max_labels_shown))],
                          collapse = ", ")
    if (length(affected_labels) > max_labels_shown) {
      labels_shown <- paste0(labels_shown, ", ... (", length(affected_labels) - max_labels_shown,
                             " more)")
    }

    warning(
      function_name, ": ", sum(row_has_missing), " of ", nrow(data),
      " observation(s) have a missing value needed for QR, so ", consequence, ". ",
      "Missing: ", column_summary, ". ",
      "Affected: ", labels_shown, ".",
      call. = FALSE)
  }

  invisible(row_has_missing)
}

# Convert a QR model visit (`baseline_date` or `current_response_time`) to the number of days used
# in the stored model names ("baseline: <days> endpoint: <days>").
#
# Accepted values (case is ignored, surrounding spaces are trimmed, and words may be separated by
# spaces or underscores):
#   - the number of days, as a number or text, optionally followed by "day(s)": 180, "180",
#     "180 days". Day values must be exact.
#   - months (3, 6, 12), weeks (13, 26, 52) or 1 year, mapped to 90, 180 and 365 days:
#     "6 months", "6 mo", "26 wks", "1 yr". The unit may follow the number without a space ("6mo").
#   - for day 0: "baseline", "study baseline", "randomization", "screening" or "day 0" (treated as
#     equivalent).
# The result must be one of `allowed_days`; anything else is an error listing what is accepted.
resolve_QR_visit_days <- function(visit, argument_name, allowed_days) {
  # approximate durations: each accepted number of months, weeks or years, and its day value
  approximate_days <- list(
    month = c("3" = 90, "6" = 180, "12" = 365),
    week = c("13" = 90, "26" = 180, "52" = 365),
    year = c("1" = 365))
  unit_spellings <- c(
    "day" = "day", "days" = "day",
    "month" = "month", "months" = "month", "mo" = "month", "mos" = "month",
    "week" = "week", "weeks" = "week", "wk" = "week", "wks" = "week",
    "year" = "year", "years" = "year", "yr" = "year", "yrs" = "year")
  day_0_names <- c("baseline", "study baseline", "randomization", "screening", "day 0")

  visit_days <- NA_real_
  if (is.numeric(visit) && length(visit) == 1 && !is.na(visit)) {
    visit_days <- visit
  } else if (is.character(visit) && length(visit) == 1 && !is.na(visit)) {
    normalized_visit <- stringr::str_squish(
      stringr::str_replace_all(stringr::str_to_lower(visit), "_", " "))
    visit_parts <- stringr::str_match(normalized_visit, "^([0-9]+) ?([a-z]*)$")

    if (normalized_visit %in% day_0_names) {
      visit_days <- 0
    } else if (!is.na(visit_parts[1, 1])) {
      visit_number <- visit_parts[1, 2]
      visit_unit <- visit_parts[1, 3]
      if (visit_unit == "" || identical(unname(unit_spellings[visit_unit]), "day")) {
        visit_days <- as.numeric(visit_number)
      } else if (visit_unit %in% names(unit_spellings)) {
        days_for_unit <- approximate_days[[unit_spellings[[visit_unit]]]]
        if (visit_number %in% names(days_for_unit)) visit_days <- days_for_unit[[visit_number]]
      }
    }
  }

  if (is.na(visit_days) || !(visit_days %in% allowed_days)) {
    stop(
      "`", argument_name, "` must be one of the stored model's visits: ",
      paste(allowed_days, collapse = ", "), " days; got ",
      if (is.character(visit)) paste0("\"", visit, "\"") else paste(format(visit), collapse = ", "),
      ". Give the number of days (e.g. 180 or \"180 days\"), months (3, 6 or 12), weeks ",
      "(13, 26 or 52) or 1 year (e.g. \"6 months\", \"26 wks\", \"1 yr\")",
      if (0 %in% allowed_days) ", or \"baseline\", \"randomization\" or \"screening\" for day 0" else "",
      ".",
      call. = FALSE)
  }
  visit_days
}

# Whether a stored QR model has every value needed: all coefficients, and (when prediction
# intervals are needed) a positive residual standard deviation.
QR_model_is_complete <- function(model, require_sigma) {
  coefficients_complete <- all(is.finite(model$coef))
  sigma_complete <- is.finite(model$sigma_hat) && model$sigma_hat > 0
  coefficients_complete && (sigma_complete || !require_sigma)
}

# Select the stored QR placebo model for a baseline visit and a response time after it, each given
# in any form accepted by resolve_QR_visit_days().
#   require_sigma: TRUE when the residual standard deviation is needed (prediction intervals);
#     the QR estimate itself needs only the coefficients.
#   models: the stored models; an argument only so tests can supply their own.
# Some baseline and response time combinations could not be fully fitted for lack of data, and are
# stored with missing values; selecting one is an error rather than returning NA QR values.
select_QR_model <- function(baseline_date, current_response_time, require_sigma = FALSE,
                            models = base_QR_models_minimal) {
  model_days <- stringr::str_match(names(models), "^baseline: ([0-9]+) endpoint: ([0-9]+)$")
  baseline_days <- resolve_QR_visit_days(
    baseline_date, "baseline_date", sort(unique(as.numeric(model_days[, 2]))))
  response_days <- resolve_QR_visit_days(
    current_response_time, "current_response_time", sort(unique(as.numeric(model_days[, 3]))))

  model_lookup_key <- paste0("baseline: ", baseline_days, " endpoint: ", response_days)
  if (!model_lookup_key %in% names(models)) {
    stop(paste0(
      "No model found for '", model_lookup_key, "'.\n",
      "Available models: ", paste(names(models), collapse = "; ")
    ))
  }
  selected_model <- models[[model_lookup_key]]

  if (!QR_model_is_complete(selected_model, require_sigma)) {
    # plain-language names for the stored model's values
    value_labels <- c(
      "(Intercept)" = "intercept",
      "log_mean_AUC_baseline" = "baseline AUC coefficient",
      "Age_At_Screening" = "age coefficient")
    missing_coefficients <- names(selected_model$coef)[!is.finite(selected_model$coef)]
    missing_values <- c(
      ifelse(missing_coefficients %in% names(value_labels),
             value_labels[missing_coefficients], missing_coefficients),
      if (require_sigma && !(is.finite(selected_model$sigma_hat) && selected_model$sigma_hat > 0))
        "residual standard deviation (needed for prediction intervals)")

    # complete timings, grouped by baseline, e.g. "baseline 0 days: response 90, 180, 365 days"
    model_is_complete <- vapply(models, QR_model_is_complete, logical(1), require_sigma = require_sigma)
    complete_baselines <- as.numeric(model_days[model_is_complete, 2])
    complete_responses <- as.numeric(model_days[model_is_complete, 3])
    complete_timings <- vapply(
      sort(unique(complete_baselines)),
      function(baseline) paste0(
        "baseline ", baseline, " days: response ",
        paste(sort(complete_responses[complete_baselines == baseline]), collapse = ", "), " days"),
      character(1))

    stop(
      "The stored QR model for a baseline at ", baseline_days, " days and a response ",
      response_days, " days after baseline could not be fully estimated (too little data), so it ",
      "does not allow QR ", if (require_sigma) "prediction intervals " else "",
      "for that timing. Missing: ", paste(missing_values, collapse = ", "), ". ",
      "Timings with complete models: ", paste(complete_timings, collapse = "; "), ".",
      call. = FALSE)
  }
  selected_model
}
