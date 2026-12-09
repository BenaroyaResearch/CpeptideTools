# Internal helpers shared by calc_QR_for_baseline_and_endpoint() and make_QR_prediction_intervals().

# Fitted placebo values (the expected log response AUC under placebo) for each row of `data`.
#
# Computed directly from the stored model coefficients rather than with model.matrix():
# model.matrix() drops rows with a missing baseline AUC or age, so its output no longer lined up
# with the rows of `data` (defect D9). Plain arithmetic keeps every row, giving NA where an input
# is missing.
calc_QR_placebo_estimates <- function(data, coefs, mean_auc_baseline_col, age_at_baseline_col) {
  log_mean_AUC_baseline <- log(data[[mean_auc_baseline_col]] + 1)
  age_at_baseline <- data[[age_at_baseline_col]]

  coefs[["(Intercept)"]] +
    coefs[["log_mean_AUC_baseline"]] * log_mean_AUC_baseline +
    coefs[["Age_At_Screening"]] * age_at_baseline
}

# Warn when any row is missing a value needed for QR (baseline AUC, response AUC or age), so that
# its QR is NA. Returns, invisibly, a logical vector marking those rows.
#   function_name: name of the calling function, to start the warning
#   observation_labels: labels used to list the affected rows (row numbers or subject IDs)
#   consequence: what happens to those rows, e.g. "their QR is NA"
warn_missing_QR_inputs <- function(data, mean_auc_baseline_col, mean_auc_response_col,
                                   age_at_baseline_col, function_name, observation_labels,
                                   consequence) {
  input_columns <- c(
    "baseline AUC" = mean_auc_baseline_col,
    "response AUC" = mean_auc_response_col,
    "age at baseline" = age_at_baseline_col)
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
