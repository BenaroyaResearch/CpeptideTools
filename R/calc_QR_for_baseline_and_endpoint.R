#' Calculate quantitative response (QR) values for a given baseline and endpoint
#'
#' This function computes quantitative response (QR) estimates for each subject
#' by comparing their observed log-transformed AUC response to a fitted placebo trajectory.
#' A positive QR value indicates the subject's response exceeded what would be expected
#' under placebo, suggesting a treatment effect. The placebo trajectory is estimated from 
#' a pre-fitted linear model stored in the package's internal \code{base_QR_models_minimal} 
#' object, selected by the combination of baseline visit and response timepoint.
#'
#' @param data_to_add_QR_values_to data frame containing subject-level data, including AUC
#'   values at baseline and the response timepoint, and age at baseline. The QR columns will
#'   be appended to this data frame and returned.
#' @param current_response_time numeric or character, the response (endpoint) time, measured from
#'   \code{baseline_date} (not from the start of the study), used to select the pre-fitted model.
#'   Stored models have response times of 90, 180 and 365 days after baseline. Give the number of
#'   days (e.g. \code{365}, \code{"365"} or \code{"365 days"}; must be exact), months (3, 6 or 12),
#'   weeks (13, 26 or 52) or 1 year, e.g. \code{"12 months"}, \code{"52 wks"} or \code{"1 yr"}.
#'   Units may be abbreviated ("mo", "mos", "wk", "wks", "yr", "yrs"); case is ignored.
#' @param baseline_date numeric or character, the baseline visit used to select the pre-fitted
#'   model. Stored models have baselines at 0, 180 and 365 days. Accepts the same forms as
#'   \code{current_response_time}; day 0 may also be given as \code{"baseline"},
#'   \code{"study baseline"}, \code{"randomization"}, \code{"screening"} or \code{"day 0"}, which
#'   are treated as equivalent.
#'   Some combinations of baseline and response time could not be fully estimated for lack of
#'   data (currently a baseline of 365 days with a response 90 days later); choosing one is an
#'   error listing the combinations available.
#' @param mean_auc_baseline_colname character, the name of the column in \code{data_to_add_QR_values_to}
#'   containing the mean AUC value at baseline.
#' @param mean_auc_response_colname character, the name of the column in \code{data_to_add_QR_values_to}
#'   containing the mean AUC value at the response timepoint.
#' @param age_at_baseline_colname character, the name of the column in \code{data_to_add_QR_values_to}
#'   containing the subject's age at baseline.
#' @details A subject missing any of baseline AUC, response AUC or age gets a QR of \code{NA}, and the
#'   function gives a warning listing how many values are missing in each column and which rows are
#'   affected. Other subjects are unaffected.
#' @param mean_auc_baseline_col Deprecated; use \code{mean_auc_baseline_colname} instead. Giving both is an error.
#' @param mean_auc_response_col Deprecated; use \code{mean_auc_response_colname} instead. Giving both is an error.
#' @param age_at_baseline_col Deprecated; use \code{age_at_baseline_colname} instead. Giving both is an error.
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @export
#' @return the input data frame with four additional columns appended: \code{log_mean_AUC_baseline}
#'   (log-transformed baseline AUC), \code{log_mean_AUC_response} (log-transformed response AUC),
#'   \code{lm_placebo_estimates} (fitted placebo trajectory from the pre-fitted model), and
#'   \code{QR} (the quantitative response estimate, i.e. the difference between the subject's
#'   observed log-transformed AUC response and the fitted placebo estimate; positive values
#'   indicate a response exceeding placebo expectation).
#' @usage
#' calc_QR_for_baseline_and_endpoint(
#'   data_to_add_QR_values_to,
#'   current_response_time,
#'   baseline_date,
#'   mean_auc_baseline_colname,
#'   mean_auc_response_colname,
#'   age_at_baseline_colname,
#'   mean_auc_baseline_col = NULL,
#'   mean_auc_response_col = NULL,
#'   age_at_baseline_col = NULL)
#' @export
calc_QR_for_baseline_and_endpoint <- function(data_to_add_QR_values_to,
                                              current_response_time,
                                              baseline_date,
                                              mean_auc_baseline_colname,
                                              mean_auc_response_colname,
                                              age_at_baseline_colname,
                                              # deprecated names, kept for now
                                              mean_auc_baseline_col = NULL,
                                              mean_auc_response_col = NULL,
                                              age_at_baseline_col = NULL) {
  
  # accept the deprecated argument names (before the rename to _colname), with a warning
  mean_auc_baseline_colname <- resolve_renamed_argument(
    mean_auc_baseline_colname, !missing(mean_auc_baseline_colname), mean_auc_baseline_col, !missing(mean_auc_baseline_col),
    "mean_auc_baseline_colname", "mean_auc_baseline_col", "calc_QR_for_baseline_and_endpoint")
  mean_auc_response_colname <- resolve_renamed_argument(
    mean_auc_response_colname, !missing(mean_auc_response_colname), mean_auc_response_col, !missing(mean_auc_response_col),
    "mean_auc_response_colname", "mean_auc_response_col", "calc_QR_for_baseline_and_endpoint")
  age_at_baseline_colname <- resolve_renamed_argument(
    age_at_baseline_colname, !missing(age_at_baseline_colname), age_at_baseline_col, !missing(age_at_baseline_col),
    "age_at_baseline_colname", "age_at_baseline_col", "calc_QR_for_baseline_and_endpoint")

  # baseline_date and current_response_time may be given as days or as text such as "6 months"
  selected_model <- select_QR_model(baseline_date, current_response_time)
  coefs          <- selected_model$coef
  
  # Fitted placebo values; NA where baseline AUC or age is missing
  fitted_placebo_vals <- calc_QR_placebo_estimates(
    data_to_add_QR_values_to, coefs, mean_auc_baseline_colname, age_at_baseline_colname)

  # A missing baseline AUC, response AUC or age gives NA QR for that row; say so
  warn_missing_QR_inputs(
    data_to_add_QR_values_to, mean_auc_baseline_colname, mean_auc_response_colname, age_at_baseline_colname,
    function_name = "calc_QR_for_baseline_and_endpoint",
    observation_labels = paste("row", seq_len(nrow(data_to_add_QR_values_to))),
    consequence = "their QR is NA")

  data_to_add_QR_values_to %>%
    dplyr::mutate(
      log_mean_AUC_baseline = log(.data[[mean_auc_baseline_colname]] + 1),
      log_mean_AUC_response = log(.data[[mean_auc_response_colname]] + 1),
      lm_placebo_estimates  = fitted_placebo_vals,
      QR                    = log_mean_AUC_response - lm_placebo_estimates
    )
}

