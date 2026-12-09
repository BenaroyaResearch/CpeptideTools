#' Determine which visits for any subject occur after C-peptide AUC has reached the detection limit
#'
#' This function determines which visits (if any) for each subject occur after that subject's
#' C-peptide AUC has reached the detection limit. This function is intended to be used to filter
#' out such visits, to prevent violations of the linearity assumption in the model fitting for
#' slope estimation. For AUC values, it's assumed that the AUC has reached the detection limit
#' when means the C-peptide levels for each timepoint in the MMTT or OGTT are at the detection 
#' limit; the AUC detection limit should be calculated as such. As input, the
#' function takes a data frame of C-peptide values, with subject identifiers and a date or visit
#' column on which to sort the visits. Note that visits will be sorted blindly, so character visit
#' names (e.g. Day 1, Week 1, Month 2) should be used with EXTREME CAUTION! Numeric, date, or
#' factor visit values are strongly preferred.
#' @param cpeptide_auc_data data frame containing the C-peptide data. Should contain a unique subject identifer, a column for sorting visits, and the C-peptide AUC data. Each row should be a single visit.
#' @param threshold numeric, a single number: the threshold C-peptide AUC value. Values at or below this level (allowing for \code{tolerance}) will be treated as sub-threshold.
#' @param identifier_colname character or numeric, the column containing the subject identifiers. By default it uses "subject".
#' @param sort_colname character or numeric, the column on which each subject's visits should be sorted. This should be either numeric, date, or character that will be sorted consistently by dplyr::arrange(). If set to NULL, rows for each subject will be assumed to be in the desired order. By default it uses "visit".
#' @param auc_colname character or numeric, the column containing the C-peptide AUC values. By default it uses "auc".
#' @param tolerance numeric, a single number of 0 or more: how far above \code{threshold} an AUC value may be and still count as at the threshold, i.e. a value is sub-threshold if it is at most \code{threshold + tolerance}. The default, \code{sqrt(.Machine$double.eps) * abs(threshold)} (about 1.5e-8 of the threshold), absorbs floating-point error only: an AUC at the detection limit, computed by a different route from the threshold (e.g. from timepoint values converted one at a time), can differ from it in the last digits of the stored number. It does not cover values that were rounded in the source data; for those, set \code{tolerance} to the size of the rounding (e.g. \code{tolerance = 2e-6}). Use \code{tolerance = 0} for an exact comparison.
#' @param identifier_column Deprecated; use \code{identifier_colname} instead. Giving both is an error.
#' @param sort_column Deprecated; use \code{sort_colname} instead. Giving both is an error.
#' @param auc_column Deprecated; use \code{auc_colname} instead. Giving both is an error.
#' @details An AUC value just above \code{threshold + tolerance}, but within 0.1\% of the threshold above it, may be a detection-limit value that was rounded in the source data. If any such value would affect the result (i.e. it is not the subject's last visit), the function gives a warning with the number of values, how far above the threshold they are, and a \code{tolerance} that would cover them. Such values are still treated as above the threshold.
#' @export
#' @return a logical vector, with each element corresponding to a row of the input data frame; contains TRUE if the subject already had C-peptide AUC at or below the threshold at prior visits, and FALSE otherwise.
#' @usage
#' prev_visit_at_threshold(
#'   cpeptide_auc_data, threshold,
#'   identifier_colname = "subject", sort_colname = "visit",
#'   auc_colname = "auc",
#'   tolerance = sqrt(.Machine$double.eps) * abs(threshold),
#'   identifier_column = NULL, sort_column = NULL, auc_column = NULL)
prev_visit_at_threshold <-
  function(cpeptide_auc_data, threshold,
           identifier_colname = "subject", sort_colname = "visit",
           auc_colname = "auc",
           tolerance = sqrt(.Machine$double.eps) * abs(threshold),
           # deprecated names, kept for now
           identifier_column = NULL, sort_column = NULL, auc_column = NULL) {
    
    # accept the deprecated argument names (before the rename to _colname), with a warning
    identifier_colname <- resolve_renamed_argument(
      identifier_colname, !missing(identifier_colname), identifier_column, !missing(identifier_column),
      "identifier_colname", "identifier_column", "prev_visit_at_threshold")
    sort_colname <- resolve_renamed_argument(
      sort_colname, !missing(sort_colname), sort_column, !missing(sort_column),
      "sort_colname", "sort_column", "prev_visit_at_threshold")
    auc_colname <- resolve_renamed_argument(
      auc_colname, !missing(auc_colname), auc_column, !missing(auc_column),
      "auc_colname", "auc_column", "prev_visit_at_threshold")

    # threshold must be one number: a vector would be recycled in the comparison below, and text
    # would be compared alphabetically ("1" <= "0.5" is FALSE, "0.003" <= "0.5" is TRUE)
    checkmate::assert_number(threshold, finite = TRUE)
    checkmate::assert_number(tolerance, lower = 0, finite = TRUE)
    # AUC values a little above the tolerance, but within this fraction of the threshold, are
    # reported in a warning: they may be detection-limit values rounded in the source data
    near_threshold_fraction <- 0.001
    sub_threshold_limit <- threshold + tolerance
    near_threshold_limit <- threshold + near_threshold_fraction * abs(threshold)

    # convert column numbers to names (necessary for dplyr functions), and check that each exists
    identifier_colname <- resolve_column_name(
      cpeptide_auc_data, identifier_colname, "identifier_colname", "cpeptide_auc_data")
    # sort_colname = NULL means the rows are already in visit order, so there is nothing to check
    if (!is.null(sort_colname)) {
      sort_colname <- resolve_column_name(
        cpeptide_auc_data, sort_colname, "sort_colname", "cpeptide_auc_data")
    }
    auc_colname <- resolve_column_name(
      cpeptide_auc_data, auc_colname, "auc_colname", "cpeptide_auc_data")
    
    cpeptide_auc_data$orig_row <- 1:nrow(cpeptide_auc_data)
    
    if (!is.null(sort_colname))
      cpeptide_auc_data <- dplyr::arrange(cpeptide_auc_data, !!rlang::sym(sort_colname))

    cpeptide_auc_data$prev_visit_at_threshold <- FALSE
    # AUC values just above the tolerance that would have changed later visits' flags
    near_threshold_values <- numeric(0)
    
    for (id.tmp in unique(cpeptide_auc_data[[identifier_colname]])) {
      rows.tmp <- which(cpeptide_auc_data[[identifier_colname]] == id.tmp)
      if (length(rows.tmp) > 1) {
        for (i in 2:length(rows.tmp)) {
          previous_auc <- cpeptide_auc_data[rows.tmp[i - 1], auc_colname, drop = TRUE]
          previous_auc_at_threshold <- !is.na(previous_auc) & previous_auc <= sub_threshold_limit
          cpeptide_auc_data$prev_visit_at_threshold[rows.tmp[i]] <-
            cpeptide_auc_data$prev_visit_at_threshold[rows.tmp[i - 1]] | previous_auc_at_threshold
          if (!is.na(previous_auc) && previous_auc > sub_threshold_limit &&
              previous_auc <= near_threshold_limit) {
            near_threshold_values <- c(near_threshold_values, previous_auc)
          }
        }
      }
    }
    
    if (length(near_threshold_values) > 0) {
      amounts_above <- near_threshold_values - threshold
      # a tolerance that covers them, rounded up to 2 significant digits; the small margin keeps
      # the largest value from landing exactly on threshold + tolerance, where floating-point error
      # could put it just outside again
      rounding_step <- 10^(floor(log10(max(amounts_above))) - 1)
      suggested_tolerance <-
        ceiling(max(amounts_above) * (1 + 1e-6) / rounding_step) * rounding_step
      warning(
        "prev_visit_at_threshold: ", length(near_threshold_values), " AUC value(s) were just above ",
        "`threshold` (", signif(threshold, 6), "), by ",
        if (signif(min(amounts_above), 2) == signif(max(amounts_above), 2)) {
          signif(max(amounts_above), 2)
        } else {
          paste(signif(min(amounts_above), 2), "to", signif(max(amounts_above), 2))
        },
        " (at most ", signif(100 * max(amounts_above) / abs(threshold), 2), "% of the threshold), ",
        "more than `tolerance` (", signif(tolerance, 2), "), so they were treated as above the ",
        "threshold. If they are detection-limit values that were rounded in the source data, set ",
        "`tolerance` to cover them, e.g. tolerance = ", format(suggested_tolerance), ".",
        call. = FALSE)
    }
    
    cpeptide_auc_data <-
      dplyr::arrange(cpeptide_auc_data, orig_row)

    cpeptide_auc_data$prev_visit_at_threshold
  }
