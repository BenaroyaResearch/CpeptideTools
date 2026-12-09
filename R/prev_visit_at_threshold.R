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
#' @param threshold numeric, the threshold C-peptide AUC value. Values at or below this level will be treated as sub-threshold.
#' @param identifier_colname character or numeric, the column containing the subject identifiers. By default it uses "subject".
#' @param sort_colname character or numeric, the column on which each subject's visits should be sorted. This should be either numeric, date, or character that will be sorted consistently by dplyr::arrange(). If set to NULL, rows for each subject will be assumed to be in the desired order. By default it uses "visit".
#' @param auc_colname character or numeric, the column containing the C-peptide AUC values. By default it uses "auc".
#' @export
#' @return a logical vector, with each element corresponding to a row of the input data frame; contains TRUE if the subject already had C-peptide AUC at or below the threshold at prior visits, and FALSE otherwise.
#' @usage
#' prev_visit_at_threshold(
#'   cpeptide_auc_data, threshold,
#'   identifier_colname = "subject", sort_colname = "visit",
#'   auc_colname = "auc")
prev_visit_at_threshold <-
  function(cpeptide_auc_data, threshold,
           identifier_colname = "subject", sort_colname = "visit",
           auc_colname = "auc",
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
    
    for (id.tmp in unique(cpeptide_auc_data[[identifier_colname]])) {
      rows.tmp <- which(cpeptide_auc_data[[identifier_colname]] == id.tmp)
      if (length(rows.tmp) > 1) {
        for (i in 2:length(rows.tmp)) {
          cpeptide_auc_data$prev_visit_at_threshold[rows.tmp[i]] <-
            cpeptide_auc_data$prev_visit_at_threshold[rows.tmp[i - 1]] |
            (!is.na(cpeptide_auc_data[rows.tmp[i - 1], auc_colname, drop = TRUE]) &
               (cpeptide_auc_data[rows.tmp[i - 1], auc_colname, drop = TRUE] <= threshold))
        }
      }
    }
    
    cpeptide_auc_data <-
      dplyr::arrange(cpeptide_auc_data, orig_row)

    cpeptide_auc_data$prev_visit_at_threshold
  }
