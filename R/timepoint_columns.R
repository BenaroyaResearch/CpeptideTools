# Internal helper shared by calc_AUC() and plot_test_curves_by_subject() for wide-format data,
# where each MMTT or OGTT timepoint is its own column.

# Find the timepoint columns among `column_names` and read their minute values.
#
# A timepoint column name is exactly the prefix, an optional separator, and the minute value, e.g.
# "pep0" or "pep120". A separator ("_", ".", "-" or "m") marks a draw before time 0: "pep_10",
# "pep.10", "pep-10" and "pepm10" are all -10 minutes. A column that starts with the prefix and ends
# in a digit, but is not in that form, is an error rather than being silently included or ignored.
#
#   prefix: the column-name prefix (e.g. "pep")
#   function_name: the calling function, to start error messages
#   check_order: if TRUE, check the column order for signs that a separator was not meant as a
#     minus sign: a column read as before 0 minutes (e.g. "pep_15", -15) must not come after a
#     column at 0 minutes or later (e.g. "pep0" or "pep_0"), and no minute value may be repeated
#     (e.g. "pep_0" and "pep0"). Columns are otherwise allowed in any order.
#
# Returns a data frame with one row per timepoint column, in the order found: timepoint_col (the
# column name) and timepoint_val (the minutes).
find_timepoint_columns <- function(column_names, prefix, function_name, check_order = TRUE) {
  prefix_pattern <- stringr::str_escape(prefix)
  timepoint_column_pattern <- paste0("^", prefix_pattern, "([_.m-]?)([0-9]+)$")

  possible_timepoint_columns <-
    stringr::str_subset(column_names, paste0("^", prefix_pattern, ".*[0-9]$"))
  malformed_columns <-
    possible_timepoint_columns[
      !stringr::str_detect(possible_timepoint_columns, timepoint_column_pattern)]
  if (length(malformed_columns) > 0) {
    stop(
      function_name, " could not read a minute value from these column names: ",
      paste0("'", malformed_columns, "'", collapse = ", "), ". ",
      "Timepoint columns must be named '", prefix, "', then an optional separator ",
      "('_', '.', '-' or 'm', meaning minutes before 0), then the minute value, e.g. '",
      prefix, "0' or '", prefix, "_10'. Rename or remove these columns.")
  }

  timepoint_name_parts <- stringr::str_match(possible_timepoint_columns, timepoint_column_pattern)
  timepoints <-
    data.frame(
      timepoint_col = possible_timepoint_columns,
      timepoint_val =
        ifelse(timepoint_name_parts[, 2] == "", 1, -1) * as.numeric(timepoint_name_parts[, 3]),
      stringsAsFactors = FALSE)

  if (check_order) {
    columns_with_minutes <-
      paste0(timepoints$timepoint_col, " (", timepoints$timepoint_val, ")", collapse = ", ")
    separator_note <- paste0(
      "Note that '_', '.', '-' or 'm' after '", prefix, "' means minutes before 0, ",
      "so '", prefix, "_15' is -15 minutes.")

    # a column read as before 0 minutes, placed after a column at 0 minutes or later, suggests a
    # separator that was meant as spacing (e.g. "pep0", "pep_15", "pep_30", ...)
    is_pre_zero_column <- timepoints$timepoint_val < 0
    pre_zero_after_post_zero <-
      is_pre_zero_column & cumsum(!is_pre_zero_column) > 0
    if (any(pre_zero_after_post_zero)) {
      stop(
        function_name, " found timepoint column(s) read as before 0 minutes placed after a column ",
        "at 0 minutes or later: ",
        paste0("'", timepoints$timepoint_col[pre_zero_after_post_zero], "'", collapse = ", "), ". ",
        "Columns before 0 minutes must come before the 0 minute and later columns. ",
        "The columns, with the minutes read from their names, are: ", columns_with_minutes, ". ",
        separator_note)
    }

    # two columns with the same minute value (e.g. "pep_0" and "pep0") are ambiguous
    repeated_minutes <- unique(timepoints$timepoint_val[duplicated(timepoints$timepoint_val)])
    if (length(repeated_minutes) > 0) {
      stop(
        function_name, " found more than one timepoint column for the same minute value (",
        paste(repeated_minutes, collapse = ", "), "); each minute value must appear only once. ",
        "The columns, with the minutes read from their names, are: ", columns_with_minutes, ". ",
        separator_note)
    }
  }

  timepoints
}
