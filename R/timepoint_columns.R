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
#   check_order: if TRUE, the columns must be in increasing order of minutes, with no repeats. This
#     catches a separator that was not meant as a minus sign, e.g. "pep_15" after "pep0".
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

  if (check_order && is.unsorted(timepoints$timepoint_val, strictly = TRUE)) {
    stop(
      function_name, " requires timepoint columns in increasing order of minutes, with no repeats. ",
      "The columns, with the minutes read from their names, are: ",
      paste0(timepoints$timepoint_col, " (", timepoints$timepoint_val, ")", collapse = ", "), ". ",
      "Note that '_', '.', '-' or 'm' after '", prefix, "' means minutes before 0, ",
      "so '", prefix, "_15' is -15 minutes.")
  }

  timepoints
}
