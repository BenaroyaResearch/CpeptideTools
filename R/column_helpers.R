# Internal helper shared by functions whose column arguments accept a column name or number.

# Return the name of the column of `data` identified by `column`, which may be a column name or a
# column number. Stops with an error naming the argument when `column` is not a single name or
# whole number, when a number is out of range, or when a name is not a column of `data`.
#   argument_name: the name of the argument, used in error messages (e.g. "age_colname")
#   data_name: the name of the data frame argument, used in error messages (e.g. "input_data")
resolve_column_name <- function(data, column, argument_name, data_name = "input_data") {
  available_columns <- paste0(
    "Columns of `", data_name, "`: ", paste(colnames(data), collapse = ", "), ".")

  if (is.numeric(column)) {
    if (length(column) != 1 || is.na(column) || column != round(column)) {
      stop(
        "`", argument_name, "` must be a single column name or column number; got ",
        paste(format(column), collapse = ", "), ".",
        call. = FALSE)
    }
    if (column < 1 || column > ncol(data)) {
      stop(
        "`", argument_name, "` is column number ", column, ", but `", data_name, "` has ",
        ncol(data), " column(s). ", available_columns,
        call. = FALSE)
    }
    return(colnames(data)[column])
  }

  if (!(is.character(column) && length(column) == 1 && !is.na(column))) {
    stop(
      "`", argument_name, "` must be a single column name or column number.",
      call. = FALSE)
  }
  if (!(column %in% colnames(data))) {
    stop(
      "`", argument_name, "` is \"", column, "\", which is not a column of `", data_name, "`. ",
      available_columns,
      call. = FALSE)
  }
  column
}
