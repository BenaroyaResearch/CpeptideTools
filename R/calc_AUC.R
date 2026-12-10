#' Calculate the trapezoidal area under the curve for a stimulated C-peptide assay
#'
#' This function calculates the area under the curve for a mixed-meal tolerance test (MMTT), oral glucose tolerance
#' test (OGTT), or similar, using the trapezoidal rule. As input, it takes a data frame of C-peptide or insulin
#' values for each timepoint, with an identifier column. This can be a long data frame with timepoint indicated in
#' a separete column, or a wide data frame with separate columns for each timepoint. Options include 2-hour vs.
#' 4-hour AUC, dropping visits with missing timepoints vs. using the average of the two surrounding timepoints,
#' and whether to use the 0 timepoint or the average of the pre-0 and 0 timepoints as the initial value.
#' @param input_data data frame containing the C-peptide data from MMTTs or stimulated insulin data from OGTTs. Should contain a unique visit/test identifer and the C-peptide level at each timepoint. If there are issues with values below the detection threshold, those must be resolved before running this function (i.e. values such as "<0.01" are not allowed)
#' @param input_format character, the format of the C-peptide data. Defaults to "wide", which has each timepoint in a separate column, with a single row for each visit. Set to "long" if the data frame has a separate row for each timepoint.
#' @param pep_colname character or numeric. Usage depends on the value of \code{input_format}. If \code{input_format} is set to "wide", this should be the prefix of the column identifiers for the timepoint. E.g. if the different timepoints are in columns named "pep0", "pep15", "pep30", then this argument should be set to "pep". A timepoint column name must be exactly the prefix, an optional separator, and the minute value; a separator ("_", ".", "-" or "m") means minutes before 0, so "pep_10", "pep.10", "pep-10" and "pepm10" are all -10 minutes. Timepoint columns may be in any order, except that a column read as before 0 minutes must not come after a column at 0 minutes or later (which suggests a separator meant as spacing, e.g. "pep0", "pep_15"), and each minute value may appear only once. Columns that start with the prefix and end in a digit but do not follow this form are an error; other columns are ignored. This prefix must be given as text; a column number is an error in wide format. If \code{input_format} is set to "long", this argument should be the name or number of the column containing the C-peptide information. Defaults to "pep".
#' @param timepoint_colname character or numeric, the name or number of the column containing the timepoint values. Used only if \code{input_format} is set to "long".
#' @param initial_timepoint character, how to handle the initial timepoint. Defaults to "zero", which uses the 0-minute timepoint. Alternative option is "average", which uses the average of the 0 timepoint and the latest timepoint before 0. With \code{treat_missing = "drop"}, a visit missing either of these two draws gets an AUC of NA; if the pre-0 column has no values at all, every visit gets NA, with a warning. With \code{treat_missing = "weighted_average"}, whichever of the two is missing is ignored, and the result is NA only if both are missing; a pre-0 value used in place of a missing 0 minute value is treated as the 0 minute value (it is not placed at its own time before 0). "average" requires a 0 minute column (see \code{pep_colname}); without one it is an error. If there is no column before 0 minutes at all, the 0 minute value is used alone, with a warning.
#' @param treat_missing character, how to handle visits with missing timepoints. Defaults to "drop", which causes any visits missing a timepoint in the AUC window to be dropped. Alternative option is "weighted_average", which causes the AUC to be calculated as if that timepoint were not taken (i.e. the curve is drawn with a straight line between the preceding and following timepoints); this works only for non-consecutive missing timepoints that are not the first or last in the AUC calculation! Visits with a missing first or last draw, or two consecutive missing draws, are not interpolated and get NA. A message reports how many missing values were interpolated across how many visits, and how many visits could not be interpolated.
#' @param auc_timeframe character, the length of the AUC window. Use "2-hour", "2hr", or "120" for 2 hours (draws from 0 to 120 minutes), or "4-hour", "4hr", or "240" for 4 hours (0 to 240 minutes); the minute values may also be given as numbers. Later draws are ignored. Case is ignored; any other value is an error. If a 4-hour window is selected, any 2-hour MMTTs will be dropped. Defaults to "2-hour".
#' @importFrom magrittr %>%
#' @importFrom stats setNames weighted.mean
#' @importFrom stringr str_replace
#' @export
#' @return a vector containing the AUC values, with NA where it could not be calculated
#' @usage
#' calc_AUC(
#'   input_data, input_format = "wide",
#'   pep_colname = "pep", timepoint_colname = "timepoint", 
#'   initial_timepoint = "zero", treat_missing = "drop",
#'   auc_timeframe = "2-hour")
calc_AUC <-
  function(input_data, input_format = "wide",
           pep_colname = "pep", timepoint_colname = "timepoint",
           initial_timepoint = "zero", treat_missing = "drop",
           auc_timeframe = "2-hour") {
    
    input_format <- match.arg(input_format, choices = c("wide", "long"))
    treat_missing <- match.arg(treat_missing, choices = c("drop", "weighted_average"))

    # each allowed timeframe (with its accepted spellings) and the last minute it includes
    auc_window_end_minutes <- c(
      "2-hour" = 120, "2hr" = 120, "120" = 120,
      "4-hour" = 240, "4hr" = 240, "240" = 240)
    # allow the minute values to be given as numbers (120, 240) as well as text ("120", "240"),
    # and ignore case ("2HR" is the same as "2hr")
    if (is.numeric(auc_timeframe)) auc_timeframe <- as.character(auc_timeframe)
    if (is.character(auc_timeframe)) auc_timeframe <- tolower(auc_timeframe)
    checkmate::assert_choice(auc_timeframe, choices = names(auc_window_end_minutes))

    # In long format, pep_colname and timepoint_colname are columns, given by name or number. In
    # wide format, pep_colname is the prefix of the timepoint column names, so it must be text.
    if (input_format == "long") {
      pep_colname <- resolve_column_name(input_data, pep_colname, "pep_colname")
      timepoint_colname <- resolve_column_name(input_data, timepoint_colname, "timepoint_colname")
    } else if (!(is.character(pep_colname) && length(pep_colname) == 1 && !is.na(pep_colname))) {
      stop(
        "With input_format = \"wide\", `pep_colname` must be the text prefix of the timepoint ",
        "column names (e.g. \"pep\" for columns \"pep0\", \"pep15\", ...), not a column number.",
        call. = FALSE)
    }

    # convert to wide for simplicity
    if (input_format == "long") {
      input_data <-
        input_data %>%
        tidyr::spread(key = !!timepoint_colname, value = !!pep_colname, sep = "") %>%
        setNames(
          str_replace(
            names(.),
            paste0("^", stringr::str_escape(timepoint_colname), "(?=[_.m-]?[0-9]+$)"),
            pep_colname))
    }

    # Find the timepoint columns and their minutes (see find_timepoint_columns() for the naming
    # rules). In wide input a pre-0 column after a 0-or-later column is an error, as is a repeated
    # minute value; long input is reshaped here, so its column order says nothing about the user's
    # intent.
    timepoints <- find_timepoint_columns(
      colnames(input_data), prefix = pep_colname, function_name = "calc_AUC",
      check_order = (input_format == "wide"))
    timepoints <- dplyr::arrange(timepoints, timepoint_val)
    
    # drop all timepoints after the end of the AUC window (120 minutes for 2-hour, 240 for 4-hour)
    timepoints <-
      dplyr::filter(timepoints, timepoint_val <= auc_window_end_minutes[[auc_timeframe]])
    
    # handle baseline value
    if (initial_timepoint == "average") {
      # Replace the 0 minute value with the mean of the 0 minute value and the latest draw before
      # 0 minutes. With treat_missing = "drop", a visit missing either draw gets NA (so its AUC is
      # NA, like any other missing draw). With treat_missing = "weighted_average", whichever is
      # missing is ignored, and the value is NA only if both are missing.
      # If there is no column before 0 minutes at all, the 0 minute value is used alone, with a warning.
      zero_row <- which(timepoints$timepoint_val == 0)
      pre_zero_rows <- which(timepoints$timepoint_val < 0)
      columns_found <-
        if (nrow(timepoints) == 0) "none" else paste0("'", timepoints$timepoint_col, "'", collapse = ", ")

      if (length(zero_row) == 0) {
        stop(
          "calc_AUC with initial_timepoint = 'average' needs a 0 minute column (e.g. '",
          pep_colname, "0'), named with the prefix '", pep_colname, "' (from `pep_colname`). ",
          "Timepoint columns found: ", columns_found, ".")
      }

      if (length(pre_zero_rows) == 0) {
        warning(
          "calc_AUC with initial_timepoint = 'average' found no column before 0 minutes (e.g. '",
          pep_colname, "_10'), named with the prefix '", pep_colname, "' (from `pep_colname`), ",
          "so the 0 minute value is used alone. Timepoint columns found: ", columns_found, ".",
          call. = FALSE)
      } else {
        zero_column <- timepoints$timepoint_col[zero_row]
        # timepoints are sorted by minutes, so the last pre-zero row is the draw closest to 0
        pre_zero_column <- timepoints$timepoint_col[max(pre_zero_rows)]

        # With "drop", an entirely missing pre-0 column drops every visit, which is almost
        # certainly not what was intended; say so
        if (treat_missing == "drop" && nrow(input_data) > 0 &&
            all(is.na(input_data[[pre_zero_column]]))) {
          warning(
            "calc_AUC with initial_timepoint = 'average' and treat_missing = 'drop': the pre-0 ",
            "column '", pre_zero_column, "' has no values, so every visit is missing its pre-0 ",
            "draw and gets an AUC of NA. To use the 0 minute value alone, use ",
            "initial_timepoint = 'zero', remove the column, or use ",
            "treat_missing = 'weighted_average'.",
            call. = FALSE)
        }

        # The average is written into the 0 minute column, and the pre-0 columns are removed
        # below, so a pre-0 value standing in for a missing 0 minute draw is used at 0 minutes
        # (both in the AUC and as a neighbor when interpolating other missing draws).
        baseline_average <-
          rowMeans(
            cbind(input_data[[pre_zero_column]], input_data[[zero_column]]),
            na.rm = (treat_missing == "weighted_average"))
        # rowMeans gives NaN when both values are missing; keep that as an ordinary missing value
        baseline_average[is.nan(baseline_average)] <- NA
        input_data[[zero_column]] <- baseline_average
      }
    } else if (initial_timepoint != "zero") {
      stop("Input value for 'initial_timepoint' not recognized. Should be 'zero' or 'average'.")
    }
    
    # remove pre-0 timepoints
    timepoints <-
      timepoints %>%
      dplyr::filter(timepoint_val >= 0)

    # an AUC needs at least two draws in the window
    if (nrow(timepoints) < 2) {
      columns_found <-
        if (nrow(timepoints) == 0) "none" else paste0("'", timepoints$timepoint_col, "'", collapse = ", ")
      stop(
        "calc_AUC needs at least two timepoint columns named with the prefix '", pep_colname,
        "' (from `pep_colname`), from 0 minutes onward within the AUC window. Found: ",
        columns_found, ".")
    }

    # account for missing values (fill in if treat_missing is set to "weighted_average")
    if (treat_missing == "weighted_average") {
      is_missing <- is.na(as.matrix(input_data[, timepoints$timepoint_col]))
      n_timepoints <- ncol(is_missing)

      # Decide which visits can be interpolated before filling anything. A visit can be
      # interpolated only if its first and last draws are present and no two adjacent draws are
      # both missing. Other visits are left with their missing values, so their AUC is NA.
      first_or_last_missing <- is_missing[, 1] | is_missing[, n_timepoints]
      adjacent_draws_missing <-
        rowSums(is_missing[, -1, drop = FALSE] & is_missing[, -n_timepoints, drop = FALSE]) > 0
      visits_not_interpolable <- first_or_last_missing | adjacent_draws_missing
      visits_to_interpolate <- rowSums(is_missing) > 0 & !visits_not_interpolable

      # interior timepoints only; empty when there are just two timepoints
      interior_timepoints <- seq_len(n_timepoints)[-c(1, n_timepoints)]
      for (timepoint.tmp in interior_timepoints) {
        rows.tmp <- which(is_missing[, timepoint.tmp] & visits_to_interpolate)
        if (length(rows.tmp) > 0) {
          # Linear interpolation between the preceding and following draws. Each neighbor is
          # weighted by the distance to the *other* neighbor, so the closer neighbor counts more.
          # Both neighbors are always present here, because of the rule above.
          distance_to_neighbors <-
            abs(timepoints$timepoint_val[timepoint.tmp + c(-1, 1)] - timepoints$timepoint_val[timepoint.tmp])
          input_data[rows.tmp, timepoints$timepoint_col[timepoint.tmp]] <-
            apply(
              input_data[rows.tmp, timepoints$timepoint_col[timepoint.tmp + c(-1, 1)]],
              MARGIN = 1, FUN = weighted.mean,
              w = rev(distance_to_neighbors))
        }
      }

      # report what was done
      n_values_interpolated <- sum(is_missing[visits_to_interpolate, , drop = FALSE])
      n_visits_interpolated <- sum(visits_to_interpolate)
      n_visits_not_interpolable <- sum(visits_not_interpolable)
      message_parts <- character(0)
      if (n_values_interpolated > 0) {
        message_parts <- c(
          message_parts,
          paste0(
            "interpolated ", n_values_interpolated, " missing ",
            ngettext(n_values_interpolated, "value", "values"), " across ",
            n_visits_interpolated, " ", ngettext(n_visits_interpolated, "visit", "visits")))
      }
      if (n_visits_not_interpolable > 0) {
        message_parts <- c(
          message_parts,
          paste0(
            n_visits_not_interpolable, " ",
            ngettext(n_visits_not_interpolable, "visit", "visits"),
            " could not be interpolated (first or last draw missing, or consecutive draws missing) and ",
            ngettext(n_visits_not_interpolable, "has", "have"), " AUC NA"))
      }
      if (length(message_parts) > 0) {
        message("calc_AUC: ", paste(message_parts, collapse = "; "), ".")
      }
    }
    
    # calculate AUC as the matrix product of the time window averages and the time window lengths
    auc_values <-
      (as.matrix(
        input_data[,timepoints$timepoint_col[-1]] +
          input_data[,timepoints$timepoint_col[-nrow(timepoints)]]) / 2) %*%
      (timepoints$timepoint_val[-1] - timepoints$timepoint_val[-nrow(timepoints)])
      
    as.vector(auc_values)
  }
