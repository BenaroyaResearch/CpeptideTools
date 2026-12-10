#' Convert C-peptide values between standard units
#'
#' This function converts C-peptide values between different standard units. As
#' input, it takes the values (as a vector), the input units, and the desired
#' output units. These can be individual timepoints or AUC or mean AUC from an
#' OGTT or MMTT - the function is ambivalent.
#'
#' Units are written as a quantity, "per", and a volume, optionally followed by "per" and minutes.
#' "per" may be written as "_per_", " per " or "/" (spaces around "/" are allowed); words may be
#' separated by underscores or spaces; case is ignored; and leading and trailing spaces are removed.
#' Each part may be abbreviated or spelled out, singular or plural:
#' \itemize{
#'   \item quantity: "g" or "gram"; "ug", "mcg" or "microgram" (the micro sign or Greek letter mu
#'     may be used in place of "u");
#'     "ng" or "nanogram"; "pg" or "picogram"; "nmol" or "nanomole"; "pmol" or "picomole"
#'   \item volume: "ml", "milliliter" or "millilitre"; "l", "liter" or "litre"
#'   \item minutes: "min" or "minute"
#' }
#' So "ng_per_ml", "ng/mL", "ng per mL", "nanograms per milliliter" and "NG_PER_ML" are the same
#' unit, as are "nmol_per_l_per_min", "nmol/L/min" and "nanomoles per liter per minute". Any other
#' text, such as a missing "per", an extra word, or a misspelling, is an error. Molar shorthand
#' such as "nM" or "pM" is not accepted; write "nmol/L" or "pmol/L" instead.
#'
#' Conversion between mass and molar units uses a molecular weight for C-peptide of 3020.29 g/mol,
#' so 1 ng/mL = 1000 / 3020.29 = 0.3311 nmol/L. Values in pmol/mL and nmol/L are numerically equal,
#' as are values in ug/L and ng/mL.
#' @param values numeric vector C-peptide values. If there are issues with values below the detection threshold, those must be resolved before running this function (i.e. values such as "<0.01" are not allowed)
#' @param input_units character, the input units of the C-peptide values, written as described in Details. Common choices are "ng_per_ml", "nmol_per_l" and "pmol_per_ml". If "_per_min" is included, input values are assumed to be means across the time period of the MMTT or OGTT, and the number of minutes must be specified in \code{test_minutes}.
#' @param output_units character, the desired output units of the C-peptide values. Options are the same as for \code{input_units}. If "_per_min" is included, output values will be means across the time period of the MMTT or OGTT, and the number of minutes must be specified in \code{test_minutes}.
#' @param test_minutes numeric, the number of minutes for the OGTT or MMTT. Required if "_per_min" is included in \code{input_units} or \code{output_units}, including when both are per minute. Otherwise it is ignored, with a warning, since passing it may mean a per-minute unit was intended. Must be at least 60; values below 120 give a warning, since standard tests run 120 or 240 minutes. If both input and output units use "_per_min", the number of minutes must be the same (you cannot pass two different values for this argument).
#' @importFrom checkmate assert_numeric assert_string assert_number
#' @export
#' @return a vector containing the C-peptide values, with NA where it could not be calculated
#' @usage
#' convert_Cpeptide_units(
#'   values, input_units, output_units, test_minutes = NULL)
convert_Cpeptide_units <-
  function(values, input_units, output_units, test_minutes = NULL) {
    # set conversion values, with standard units of ng/ml
    # C-peptide molecular weight is 3020.29 g/mol, so 1 ng = 1 / 3020.29 nmol = 1000 / 3020.29 pmol
    quantity <- c(
      "g" = 1e-9, "ug" = 1e-3, "ng" = 1, "pg" = 1000,
      "nmol" = 1 / 3020.29, "pmol" = 1000 / 3020.29)
    volume <- c("ml" = 1, "l" = 1000)

    # check validity of inputs
    assert_numeric(values) # verify that values are numeric
    assert_string(input_units) # verify that input_units is a string
    assert_string(output_units) # verify that output_units is a string

    # split each unit into its quantity, volume and per-minute parts; unrecognized units are an error
    input_parts <- parse_Cpeptide_units(input_units, argument_name = "input_units")
    output_parts <- parse_Cpeptide_units(output_units, argument_name = "output_units")

    # test_minutes is needed only when either unit is per minute
    if (input_parts$per_min || output_parts$per_min) {
      if (is.null(test_minutes)) {
        stop(
          "`test_minutes` is required when `input_units` or `output_units` is per minute ",
          "(got \"", input_units, "\" and \"", output_units, "\").",
          call. = FALSE)
      }
      assert_number(test_minutes, finite = TRUE)
      if (test_minutes < 60) {
        stop(
          "`test_minutes` must be at least 60; got ", test_minutes, ". ",
          "Standard MMTTs and OGTTs run 120 or 240 minutes.",
          call. = FALSE)
      }
      if (test_minutes < 120) {
        warning(
          "`test_minutes` is ", test_minutes, ", shorter than a standard MMTT or OGTT ",
          "(120 or 240 minutes). Check that this is the intended test length.",
          call. = FALSE)
      }
    } else if (!is.null(test_minutes)) {
      # test_minutes is not used, but passing it may mean a per-minute unit was intended
      nonstandard_note <- ""
      if (is.numeric(test_minutes) && length(test_minutes) == 1 && !is.na(test_minutes) &&
          test_minutes < 120) {
        nonstandard_note <- paste0(
          " The value given (", test_minutes, ") is also shorter than a standard MMTT or OGTT ",
          "(120 or 240 minutes).")
      }
      warning(
        "`test_minutes` is ignored because neither `input_units` (\"", input_units, "\") nor ",
        "`output_units` (\"", output_units, "\") is per minute. If one was meant to be per minute, ",
        "add \"_per_min\" to it.", nonstandard_note,
        call. = FALSE)
    }

    # convert values
    # [[ ]] returns the bare conversion factor; [ ] would keep the lookup name (e.g. "nmol"), which
    # then ended up as the name of the result when converting a single value
    values <-
      values *
      (quantity[[output_parts$quantity]] * volume[[output_parts$volume]] / (ifelse(output_parts$per_min, test_minutes, 1))) /
      (quantity[[input_parts$quantity]] * volume[[input_parts$volume]] / (ifelse(input_parts$per_min, test_minutes, 1)))

    return(values)
  }

# Split a C-peptide unit string into its quantity, volume and per-minute parts.
# A unit is "<quantity> per <volume>", optionally followed by "per <minutes>". "per" may be "/" (with
# optional spaces around it) or the word "per" set off by underscores or spaces; case is ignored and
# leading and trailing spaces are removed. Each part may be abbreviated or spelled out (see the
# spelling tables below). Anything else is an error naming the argument and the value given.
parse_Cpeptide_units <- function(units, argument_name) {
  # accepted spellings of each part, mapped to the short name used in the conversion tables
  quantity_spellings <- c(
    "g" = "g", "gram" = "g", "grams" = "g",
    # micrograms: "ug", "mcg", the micro sign (U+00B5) and the Greek letter mu (U+03BC), which look
    # alike but are different characters; written as escapes to keep the source file ASCII
    "ug" = "ug", "mcg" = "ug", "\u00b5g" = "ug", "\u03bcg" = "ug",
    "microgram" = "ug", "micrograms" = "ug",
    "ng" = "ng", "nanogram" = "ng", "nanograms" = "ng",
    "pg" = "pg", "picogram" = "pg", "picograms" = "pg",
    "nmol" = "nmol", "nanomole" = "nmol", "nanomoles" = "nmol",
    "pmol" = "pmol", "picomole" = "pmol", "picomoles" = "pmol")
  volume_spellings <- c(
    "ml" = "ml", "milliliter" = "ml", "milliliters" = "ml", "millilitre" = "ml", "millilitres" = "ml",
    "l" = "l", "liter" = "l", "liters" = "l", "litre" = "l", "litres" = "l")
  minute_spellings <- c("min", "mins", "minute", "minutes")

  # "per" is either "/" (optionally with spaces around it) or the word "per" between separators
  per_pattern <- "(?: */ *|[ _]+per[ _]+)"
  unit_pattern <- paste0(
    "^(", paste(names(quantity_spellings), collapse = "|"), ")",
    per_pattern,
    "(", paste(names(volume_spellings), collapse = "|"), ")",
    "(", per_pattern, "(?:", paste(minute_spellings, collapse = "|"), "))?$")

  normalized_units <- stringr::str_to_lower(stringr::str_trim(units))
  unit_parts <- stringr::str_match(normalized_units, unit_pattern)

  if (is.na(unit_parts[1, 1])) {
    stop(
      "`", argument_name, "` must be a quantity (g, ug, ng, pg, nmol or pmol) per volume (mL or L), ",
      "optionally per minute, written like \"ng_per_ml\", \"nmol/L\", \"pmol per mL\" or ",
      "\"ng_per_ml_per_min\". Parts may be spelled out (e.g. \"nanograms per liter per minute\"); ",
      "case is ignored. Got \"", units, "\".",
      call. = FALSE)
  }

  list(
    quantity = quantity_spellings[[unit_parts[1, 2]]],
    volume = volume_spellings[[unit_parts[1, 3]]],
    per_min = !is.na(unit_parts[1, 4]))
}
