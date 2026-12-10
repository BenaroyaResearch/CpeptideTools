# CpeptideTools 0.0.0.9005

## New features

* New `plot_test_curves_by_subject()` plots MMTT or OGTT curves with one panel per subject and one
  curve per visit, from long or wide data (wide timepoint columns follow the same naming rules as
  `calc_AUC()`). Visits may be dates, numbers or labels. Subjects are split into pages of
  `subjects_per_page`, in random (reproducible with `seed`), sorted or given order. The plots and
  plotted data are returned; a PDF is written only if `file_name` is given; a reference line is
  drawn only if `reference_line` is given. Rows with missing values are dropped with a message.

## Deprecated

* Column arguments are now consistently named with the suffix `_colname`. The old names still work
  for now, with a deprecation warning; giving both the old and new name is an error. The old names
  are listed in each function's usage and help page, marked "Deprecated".
  * `calc_Cpeptide_rates()`: `identifier_column`, `time_column`, `auc_column`, `group_column`
    became `identifier_colname`, `time_colname`, `auc_colname`, `group_colname`. `group_colname`
    now defaults to `NULL` rather than having no default.
  * `prev_visit_at_threshold()`: `identifier_column`, `sort_column`, `auc_column` became
    `identifier_colname`, `sort_colname`, `auc_colname`.
  * `calc_QR_for_baseline_and_endpoint()` and `make_QR_prediction_intervals()`:
    `mean_auc_baseline_col`, `mean_auc_response_col`, `age_at_baseline_col` became
    `mean_auc_baseline_colname`, `mean_auc_response_colname`, `age_at_baseline_colname`.
  * The new `plot_test_curves_by_subject()` uses `subject_colname`, `visit_colname`,
    `timepoint_colname` and `value_colname`.
* `plot_ogtt_curves_per_patient()` is deprecated in favor of `plot_test_curves_by_subject()`, and
  now gives a deprecation warning. Its behavior is otherwise unchanged.

## Bug fixes


* `calc_AUC()` with `treat_missing = "weighted_average"`: missing draws are now filled in by
  straight-line interpolation between the neighboring draws, as documented. Previously the two
  neighbors' weights were reversed, so the farther neighbor counted more. This changed results only
  when the neighbors were unequally spaced: on the standard schedule, a missing 30-minute draw, or a
  missing 120-minute draw in a 4-hour AUC. Example: with the 30-minute draw missing between 15
  minutes (value 2) and 60 minutes (value 4), the filled value is now 2.67 (previously 3.33).
  Results computed with `treat_missing = "drop"` (the default) are unaffected.
* `calc_AUC()` with `treat_missing = "weighted_average"` no longer fails with
  "undefined columns selected" when the AUC window holds only two timepoints.
* `calc_AUC()` now stops with an informative error when fewer than two timepoints from 0 minutes
  onward fall within the AUC window. Previously it silently returned `numeric(0)`, for example when
  no column names matched `pep_colname`.
* `calc_AUC()` now checks `auc_timeframe` and stops with an informative error for any value it does
  not recognize. Previously any value other than `"2-hour"`, such as `"2hr"` or `"2 hour"`, was
  silently treated as a 4-hour AUC.
* `calc_AUC()` with `auc_timeframe = "4-hour"` now ends the AUC at 240 minutes. Previously any later
  draws (for example at 300 minutes) were included.
* `calc_AUC()` now uses only columns whose names are exactly `pep_colname`, an optional separator,
  and a minute value. Previously any column whose name merely ended in the prefix and a number was
  included; for example, a column `othercpep60` was added to the AUC as if it were a 60-minute draw.
* `calc_AUC()` now stops with an informative error, listing the columns and the minutes read from
  their names, when a timepoint column of wide input read as before 0 minutes (such as `pep_15`,
  read as -15) comes after a column at 0 minutes or later, or when a minute value is repeated (for example `pep_0` and `pep0`). Previously, columns such as `pep0`, `pep_15`, `pep_30`
  were silently read as 0, -15, -30 minutes, and the function returned `numeric(0)` with no
  message. Columns at 0 minutes or later may still be in any order.
* `calc_AUC()` with `initial_timepoint = "average"` and no column before 0 minutes now uses the
  0-minute value alone, with a warning naming the expected column. With no 0-minute column, it now
  stops with an informative error. Previously both cases failed with the unrelated error
  "dim(X) must have a positive length".
* `convert_Cpeptide_units()` no longer names its result when converting a single value. Previously
  the result carried the name of an internal lookup (`"nmol"` or `"ng"`). Names on the input values
  are kept.
* `convert_Cpeptide_units()` now stops with an informative error, naming the argument and the value,
  for any unit it does not recognize. Previously the unit checks never stopped the function: a unit
  it could not read (for example `"ng_per_dl"` or `"ug_per_l"`) silently returned `NA`, and units
  were matched loosely, so values such as `"ngfoo_per_ml"`, `"ng_per_ml_extra"` or
  `"nmol_per_lx_per_min"` were converted silently using whichever pieces were recognized.
* `convert_Cpeptide_units()` now requires `test_minutes` for per-minute units written in upper case
  (for example `"NG_PER_ML_PER_MIN"`). Previously the check was skipped, and the conversion failed
  with "replacement has length zero".
* `convert_Cpeptide_units()` now requires `test_minutes` to be at least 60, and warns when it is
  below 120. Previously `test_minutes = 0` returned `Inf`.
* `convert_Cpeptide_units()` now warns when `test_minutes` is given but neither unit is per minute,
  since it is not used; the warning also notes a value below 120 as non-standard. Previously it was
  silently ignored.
* `calc_Cpeptide_rates()` with `model_type = "independent"` now matches each subject to its own
  coefficients exactly. Previously it searched coefficient names for the identifier as a regular
  expression, so a subject whose identifier was contained in another's (`"S1"` and `"S10"`, `"B"`
  and `"AB"`) or contained punctuation (`"A.1"`, `"(1)"`) silently got `NA` slope and intercept,
  and a factor identifier column stopped with an error. Numeric identifiers (coerced to character)
  hit the same problem, e.g. `1` and `10`. The `"random_effect"` and `"grouped_random_effect"`
  models already matched exactly and are unchanged.
* `make_QR_prediction_intervals()` now requires `study_label` to be `NULL` or a single label.
  Previously a vector of labels was compared row by row with recycling, so only alternating rows
  were kept and some subjects silently disappeared from the plots and plot data.
* `calc_QR_for_baseline_and_endpoint()` and `make_QR_prediction_intervals()` now stop with an
  informative error for a baseline and response time whose stored model could not be fully
  estimated for lack of data (currently a baseline of 365 days with a response 90 days later),
  naming the missing values and listing the timings available. `make_QR_prediction_intervals()`
  also requires the model's residual standard deviation, which the intervals use. Previously such
  a model silently gave `NA` for every subject.
* `calc_QR_for_baseline_and_endpoint()` and `make_QR_prediction_intervals()`: the help examples for
  `current_response_time` (`"12 months"`) and `baseline_date` (`"randomization"`) did not match any
  stored model, whose visits are in days (baselines 0, 180 and 365; response times 90, 180 and 365
  days after baseline), so they gave "No model found". Those values now work (see Other changes),
  and an unrecognized visit is an error listing the accepted values.
* `calc_QR_for_baseline_and_endpoint()` and `make_QR_prediction_intervals()` now handle a missing
  baseline AUC, response AUC or age: that subject's QR is `NA` (and `make_QR_prediction_intervals()`
  leaves it out of the plots), with a warning giving the number missing in each column and the rows
  or IDs affected. Other subjects are unaffected. Previously a missing baseline AUC or age stopped
  the function with "`lm_placebo_estimates` must be size ... not ...", and if all but one subject
  was missing one, the remaining subject's placebo estimate was silently reused for every subject,
  giving wrong QR values. A missing response AUC already gave `NA` QR, but with no warning.
* `calc_Cpeptide_rates()` with `model_type = "grouped_random_effect"` now gives an informative error
  when `group_column` is missing or is not a column of the data. Previously the error was R's
  generic "argument "group_column" is missing, with no default", or an error from the model fit.
* `plot_ogtt_curves_per_patient()` with `blocks = 1` now puts all patients on a single page.
  Previously it failed with "invalid number of intervals".
* `plot_ogtt_curves_per_patient()` with a single patient whose identifier is a number now plots that
  patient. Previously `sample()` treated the number `n` as "shuffle 1 to n", drew an identifier not
  in the data, and the function failed with "Faceting variables must have at least one value".
* Column arguments documented as "character or numeric" now accept a column number everywhere:
  previously a number was an error in `calc_QR()`, `calc_AUC_expected_QR()`, `calc_AUC()` (long
  format), and the `cpeptide_sum_colname` and `glucose_sum_colname` arguments of `calc_dptrs()`.
  In every function, an out-of-range column number or a name that is not a column of the data is
  now an error naming the argument and listing the data's columns. Previously an out-of-range
  number gave an unrelated message (for example "May not be NA"). In `calc_AUC()` with wide input,
  `pep_colname` is a name prefix and must be text; the help page now says so.
* `prev_visit_at_threshold()` now allows for floating-point error when comparing AUC values with
  `threshold`, through a new `tolerance` argument (default `sqrt(.Machine$double.eps) *
  abs(threshold)`, about 1.5e-8 of the threshold). Previously the comparison was exact, so an AUC at
  the detection limit computed by a different route from the threshold (e.g. from timepoint values
  converted one at a time) could be a few units in the last digit above it, and later visits were
  silently not flagged. This changes results for such visits. Values rounded in the source data
  need a larger `tolerance`, which the help page explains. AUC values beyond the tolerance but
  within 0.1% of the threshold now give a warning suggesting a `tolerance` that would cover them.
* `prev_visit_at_threshold()` now requires `threshold` to be a single number. Previously a text
  threshold was compared alphabetically (e.g. `"0.5"`), giving wrong flags without a warning, and a
  vector was recycled.
* `prev_visit_at_threshold()` with `sort_column = NULL` now uses the rows in the order given, as
  documented. Previously it failed with "argument is of length zero".

## Other changes

* `calc_AUC()` now accepts `"2hr"` and `"120"` as well as `"2-hour"` for `auc_timeframe`, and `"4hr"`
  and `"240"` as well as `"4-hour"`. The minute values may also be given as numbers (`120`, `240`).
  Case is ignored.
* `calc_AUC()` timepoint column names: a separator of `_`, `.`, `-` or `m` between `pep_colname` and
  the minute value means minutes before 0 (for example `pep_10`, `pep.10`, `pep-10` and `pepm10` are
  all -10 minutes); `m` is newly accepted. A column that starts with the prefix and ends in a digit
  but does not follow this form (for example `pep:10` or `peptide60`) is now an error naming the
  column, rather than being silently ignored.
* `calc_AUC()` with `initial_timepoint = "average"` and `treat_missing = "weighted_average"` now
  ignores a missing value when averaging the 0-minute draw with the latest draw before 0 minutes,
  so a visit missing one of the two uses the other; it is `NA` only if both are missing. Previously
  a visit missing either value got an AUC of `NA`. This changes results for such visits. A pre-0 value
  used in place of a missing 0-minute value is treated as the 0-minute value, both in the AUC and
  when interpolating other missing draws. With `treat_missing = "drop"` (the default), a visit
  missing either draw still gets an AUC of `NA`, as before; if the pre-0 column has no values at
  all, so that every visit gets `NA`, `calc_AUC()` now warns, naming the column.
* `calc_AUC()` with `treat_missing = "weighted_average"` now decides which visits can be
  interpolated before filling anything: a visit is interpolated only if its first and last draws are
  present and no two adjacent draws are both missing. Other visits get an AUC of `NA`, as before;
  the rule is now explicit rather than a side effect of missing values propagating.
* `calc_AUC()` with `treat_missing = "weighted_average"` now reports how many missing values were
  interpolated across how many visits, and how many visits could not be interpolated.
* `plot_ogtt_curves_per_patient()` now returns a `page` column giving the PDF page each patient is
  on, and checks that `blocks` is a whole number of 1 or more. The help page now states that the
  function sets the session's random number seed (`set.seed(seed)`), which is what makes the pages
  reproducible. For a given seed, patients are on the same pages as in earlier versions.
* `calc_QR_for_baseline_and_endpoint()` and `make_QR_prediction_intervals()` accept `baseline_date`
  and `current_response_time` as a number of days (`180`, `"180"`, `"180 days"`; exact), months
  (3, 6, 12), weeks (13, 26, 52) or 1 year, with abbreviations (`"6 mo"`, `"26 wks"`, `"1 yr"`).
  Day 0 may also be given as `"baseline"`, `"study baseline"`, `"randomization"`, `"screening"` or
  `"day 0"`. The help pages now say that the response time is measured from the model's baseline.
* `convert_Cpeptide_units()` accepts more units and spellings:
  * new quantities: pmol (for example `"pmol_per_ml"`, the unit TrialNet reports), ug, pg and g.
    Micrograms may be written `"ug"`, `"mcg"`, `"microgram"`, or with either form of the "µ"
    character (the micro sign or the Greek letter mu, which look alike);
  * `"per"` written as `/` (optionally with spaces around it) or as the word `per` set off by
    underscores or spaces, for example `"ng/mL"`, `"ng / mL"`, `"ng per mL"` or `"nmol/L/min"`;
  * spelled-out parts, singular or plural: `"nanogram"`, `"picogram"`, `"gram"`, `"nanomole"`,
    `"picomole"`, `"milliliter"`/`"millilitre"`, `"liter"`/`"litre"`, and `"mins"`, `"minute"` for
    `"min"`, for example `"nanograms per liter per minute"`;
  * leading and trailing spaces are ignored.

  Molar shorthand such as `"nM"` and `"pM"` is not accepted.
* `convert_Cpeptide_units()` help page now states the molecular weight used for C-peptide
  (3020.29 g/mol) and describes the accepted unit spellings.

* The package no longer imports whole packages into its namespace, only the functions it uses
  without a `package::` prefix (including `stats::weighted.mean`, used by
  `treat_missing = "weighted_average"`). This removes the four "replacing previous import" warnings
  shown when the package was loaded (for example `stats::filter` replacing `dplyr::filter`), and the risk
  that an unprefixed call would silently use the wrong package's function.

* The package now requires stringr 1.5.0 or later, for `stringr::str_escape()` and
  `stringr::str_split_i()`.

## Testing

* Added a `testthat` test suite covering all exported functions.
