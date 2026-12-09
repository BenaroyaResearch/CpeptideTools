# CpeptideTools 0.0.0.9005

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

## Other changes

* `calc_AUC()` with `treat_missing = "weighted_average"` now decides which visits can be
  interpolated before filling anything: a visit is interpolated only if its first and last draws are
  present and no two adjacent draws are both missing. Other visits get an AUC of `NA`, as before;
  the rule is now explicit rather than a side effect of missing values propagating.
* `calc_AUC()` with `treat_missing = "weighted_average"` now reports how many missing values were
  interpolated across how many visits, and how many visits could not be interpolated.

## Testing

* Added a `testthat` test suite covering all exported functions.
