test_that("AUC-01: wide format with defaults gives the hand-calculated 2-hour AUC", {
  expect_equal(calc_AUC(make_mmtt_wide()), auc_2_hour_expected)
})

test_that("AUC-02: 4-hour timeframe includes the 180 and 240 minute draws", {
  expect_equal(calc_AUC(make_mmtt_wide(), auc_timeframe = "4-hour"), auc_4_hour_expected)
})

test_that("AUC-03: 4-hour AUC is NA for a visit that only has 2 hours of data", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[1, c("pep180", "pep240")] <- NA
  expect_equal(calc_AUC(mmtt_wide, auc_timeframe = "4-hour"), c(NA, 457.5))
})

test_that("AUC-04: tibble input gives the same plain numeric vector", {
  auc_values <- calc_AUC(dplyr::as_tibble(make_mmtt_wide()))
  expect_equal(auc_values, auc_2_hour_expected)
  expect_type(auc_values, "double")
  expect_null(dim(auc_values))
})

test_that("AUC-05: long format gives the same result as wide format", {
  expect_equal(calc_AUC(make_mmtt_long(), input_format = "long"), auc_2_hour_expected)
})

test_that("AUC-06: long format works with non-default column names", {
  mmtt_long <- make_mmtt_long(pep_colname = "conc", timepoint_colname = "minute")
  auc_values <- calc_AUC(
    mmtt_long, input_format = "long", pep_colname = "conc", timepoint_colname = "minute")
  expect_equal(auc_values, auc_2_hour_expected)
})

test_that("AUC-07: initial_timepoint = 'average' averages the pre-meal and 0 minute draws", {
  # visit 2: the 0 minute value becomes mean(1, 3) = 2, so the first trapezoid is 30, not 37.5
  expect_equal(calc_AUC(make_mmtt_wide(), initial_timepoint = "average"), c(345, 330))
})

test_that("AUC-08: 'average' without a pre-meal column warns and uses the 0 minute value; without a 0 minute column it errors (fixed defect D5)", {
  mmtt_wide_no_pre_meal <- make_mmtt_wide()
  mmtt_wide_no_pre_meal$pep_10 <- NULL
  expect_warning(
    auc_values <- calc_AUC(mmtt_wide_no_pre_meal, initial_timepoint = "average"),
    regexp = "no column before 0 minutes \\(e.g. 'pep_10'\\).*0 minute value is used alone")
  # the same as initial_timepoint = "zero"
  expect_equal(auc_values, auc_2_hour_expected)

  mmtt_wide_no_zero <- make_mmtt_wide()
  mmtt_wide_no_zero$pep0 <- NULL
  expect_error(
    calc_AUC(mmtt_wide_no_zero, initial_timepoint = "average"),
    regexp = "needs a 0 minute column \\(e.g. 'pep0'\\)")

  # the warning and the error quote the caller's prefix
  mmtt_wide_cpeptide <- mmtt_wide_no_pre_meal
  colnames(mmtt_wide_cpeptide) <- sub("^pep", "cpeptide", colnames(mmtt_wide_cpeptide))
  expect_warning(
    calc_AUC(mmtt_wide_cpeptide, pep_colname = "cpeptide", initial_timepoint = "average"),
    regexp = "'cpeptide_10'.*prefix 'cpeptide'")
  mmtt_wide_cpeptide_no_zero <- mmtt_wide_no_zero
  colnames(mmtt_wide_cpeptide_no_zero) <- sub("^pep", "cpeptide", colnames(mmtt_wide_cpeptide_no_zero))
  expect_error(
    calc_AUC(mmtt_wide_cpeptide_no_zero, pep_colname = "cpeptide", initial_timepoint = "average"),
    regexp = "'cpeptide0'.*prefix 'cpeptide'")

  # a pre-meal column that exists but has no values drops every visit with
  # treat_missing = "drop", with a warning naming the column; with
  # treat_missing = "weighted_average" the missing pre-meal draws are ignored, with no warning
  mmtt_wide_pre_meal_all_missing <- make_mmtt_wide()
  mmtt_wide_pre_meal_all_missing$pep_10 <- NA
  expect_warning(
    auc_values <- calc_AUC(mmtt_wide_pre_meal_all_missing, initial_timepoint = "average"),
    regexp = "pre-0 column 'pep_10' has no values, so every visit .* gets an AUC of NA")
  expect_identical(auc_values, c(NA_real_, NA_real_))
  expect_no_warning(
    auc_values <- calc_AUC(
      mmtt_wide_pre_meal_all_missing, initial_timepoint = "average",
      treat_missing = "weighted_average"))
  expect_equal(auc_values, auc_2_hour_expected)
})

test_that("AUC-09: unrecognized initial_timepoint is an error", {
  expect_error(calc_AUC(make_mmtt_wide(), initial_timepoint = "mean"), regexp = "not recognized")
})

test_that("AUC-10: treat_missing = 'drop' returns NA for a visit with a missing draw", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  expect_equal(calc_AUC(mmtt_wide), c(NA, 337.5))
})

test_that("AUC-11: 'weighted_average' draws a straight line across unequally spaced neighbors (fixed defect D1)", {
  # visit 1 with the 30 minute draw missing: a straight line from 15 (value 2) to 60 (value 4)
  # gives (2 + 4) / 2 * 45 = 135, so the AUC is 22.5 + 135 + 105 + 75 = 337.5
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = "interpolated 1 missing value across 1 visit\\.")
  expect_equal(auc_values, c(337.5, 337.5))
})

test_that("AUC-12: 'weighted_average' draws a straight line across equally spaced neighbors", {
  # visit 2 with the 15 minute draw missing: a straight line from 0 (value 3) to 30 (value 4)
  # gives (3 + 4) / 2 * 30 = 105 in place of 37.5 + 45 = 82.5, so the AUC is 337.5 + 22.5 = 360
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep15[2] <- NA
  expect_equal(
    suppressMessages(calc_AUC(mmtt_wide, treat_missing = "weighted_average")),
    c(345, 360))
})

test_that("AUC-13: 'weighted_average' cannot fill the first or last timepoint", {
  mmtt_wide_first_missing <- make_mmtt_wide()
  mmtt_wide_first_missing$pep0[1] <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide_first_missing, treat_missing = "weighted_average"),
    regexp = "1 visit could not be interpolated")
  expect_equal(auc_values, c(NA, 337.5))

  mmtt_wide_last_missing <- make_mmtt_wide()
  mmtt_wide_last_missing$pep120[1] <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide_last_missing, treat_missing = "weighted_average"),
    regexp = "1 visit could not be interpolated")
  expect_equal(auc_values, c(NA, 337.5))
})

test_that("AUC-14: 'weighted_average' cannot fill two consecutive missing timepoints", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[1, c("pep30", "pep60")] <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = "^calc_AUC: 1 visit could not be interpolated \\(first or last draw missing, or consecutive draws missing\\) and has AUC NA\\.")
  expect_equal(auc_values, c(NA, 337.5))
})

test_that("AUC-15: an unrecognized auc_timeframe is an informative error (fixed defect D2)", {
  mmtt_wide <- make_mmtt_wide()
  # previously each of these was silently treated as "4-hour"
  for (bad_timeframe in c("2 hour", "4 hr", "2h", "180", "")) {
    expect_error(
      calc_AUC(mmtt_wide, auc_timeframe = bad_timeframe),
      regexp = "auc_timeframe.*2-hour.*4-hour",
      info = bad_timeframe)
  }
  # previously these failed with unrelated messages
  expect_error(calc_AUC(mmtt_wide, auc_timeframe = NA_character_), regexp = "auc_timeframe")
  expect_error(calc_AUC(mmtt_wide, auc_timeframe = c("2-hour", "4-hour")), regexp = "auc_timeframe")
  expect_error(calc_AUC(mmtt_wide, auc_timeframe = 2), regexp = "auc_timeframe")
})

test_that("AUC-29: the 4-hour AUC ends at 240 minutes, ignoring later draws", {
  # previously a 300 minute draw was added to the "4-hour" AUC (495 + 60 = 555)
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep300 <- c(1, 1)
  expect_equal(calc_AUC(mmtt_wide, auc_timeframe = "4-hour"), auc_4_hour_expected)
  expect_equal(calc_AUC(mmtt_wide), auc_2_hour_expected)
})

test_that("AUC-16: columns that merely end in the prefix are ignored (fixed defect D3)", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$othercpep60 <- 100
  expect_equal(calc_AUC(mmtt_wide), auc_2_hour_expected)
})

test_that("AUC-17: separators meant as spacing give an informative order error (fixed defect D4)", {
  # "_" means minutes before 0, so these read as 0, -15, -30, ... minutes: out of order.
  # Previously this silently returned numeric(0).
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep_10 <- NULL
  colnames(mmtt_wide) <- c("id", paste0("pep_", c(0, 15, 30, 60, 90, 120, 180, 240)))
  expect_error(
    calc_AUC(mmtt_wide),
    regexp = "read as before 0 minutes placed after a column at 0 minutes or later: 'pep_15'")
})

test_that("AUC-18: columns at 0 minutes or later may be in any order; a pre-0 column after them is an error", {
  mmtt_wide <- make_mmtt_wide()

  # shuffling the 0 minute and later columns gives the same AUC (they are sorted by minutes)
  post_zero_columns <- grep("^pep[0-9]+$", colnames(mmtt_wide), value = TRUE)
  mmtt_wide_shuffled <- mmtt_wide[, c("id", "pep_10", rev(post_zero_columns))]
  expect_equal(calc_AUC(mmtt_wide_shuffled), auc_2_hour_expected)
  expect_equal(
    calc_AUC(mmtt_wide_shuffled, initial_timepoint = "average"),
    calc_AUC(mmtt_wide, initial_timepoint = "average"))

  # reversing all the timepoint columns puts the pre-0 column last: an error naming it
  expect_error(
    calc_AUC(mmtt_wide[, rev(colnames(mmtt_wide))]),
    regexp = "placed after a column at 0 minutes or later: 'pep_10'")

  # moving the identifier column, or adding unrelated columns between timepoints, is fine
  mmtt_wide_reordered <- mmtt_wide[, c(setdiff(colnames(mmtt_wide), "id"), "id")]
  mmtt_wide_reordered <- cbind(mmtt_wide_reordered[, 1:4], visit_note = "x", mmtt_wide_reordered[, -(1:4)])
  expect_equal(calc_AUC(mmtt_wide_reordered), auc_2_hour_expected)
})

test_that("AUC-19: AUC scales linearly with the values", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide_tripled <- mmtt_wide
  timepoint_columns <- setdiff(colnames(mmtt_wide), "id")
  mmtt_wide_tripled[, timepoint_columns] <- mmtt_wide[, timepoint_columns] * 3
  expect_equal(calc_AUC(mmtt_wide_tripled), 3 * auc_2_hour_expected)
})

test_that("AUC-20: a constant curve has AUC equal to value times duration", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[, setdiff(colnames(mmtt_wide), "id")] <- 2.5
  expect_equal(calc_AUC(mmtt_wide), rep(120 * 2.5, 2))
  expect_equal(calc_AUC(mmtt_wide, auc_timeframe = "4-hour"), rep(240 * 2.5, 2))
})

test_that("AUC-21: a single-row input returns a single value", {
  expect_equal(calc_AUC(make_mmtt_wide()[1, ]), 345)
})

test_that("AUC-22: unrecognized input_format is an error", {
  expect_error(calc_AUC(make_mmtt_wide(), input_format = "tall"))
})

test_that("AUC-23: 'weighted_average' fills a missing 120 minute draw in a 4-hour AUC", {
  # visit 1 with the 120 minute draw missing: a straight line from 90 (value 3) to 180 (value 1)
  # gives (3 + 1) / 2 * 90 = 180 in place of 75 + 90 = 165, so the 4-hour AUC is 495 + 15 = 510.
  # (The reversed weights of defect D1 gave 480.)
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep120[1] <- NA
  auc_values <- suppressMessages(
    calc_AUC(mmtt_wide, treat_missing = "weighted_average", auc_timeframe = "4-hour"))
  expect_equal(auc_values, c(510, 457.5))

  # in a 2-hour AUC the 120 minute draw is the last one, so it cannot be filled
  expect_message(
    auc_values_2_hour <- calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = "1 visit could not be interpolated")
  expect_equal(auc_values_2_hour, c(NA, 337.5))
})

test_that("AUC-24: the interpolation message counts filled values and visits", {
  # visit 1 is missing two non-consecutive draws, visit 2 is missing one: 3 values across 2 visits
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  mmtt_wide$pep90[1] <- NA
  mmtt_wide$pep15[2] <- NA
  expect_message(
    calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = "interpolated 3 missing values across 2 visits\\.")
})

test_that("AUC-25: no interpolation message when nothing is filled", {
  # nothing missing
  expect_no_message(calc_AUC(make_mmtt_wide(), treat_missing = "weighted_average"))

  # missing draw, but treat_missing = "drop"
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA
  expect_no_message(calc_AUC(mmtt_wide))
})

test_that("AUC-26: fewer than two timepoints in the window is an error; exactly two works", {
  one_timepoint <- data.frame(id = 1:2, pep0 = c(1, 1))
  expect_error(calc_AUC(one_timepoint), regexp = "at least two timepoint columns")
  expect_error(
    calc_AUC(one_timepoint, treat_missing = "weighted_average"),
    regexp = "at least two timepoint columns")

  # with exactly two timepoints there is nothing in between to interpolate
  two_timepoints <- data.frame(id = 1:2, pep0 = c(1, 1), pep120 = c(NA, 3))
  expect_equal(calc_AUC(two_timepoints), c(NA, 240))
  expect_message(
    auc_values <- calc_AUC(two_timepoints, treat_missing = "weighted_average"),
    regexp = "1 visit could not be interpolated")
  expect_equal(auc_values, c(NA, 240))
})

test_that("AUC-27: one message reports both interpolated and non-interpolable visits", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep30[1] <- NA                   # visit 1: isolated gap, interpolated
  mmtt_wide[2, c("pep60", "pep90")] <- NA    # visit 2: consecutive gap, not interpolated
  expect_message(
    auc_values <- calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = paste0(
      "^calc_AUC: interpolated 1 missing value across 1 visit; ",
      "1 visit could not be interpolated .* and has AUC NA\\."))
  expect_equal(auc_values, c(337.5, NA))
})

test_that("AUC-28: a visit with a consecutive gap is not partly interpolated", {
  # visit 1 has an isolated gap at 15 minutes and a consecutive gap at 60 and 90 minutes.
  # The whole visit is NA, and the isolated gap is not counted as interpolated.
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide[1, c("pep15", "pep60", "pep90")] <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide, treat_missing = "weighted_average"),
    regexp = "^calc_AUC: 1 visit could not be interpolated")
  expect_equal(auc_values, c(NA, 337.5))
})

test_that("AUC-30: each accepted spelling of auc_timeframe gives the same window", {
  mmtt_wide <- make_mmtt_wide()
  for (timeframe_2_hour in list("2-hour", "2hr", "120", 120, "2-Hour", "2HR")) {
    expect_equal(
      calc_AUC(mmtt_wide, auc_timeframe = timeframe_2_hour), auc_2_hour_expected,
      info = format(timeframe_2_hour))
  }
  for (timeframe_4_hour in list("4-hour", "4hr", "240", 240, "4-HOUR", "4Hr")) {
    expect_equal(
      calc_AUC(mmtt_wide, auc_timeframe = timeframe_4_hour), auc_4_hour_expected,
      info = format(timeframe_4_hour))
  }
})

test_that("AUC-31: '_', '.', '-' and 'm' after the prefix all mean minutes before 0", {
  # with initial_timepoint = "average", visit 2's 0 minute value becomes mean(1, 3) = 2,
  # so a correctly read pre-meal column gives c(345, 330), as in AUC-07
  for (separator in c("_", ".", "-", "m")) {
    mmtt_wide <- make_mmtt_wide()
    colnames(mmtt_wide)[colnames(mmtt_wide) == "pep_10"] <- paste0("pep", separator, "10")
    expect_equal(
      calc_AUC(mmtt_wide, initial_timepoint = "average"), c(345, 330),
      info = separator)
  }
})

test_that("AUC-32: a column starting with the prefix and ending in a digit, but malformed, is an error naming it", {
  for (malformed_name in c("pep:10", "pep+10", "peptide60", "pep_m10", "pep1_2", "pep7.5")) {
    mmtt_wide <- make_mmtt_wide()
    mmtt_wide[[malformed_name]] <- 1
    expect_error(
      calc_AUC(mmtt_wide),
      regexp = paste0("could not read a minute value.*'", stringr::str_escape(malformed_name), "'"),
      info = malformed_name)
  }
})

test_that("AUC-33: columns starting with the prefix but not ending in a digit are ignored", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep_auc <- 999
  mmtt_wide$peptide <- "x"
  expect_equal(calc_AUC(mmtt_wide), auc_2_hour_expected)
})

test_that("AUC-34: the order check accepts pre-0 draws first and rejects a pre-0 draw after 0 minutes or repeated minutes", {
  # the example from the specification: -10, 0, 15 is in order
  expect_equal(
    calc_AUC(data.frame(pep_10 = 1, pep0 = 1, pep15 = 2, pep120 = 2)),
    (1 + 2) / 2 * 15 + (2 + 2) / 2 * 105)

  # pre-0 columns among themselves, and post-0 columns among themselves, may be in any order
  expect_equal(
    calc_AUC(data.frame(pep_10 = 1, pep_30 = 5, pep120 = 2, pep0 = 1, pep15 = 2)),
    (1 + 2) / 2 * 15 + (2 + 2) / 2 * 105)

  # -10, 0, -15 is not; the error lists each column with the minutes read from its name
  expect_error(
    calc_AUC(data.frame(pep_10 = 1, pep0 = 1, pep_15 = 2, pep120 = 2)),
    regexp = "pep_10 \\(-10\\), pep0 \\(0\\), pep_15 \\(-15\\), pep120 \\(120\\)")

  # "pep_0" and "pep0" are both 0 minutes: a repeat, in either order
  expect_error(
    calc_AUC(data.frame(pep_0 = 1, pep0 = 1, pep15 = 2, pep120 = 2)),
    regexp = "more than one timepoint column for the same minute value \\(0\\)")
  expect_error(
    calc_AUC(data.frame(pep0 = 1, pep15 = 2, pep120 = 2, pep_0 = 1)),
    regexp = "more than one timepoint column for the same minute value \\(0\\)")

  # two post-0 columns with the same minutes (e.g. "pep30" and "pep030") are a repeat
  expect_error(
    calc_AUC(data.frame(pep0 = 1, pep30 = 2, pep030 = 2, pep120 = 2)),
    regexp = "same minute value \\(30\\)")
})

test_that("AUC-35: a prefix containing regular-expression characters is matched literally", {
  mmtt_wide <- make_mmtt_wide()
  colnames(mmtt_wide) <- sub("^pep", "c.pep", colnames(mmtt_wide))
  # "cXpep0" would match an unescaped "c.pep" prefix
  mmtt_wide$cXpep0 <- 100
  expect_equal(calc_AUC(mmtt_wide, pep_colname = "c.pep"), auc_2_hour_expected)
})

test_that("AUC-36: long format does not depend on row order or timepoint type", {
  mmtt_long <- make_mmtt_long()
  # rows shuffled and timepoints stored as text, which sort as "0", "120", "15", ...
  mmtt_long_shuffled <- mmtt_long[rev(seq_len(nrow(mmtt_long))), ]
  mmtt_long_shuffled$timepoint <- as.character(mmtt_long_shuffled$timepoint)
  expect_equal(calc_AUC(mmtt_long_shuffled, input_format = "long"), auc_2_hour_expected)
})

test_that("AUC-37: column-name errors quote the prefix given in pep_colname", {
  # Every error about wide-format column names should use the prefix the caller chose,
  # never the default "pep".
  error_message_from <- function(expression_to_run) {
    tryCatch({
      force(expression_to_run)
      NA_character_
    }, error = function(e) conditionMessage(e))
  }
  expect_uses_prefix <- function(error_message, prefix) {
    expect_false(is.na(error_message))
    expect_match(error_message, paste0("'", prefix), fixed = TRUE)
    # no quoted name starting with the default prefix ("'cpeptide" does not contain "'pep")
    expect_no_match(error_message, "'pep", fixed = TRUE)
  }

  mmtt_wide <- make_mmtt_wide()
  colnames(mmtt_wide) <- sub("^pep", "cpeptide", colnames(mmtt_wide))

  # malformed column name
  mmtt_wide_malformed <- mmtt_wide
  mmtt_wide_malformed[["cpeptide:10"]] <- 1
  malformed_error <- error_message_from(calc_AUC(mmtt_wide_malformed, pep_colname = "cpeptide"))
  expect_uses_prefix(malformed_error, "cpeptide")
  expect_match(malformed_error, "e.g. 'cpeptide0' or 'cpeptide_10'", fixed = TRUE)

  # columns out of order
  order_error <- error_message_from(calc_AUC(
    data.frame(cpeptide_10 = 1, cpeptide0 = 1, cpeptide_15 = 2, cpeptide120 = 2),
    pep_colname = "cpeptide"))
  expect_uses_prefix(order_error, "cpeptide")
  expect_match(order_error, "so 'cpeptide_15' is -15 minutes", fixed = TRUE)

  # fewer than two timepoint columns
  too_few_error <- error_message_from(calc_AUC(
    data.frame(id = 1, cpeptide0 = 1), pep_colname = "cpeptide"))
  expect_uses_prefix(too_few_error, "cpeptide")
  expect_match(too_few_error, "Found: 'cpeptide0'.", fixed = TRUE)

  # no columns match the default prefix: the message says which prefix was used
  no_match_error <- error_message_from(calc_AUC(mmtt_wide))
  expect_match(no_match_error, "prefix 'pep' (from `pep_colname`)", fixed = TRUE)
  expect_match(no_match_error, "Found: none.", fixed = TRUE)
})

test_that("AUC-38: 'average' drops a visit missing either baseline draw with treat_missing = 'drop', and ignores the missing one with 'weighted_average'", {
  mmtt_wide <- make_mmtt_wide()

  mmtt_wide_one_missing <- mmtt_wide
  mmtt_wide_one_missing$pep_10[1] <- NA
  mmtt_wide_one_missing$pep0[2] <- NA

  # treat_missing = "drop" (the default): a missing pre-meal or 0 minute draw drops the visit
  expect_identical(
    calc_AUC(mmtt_wide_one_missing, initial_timepoint = "average"), c(NA_real_, NA_real_))
  expect_identical(
    calc_AUC(mmtt_wide_one_missing, initial_timepoint = "average", treat_missing = "drop"),
    c(NA_real_, NA_real_))

  # treat_missing = "weighted_average": the missing value is ignored
  # visit 1: pre-meal value missing, so the 0 minute value (1) is used: AUC unchanged at 345
  # visit 2: 0 minute value missing, so the pre-meal value (1) is used: first trapezoid
  #          becomes (1 + 2) / 2 * 15 = 22.5 instead of 37.5, so the AUC is 337.5 - 15 = 322.5
  # a 0 minute value filled from the pre-meal value is not a gap to interpolate, so no message
  expect_no_message(
    auc_values <- calc_AUC(
      mmtt_wide_one_missing, initial_timepoint = "average", treat_missing = "weighted_average"))
  expect_equal(auc_values, c(345, 322.5))

  # visit 1: both missing, so NA (not NaN) under either rule
  mmtt_wide_both_missing <- mmtt_wide
  mmtt_wide_both_missing[1, c("pep_10", "pep0")] <- NA
  auc_values <- calc_AUC(mmtt_wide_both_missing, initial_timepoint = "average")
  expect_identical(auc_values[1], NA_real_)
  expect_equal(auc_values[2], 330)
  auc_values <- suppressMessages(calc_AUC(
    mmtt_wide_both_missing, initial_timepoint = "average", treat_missing = "weighted_average"))
  expect_identical(auc_values[1], NA_real_)
  expect_equal(auc_values[2], 330)

  # with no pre-meal column, "drop" still drops a visit missing the 0 minute draw
  mmtt_wide_no_pre_meal <- mmtt_wide
  mmtt_wide_no_pre_meal$pep_10 <- NULL
  mmtt_wide_no_pre_meal$pep0[1] <- NA
  auc_values <- suppressWarnings(calc_AUC(mmtt_wide_no_pre_meal, initial_timepoint = "average"))
  expect_identical(auc_values[1], NA_real_)
})

test_that("AUC-40: with 'average', a pre-0 column missing only some values gives no warning", {
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide$pep_10[1] <- NA
  expect_no_warning(auc_values <- calc_AUC(mmtt_wide, initial_timepoint = "average"))
  expect_identical(auc_values[1], NA_real_)
})

test_that("AUC-41: with 'average' and 'weighted_average', a pre-0 value standing in for a missing 0 minute draw is used at 0 minutes", {
  # If the pre-0 value (1) were placed at -10 minutes and the 0 minute value interpolated between
  # it and the 15 minute value (4), the 0 minute value would be 2.2 and the AUC 466.5.
  # Used at 0 minutes, the first trapezoid is (1 + 4) / 2 * 15 = 37.5, plus 4 * 105 = 420.
  mmtt_wide <- data.frame(pep_10 = 1, pep0 = NA, pep15 = 4, pep30 = 4, pep60 = 4, pep90 = 4, pep120 = 4)
  expect_equal(
    calc_AUC(mmtt_wide, initial_timepoint = "average", treat_missing = "weighted_average"),
    457.5)

  # it is also the left neighbor when interpolating a missing 15 minute draw: 15 minutes is
  # filled with (1 + 4) / 2 = 2.5, giving 26.25 + 48.75 + 4 * 90 = 435
  mmtt_wide$pep15 <- NA
  expect_message(
    auc_values <- calc_AUC(mmtt_wide, initial_timepoint = "average", treat_missing = "weighted_average"),
    regexp = "interpolated 1 missing value across 1 visit")
  expect_equal(auc_values, 435)
})

test_that("AUC-39: 'average' uses the pre-meal draw closest to 0 minutes", {
  # an earlier pre-meal draw at -30 minutes must not be used
  mmtt_wide <- make_mmtt_wide()
  mmtt_wide <- cbind(mmtt_wide[, "id", drop = FALSE], pep_30 = c(100, 100), mmtt_wide[, -1])
  expect_equal(calc_AUC(mmtt_wide, initial_timepoint = "average"), c(345, 330))
})
