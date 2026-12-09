# C-peptide has a molecular weight of 3020.29 g/mol, so 1 ng/mL = 1000 / 3020.29 nmol/L.
ng_per_ml_to_nmol_per_l <- 1000 / 3020.29

base_units <- c("ng_per_ml", "ng_per_l", "nmol_per_ml", "nmol_per_l", "pmol_per_ml", "pmol_per_l")

test_that("CNV-01: ng/mL converts to nmol/L", {
  converted <- convert_Cpeptide_units(c(1, 2), "ng_per_ml", "nmol_per_l")
  expect_equal(converted, c(1, 2) * ng_per_ml_to_nmol_per_l)
  expect_equal(converted[1], 0.331094, tolerance = 1e-5)
})

test_that("CNV-02: identical input and output units leave values unchanged", {
  for (units in base_units) {
    expect_equal(convert_Cpeptide_units(c(0.5, 2), units, units), c(0.5, 2))
  }
})

test_that("CNV-03: converting there and back returns the original values", {
  original_values <- c(0.05, 1, 12.5)
  for (units_from in base_units) {
    for (units_to in base_units) {
      there <- convert_Cpeptide_units(original_values, units_from, units_to)
      back  <- convert_Cpeptide_units(there, units_to, units_from)
      expect_equal(back, original_values, tolerance = 1e-12, info = paste(units_from, "->", units_to))
    }
  }
})

test_that("CNV-04: ng/mL to ng/L multiplies by 1000", {
  expect_equal(convert_Cpeptide_units(c(1, 2), "ng_per_ml", "ng_per_l"), c(1000, 2000))
})

test_that("CNV-05: a total AUC converts to a per-minute mean", {
  converted <- convert_Cpeptide_units(
    c(120, 240), "ng_per_ml", "ng_per_ml_per_min", test_minutes = 120)
  expect_equal(converted, c(1, 2))
})

test_that("CNV-06: per-minute to per-minute uses the plain unit factor", {
  converted <- convert_Cpeptide_units(
    c(1, 2), "ng_per_ml_per_min", "nmol_per_l_per_min", test_minutes = 120)
  expect_equal(converted, c(1, 2) * ng_per_ml_to_nmol_per_l)
})

test_that("CNV-07: units are not case sensitive", {
  expect_equal(
    convert_Cpeptide_units(c(1, 2), "NG_PER_ML", "NMOL_PER_L"),
    convert_Cpeptide_units(c(1, 2), "ng_per_ml", "nmol_per_l"))
})

test_that("CNV-08: a single value comes back without a name (fixed defect D7)", {
  expect_null(names(convert_Cpeptide_units(1, "ng_per_ml", "nmol_per_l")))
  expect_null(names(convert_Cpeptide_units(1, "nmol_per_l", "ng_per_ml")))

  # names the caller put on the values are kept
  converted <- convert_Cpeptide_units(c(visit_1 = 1, visit_2 = 2), "ng_per_ml", "ng_per_l")
  expect_identical(names(converted), c("visit_1", "visit_2"))
  converted_single <- convert_Cpeptide_units(c(visit_1 = 1), "ng_per_ml", "ng_per_l")
  expect_identical(names(converted_single), "visit_1")
})

test_that("CNV-09: unrecognized units are an informative error naming the argument and value (fixed defect D6)", {
  expect_error(
    convert_Cpeptide_units(c(1, 2), "pmol_per_dl", "ng_per_ml"),
    regexp = "input_units.*pmol_per_dl")
  expect_error(
    convert_Cpeptide_units(c(1, 2), "ng_per_ml", "ng_per_dl"),
    regexp = "output_units.*ng_per_dl")
  expect_error(
    convert_Cpeptide_units(c(1, 2), "ng", "ng_per_ml"),
    regexp = "input_units")
})

test_that("CNV-13: units that only partly match a valid unit are an error (fixed defect D6)", {
  for (loose_units in c("ngfoo_per_ml", "ng_per_ml_extra", "ng_per_mlx", "nmol_per_lx_per_min",
                        "nmol_per_l_per_min_extra", "ng//ml", "ng per per ml", "ng_ml", "ng mL",
                        "ng-per-ml", "ng/mL/120 min", "ng/mL/hr", "nanogramme per ml",
                        "mg/L", "ng/dL", "nM", "pM", "pmol/L*min")) {
    expect_error(
      convert_Cpeptide_units(1, loose_units, "ng_per_ml", test_minutes = 120),
      regexp = "input_units",
      info = loose_units)
  }
})

test_that("CNV-14: pmol/mL equals nmol/L, and pmol converts to the other units", {
  expect_equal(convert_Cpeptide_units(c(0.5, 2), "pmol_per_ml", "nmol_per_l"), c(0.5, 2))
  expect_equal(convert_Cpeptide_units(1, "pmol_per_ml", "nmol_per_ml"), 1 / 1000)
  expect_equal(convert_Cpeptide_units(1, "ng_per_ml", "pmol_per_ml"), ng_per_ml_to_nmol_per_l)
})

test_that("CNV-15: '/' is accepted in place of '_per_', in any case", {
  expect_equal(
    convert_Cpeptide_units(c(1, 2), "ng/mL", "nmol/L"),
    convert_Cpeptide_units(c(1, 2), "ng_per_ml", "nmol_per_l"))
  expect_equal(
    convert_Cpeptide_units(c(1, 2), "ng/mL/min", "NMOL_PER_L/MIN", test_minutes = 120),
    convert_Cpeptide_units(c(1, 2), "ng_per_ml_per_min", "nmol_per_l_per_min", test_minutes = 120))
})

test_that("CNV-16: per-minute units in upper case still require test_minutes", {
  expect_error(
    convert_Cpeptide_units(1, "NG_PER_ML_PER_MIN", "ng_per_ml"),
    regexp = "test_minutes")
  expect_error(
    convert_Cpeptide_units(1, "ng_per_ml", "ng/mL/min"),
    regexp = "test_minutes")
})

test_that("CNV-17: test_minutes below 60 is an error, and below 120 a warning", {
  for (too_short in c(-120, 0, 30, 59.9)) {
    expect_error(
      convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = too_short),
      regexp = "test_minutes.*at least 60",
      info = too_short)
  }
  for (short in c(60, 90, 119)) {
    expect_warning(
      converted <- convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = short),
      regexp = "test_minutes.*shorter than a standard",
      info = short)
    expect_equal(converted, 1 / short)
  }
  for (standard in c(120, 180, 240)) {
    expect_no_warning(
      convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = standard))
  }
})

test_that("CNV-18: test_minutes must be a single finite number when it is needed", {
  expect_error(convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = "120"))
  expect_error(convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = c(120, 240)))
  expect_error(convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = Inf))
  expect_error(convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min", test_minutes = NA_real_))
})

test_that("CNV-19: an unneeded test_minutes gives a warning, noting a non-standard value", {
  expect_warning(
    converted <- convert_Cpeptide_units(1, "ng_per_ml", "ng_per_l", test_minutes = 240),
    regexp = "test_minutes.*ignored because neither")
  expect_equal(converted, 1000)
  warning_text <- tryCatch(
    convert_Cpeptide_units(1, "ng_per_ml", "ng_per_l", test_minutes = 240),
    warning = conditionMessage)
  expect_no_match(warning_text, "shorter than a standard")

  # a value below 120 is flagged as non-standard in the same warning, and values that would be an
  # error when needed (below 60) are only a warning here, since they are not used
  for (short in c(30, 90)) {
    expect_warning(
      converted <- convert_Cpeptide_units(1, "ng_per_ml", "ng_per_l", test_minutes = short),
      regexp = "ignored because neither.*shorter than a standard",
      info = short)
    expect_equal(converted, 1000)
  }
})

test_that("CNV-20: test_minutes is still required and checked when both units are per minute", {
  expect_error(
    convert_Cpeptide_units(1, "ng_per_ml_per_min", "nmol_per_l_per_min"),
    regexp = "test_minutes")
  expect_error(
    convert_Cpeptide_units(1, "ng_per_ml_per_min", "nmol_per_l_per_min", test_minutes = 30),
    regexp = "at least 60")
})

test_that("CNV-21: spaces, spelled-out words and plurals are accepted for every part", {
  equivalent_spellings <- list(
    ng_per_ml = c("ng/mL", "ng / mL", "ng per mL", "ng_per mL", "  ng_per_ml ", "Ng Per Ml",
                  "nanogram per milliliter", "nanograms_per_millilitre", "nanograms/mL"),
    nmol_per_l = c("nmol/L", "nanomole per liter", "nanomoles per litres", "NMOL PER L"),
    pmol_per_ml = c("pmol/mL", "picomoles per milliliter"),
    pg_per_ml = c("pg/mL", "picogram per mL", "picograms_per_ml"),
    g_per_l = c("g/L", "gram per liter", "grams per litre"),
    # micro sign (U+00B5) and Greek mu (U+03BC) are different characters that look alike
    ug_per_l = c("ug/L", "UG/L", "mcg/L", "\u00b5g/L", "\u03bcg/L", "microgram per liter",
                 "micrograms per litre"))
  for (canonical in names(equivalent_spellings)) {
    for (spelling in equivalent_spellings[[canonical]]) {
      expect_equal(
        convert_Cpeptide_units(c(1, 2), spelling, "ng_per_ml"),
        convert_Cpeptide_units(c(1, 2), canonical, "ng_per_ml"),
        info = spelling)
    }
  }
  for (spelling in c("ng/mL/min", "ng/mL per minute", "ng per ml per mins",
                     "nanograms per milliliter per minutes")) {
    expect_equal(
      convert_Cpeptide_units(1, spelling, "ng_per_ml", test_minutes = 120), 120, info = spelling)
  }
})

test_that("CNV-22: ug, pg and g convert by powers of 1000 from ng", {
  expect_equal(convert_Cpeptide_units(1, "ng_per_ml", "pg_per_ml"), 1000)
  expect_equal(convert_Cpeptide_units(1, "ng_per_ml", "g_per_l"), 1e-6)
  expect_equal(convert_Cpeptide_units(c(0.5, 2), "ug_per_l", "ng_per_ml"), c(0.5, 2))
  expect_equal(convert_Cpeptide_units(1, "ug_per_ml", "ng_per_ml"), 1000)
  # 1 pg/mL is 1/1000 ng/mL, and pmol/mL is numerically equal to nmol/L
  expect_equal(convert_Cpeptide_units(1, "pg_per_ml", "pmol_per_ml"), ng_per_ml_to_nmol_per_l / 1000)
  expect_equal(convert_Cpeptide_units(1, "pg_per_ml", "pmol_per_l"), ng_per_ml_to_nmol_per_l)
})

test_that("CNV-10: per-minute units require test_minutes", {
  expect_error(
    convert_Cpeptide_units(1, "ng_per_ml", "ng_per_ml_per_min"),
    regexp = "test_minutes")
})

test_that("CNV-11: non-numeric values are an error", {
  expect_error(convert_Cpeptide_units("<0.01", "ng_per_ml", "nmol_per_l"))
})

test_that("CNV-12: NA values stay NA and the rest are converted", {
  converted <- convert_Cpeptide_units(c(1, NA, 2), "ng_per_ml", "ng_per_l")
  expect_equal(converted, c(1000, NA, 2000))
})
