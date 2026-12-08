# C-peptide has a molecular weight of 3020.29 g/mol, so 1 ng/mL = 1000 / 3020.29 nmol/L.
ng_per_ml_to_nmol_per_l <- 1000 / 3020.29

base_units <- c("ng_per_ml", "ng_per_l", "nmol_per_ml", "nmol_per_l")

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

test_that("CNV-08 [known defect D7]: a single value comes back without a name", {
  expect_null(names(convert_Cpeptide_units(1, "ng_per_ml", "nmol_per_l")))
})

test_that("CNV-09 [known defect D6]: unrecognized units are an error", {
  expect_error(convert_Cpeptide_units(c(1, 2), "pmol_per_ml", "ng_per_ml"))
  expect_error(convert_Cpeptide_units(c(1, 2), "ng_per_ml", "ng_per_dl"))
  expect_error(convert_Cpeptide_units(c(1, 2), "ng", "ng_per_ml"))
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
