test_that("PKG-01: packages imported in full do not export conflicting functions (fixed defect D16)", {
  # When NAMESPACE has import(packageA) and import(packageB), and both export a different function
  # under the same name, R keeps whichever was imported last and warns
  # "replacing previous import ...". An unprefixed call would then silently use the wrong one.
  namespace_file <- system.file("NAMESPACE", package = "CpeptideTools")
  skip_if(namespace_file == "", "NAMESPACE file not found")
  package_directory <- dirname(namespace_file)
  namespace_directives <- parseNamespaceFile(
    basename(package_directory), dirname(package_directory))

  # full imports are stored as plain package names; selective imports (importFrom) are lists
  fully_imported_packages <- unlist(Filter(is.character, namespace_directives$imports))

  exported_names <- lapply(fully_imported_packages, getNamespaceExports)
  names(exported_names) <- fully_imported_packages
  shared_names <- unique(unlist(exported_names)[duplicated(unlist(exported_names))])

  conflicting_names <- character(0)
  for (shared_name in shared_names) {
    exporting_packages <- names(exported_names)[
      vapply(exported_names, function(package_exports) shared_name %in% package_exports, logical(1))]
    exported_objects <- lapply(exporting_packages, getExportedValue, name = shared_name)
    all_identical <- all(vapply(
      exported_objects[-1], identical, logical(1), y = exported_objects[[1]]))
    if (!all_identical) {
      conflicting_names <- c(
        conflicting_names,
        paste0(shared_name, " (", paste(exporting_packages, collapse = ", "), ")"))
    }
  }

  expect_identical(conflicting_names, character(0))
})

test_that("PKG-02: the package exports exactly the documented functions", {
  expect_setequal(
    getNamespaceExports("CpeptideTools"),
    c("calc_AUC", "calc_AUC_expected_QR", "calc_Cpeptide_rates", "calc_QR",
      "calc_QR_for_baseline_and_endpoint", "calc_dptrs", "calc_index60",
      "convert_Cpeptide_units", "make_QR_prediction_intervals",
      "plot_ogtt_curves_per_patient", "plot_test_curves_by_subject", "prev_visit_at_threshold"))
})

test_that("PKG-03: stored QR models are complete, apart from the known incomplete one", {
  # "baseline: 365 endpoint: 90" could not be fitted for lack of data (D10). It is kept, and the QR
  # functions refuse it with an informative error (QRB-07). Any other incomplete model would be new.
  known_incomplete_models <- "baseline: 365 endpoint: 90"
  stored_models <- get_stored_qr_models()
  expect_length(stored_models, 9)

  for (model_name in names(stored_models)) {
    stored_model <- stored_models[[model_name]]
    expect_named(
      stored_model$coef,
      c("(Intercept)", "log_mean_AUC_baseline", "Age_At_Screening"),
      info = model_name)
    model_is_complete <- all(is.finite(stored_model$coef)) &&
      is.finite(stored_model$sigma_hat) && stored_model$sigma_hat > 0
    expect_identical(
      model_is_complete, !(model_name %in% known_incomplete_models), info = model_name)
  }
})
