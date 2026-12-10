#' Estimate rate of C-peptide change over time, by subject (with options!)
#'
#' This function uses linear models to estimate the rate of C-peptide AUC change over time. 
#' There are three options for how to fit models, set using the \code{model_type} argument:
#' "independent" fits a separate, independent intercept and slope for each value of
#' \code{identifier_colname}; "random_effect" fits an individual-level random effect for both the
#' intercept and the slope; "grouped_random_effect" fits an individual-level random effect for
#' the intercept, a group-level fixed effect for each unique value of \code{group_colname}, and
#' an individual-level random effect around the group means.
#' @param cpeptide_auc_data data frame containing the C-peptide data. Should contain a unique subject identifer, a numeric column for the timing of visits, and C-peptide AUC values. Any non-NA values included in this data frame will be used, so filtering should be done before passing the data to this function.
#' @param model_type character, the type(s) of model to fit. Options are "independent", "random_effect", and "grouped_random_effect". "independent" uses a simple fixed-effects model with slopes and intercepts for each subject. "random_effect" uses a mixed-effects model with subject-level random intercepts and slopes. "grouped_random_effect" uses a mixed-effects model like "random_effect", but with group-level fixed effects for the slopes.
#' @param identifier_colname character or numeric, the column containing the subject identifiers. Defaults to "subject". If the contents of the specified column are numeric, they are coerced to character class, with a warning.
#' @param time_colname character or numeric, the column with the time variable. Should be numeric and based on a baseline visit, as intercept values only make sense if they are based on a common scale. Default is "cpeptide_study_day".
#' @param auc_colname character or numeric, the column containing the C-peptide AUC values. Data should be transformed to whatever form the model is to be fit to (typically log-transformed). Defaults to "auc".
#' @param group_colname character or numeric, the column containing the subject grouping. Required if \code{model_type} includes "grouped_random_effect" (an informative error is given if it is missing or not a column of \code{cpeptide_auc_data}), and ignored otherwise.
#' @param identifier_column Deprecated; use \code{identifier_colname} instead. Giving both is an error.
#' @param time_column Deprecated; use \code{time_colname} instead. Giving both is an error.
#' @param auc_column Deprecated; use \code{auc_colname} instead. Giving both is an error.
#' @param group_column Deprecated; use \code{group_colname} instead. Giving both is an error.
#' @importFrom stats coef formula lm sd terms
#' @importFrom stringr str_detect str_replace_all
#' @export
#' @usage
#' calc_Cpeptide_rates(
#'   cpeptide_auc_data, model_type = c("independent", "random_effect"),
#'   identifier_colname = "subject", time_colname = "cpeptide_study_day",
#'   auc_colname = "auc", group_colname = NULL,
#'   identifier_column = NULL, time_column = NULL, auc_column = NULL,
#'   group_column = NULL)
#' @return a list containing, for each value of \code{model_type}, an element with the model fit(s) (as $model) and and a data frame with the extracted slopes and intercepts for each subject (as $rates). Slopes are given in the units of \code{auc_colname} / unit of \code{time_colname}.
calc_Cpeptide_rates <-
  function(cpeptide_auc_data, model_type = c("independent", "random_effect"),
           identifier_colname = "subject", time_colname = "cpeptide_study_day",
           auc_colname = "auc",
           group_colname = NULL,
           # deprecated names, kept for now
           identifier_column = NULL, time_column = NULL, auc_column = NULL,
           group_column = NULL) {
    
    # accept the deprecated argument names (before the rename to _colname), with a warning
    identifier_colname <- resolve_renamed_argument(
      identifier_colname, !missing(identifier_colname), identifier_column, !missing(identifier_column),
      "identifier_colname", "identifier_column", "calc_Cpeptide_rates")
    time_colname <- resolve_renamed_argument(
      time_colname, !missing(time_colname), time_column, !missing(time_column),
      "time_colname", "time_column", "calc_Cpeptide_rates")
    auc_colname <- resolve_renamed_argument(
      auc_colname, !missing(auc_colname), auc_column, !missing(auc_column),
      "auc_colname", "auc_column", "calc_Cpeptide_rates")
    group_colname <- resolve_renamed_argument(
      group_colname, !missing(group_colname), group_column, !missing(group_column),
      "group_colname", "group_column", "calc_Cpeptide_rates")

    # convert column numbers to names, and check that each column exists
    identifier_colname <- resolve_column_name(
      cpeptide_auc_data, identifier_colname, "identifier_colname", "cpeptide_auc_data")
    time_colname <- resolve_column_name(
      cpeptide_auc_data, time_colname, "time_colname", "cpeptide_auc_data")
    auc_colname <- resolve_column_name(
      cpeptide_auc_data, auc_colname, "auc_colname", "cpeptide_auc_data")
    
    # if identifier column is numeric, coerce it to a character vector
    if (is.numeric(cpeptide_auc_data[[identifier_colname]])) {
      warning("Column `identifier_colname` of the input data frame, which was specified ",
              "for subject identifiers, is numeric. ",
              "Coercing identifiers to character strings before fitting the models.")
      cpeptide_auc_data[[identifier_colname]] <- as.character(cpeptide_auc_data[[identifier_colname]])
    }
    
    
    # scale time variable for better model fitting
    time_scaled <-
      scale(cpeptide_auc_data[[time_colname]], center = FALSE,
            scale = sd(cpeptide_auc_data[[time_colname]], na.rm = TRUE))
    cpeptide_auc_data[[time_colname]] <-
      as.vector(time_scaled)
    time.sd <- attr(time_scaled, "scaled:scale")

    
    model_type <- 
      match.arg(
        model_type, c("independent", "random_effect", "grouped_random_effect"),
        several.ok = TRUE)

    # the grouped model needs a grouping column that exists in the data
    if ("grouped_random_effect" %in% model_type) {
      if (is.null(group_colname)) {
        stop(
          "calc_Cpeptide_rates with model_type = \"grouped_random_effect\" needs `group_colname`, ",
          "the column assigning each subject to a group (e.g. treatment arm).",
          call. = FALSE)
      }
      group_colname <- resolve_column_name(
        cpeptide_auc_data, group_colname, "group_colname", "cpeptide_auc_data")
    }

    cpeptide_models_rates <- list()
    
    # need to figure out how to structure the output
    if ("independent" %in% model_type) {
      cpeptide_models_rates[["independent"]] <- list()
      cpeptide_models_rates[["independent"]][["model"]] <-
        lm(
          formula(
            paste(paste0(auc_colname, " ~ 0"),
                  identifier_colname,
                  paste0(time_colname, ":", identifier_colname),
                  sep = " + ")),
          data = cpeptide_auc_data)
      cpeptide_models_rates[["independent"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_colname]]),
          slope = as.numeric(NA),
          intercept = as.numeric(NA),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["independent"]][["rates"]])[1] <-
        identifier_colname

      # Match each subject to its own intercept and slope coefficients.
      # Coefficients are located by the model's term bookkeeping rather than by searching their
      # names for the subject identifier: a name search matched "S1" inside "S10", treated
      # identifiers as regular expressions (so "A.1" or "(1)" failed), and errored for factors.
      # In this model (no global intercept), the identifier term has one coefficient per subject,
      # and the time-by-identifier term has one slope per subject, both in the order of the
      # identifier levels used in the fit (subjects with no usable data are not among them).
      independent_model <- cpeptide_models_rates[["independent"]][["model"]]
      model_coefficients <- coef(independent_model)
      term_labels <- attr(terms(independent_model), "term.labels")
      intercept_term_index <- which(term_labels == identifier_colname)
      slope_term_index <- which(term_labels != identifier_colname)
      coefficient_term_index <- independent_model$assign
      fitted_subjects <- independent_model$xlevels[[identifier_colname]]

      subject_intercepts <- model_coefficients[coefficient_term_index == intercept_term_index]
      subject_slopes <- model_coefficients[coefficient_term_index == slope_term_index] / time.sd

      rates_row_in_fit <- match(
        as.character(cpeptide_models_rates[["independent"]][["rates"]][[identifier_colname]]),
        fitted_subjects)
      matched_intercepts <- unname(subject_intercepts[rates_row_in_fit])
      matched_slopes <- unname(subject_slopes[rates_row_in_fit])

      # a subject needs both an intercept and a slope (e.g. a single visit gives no slope)
      has_both_estimates <- !is.na(matched_intercepts) & !is.na(matched_slopes)
      cpeptide_models_rates[["independent"]][["rates"]][["intercept"]] <-
        ifelse(has_both_estimates, matched_intercepts, NA_real_)
      cpeptide_models_rates[["independent"]][["rates"]][["slope"]] <-
        ifelse(has_both_estimates, matched_slopes, NA_real_)
    }
    
    if ("random_effect" %in% model_type) {
      cpeptide_models_rates[["random_effect"]] <- list()
      cpeptide_models_rates[["random_effect"]][["model"]] <-
        lme4::lmer(
          formula =
            formula(
              paste(paste0(auc_colname, " ~ 1"),
                    paste0("(1|", identifier_colname, ")"),
                    time_colname,
                    paste0("(", time_colname, "-1|", identifier_colname, ")"),
                    sep = " + ")),
          data = cpeptide_auc_data)
      
      cpeptide_models_rates[["random_effect"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_colname]]),
          slope = as.numeric(NA),
          intercept = as.numeric(NA),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["random_effect"]][["rates"]])[1] <-
        identifier_colname
      
      for (i in 1:nrow(cpeptide_models_rates[["random_effect"]][["rates"]])) {
        if (cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_colname] %in%
            rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]]))
          if (
            sum(!is.na(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]])[
              match(
                cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_colname],
                rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]])),]) == 2) {
            
            cpeptide_models_rates[["random_effect"]][["rates"]][i, "slope"] <-
              coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]][
                match(cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_colname],
                      rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]])),
                time_colname] / time.sd
            cpeptide_models_rates[["random_effect"]][["rates"]][i, "intercept"] <-
              coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]][
                match(cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_colname],
                      rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_colname]])),
                "(Intercept)"]
          }
      }
    }
    
    if ("grouped_random_effect" %in% model_type) {
      cpeptide_models_rates[["grouped_random_effect"]] <- list()
      cpeptide_models_rates[["grouped_random_effect"]][["model"]] <-
        lme4::lmer(
          formula =
            formula(
              paste(paste0(auc_colname, " ~ 1"),
                    paste0("(1|", identifier_colname, ")"),
                    time_colname,
                    paste0(time_colname, ":", group_colname),
                    paste0("(", time_colname, "-1|", identifier_colname, ")"),
                    sep = " + ")),
          data = cpeptide_auc_data)
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_colname]]),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["grouped_random_effect"]][["rates"]])[1] <-
        identifier_colname
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][[group_colname]] <-
        cpeptide_auc_data[[group_colname]][
          match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][[identifier_colname]],
                cpeptide_auc_data[[identifier_colname]])]
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][["slope"]] <- as.numeric(NA)
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][["intercept"]] <- as.numeric(NA)
      
      for (i in 1:nrow(cpeptide_models_rates[["grouped_random_effect"]][["rates"]])) {
        if (cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_colname] %in%
            rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]]))
          if (
            sum(!is.na(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])[
              match(
                cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_colname],
                rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])),]) == 
            ncol(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])) {
            
            cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, "slope"] <-
              ((coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]][
                match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_colname],
                      rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])),
                time_colname]) +
                 (sum(
                   coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]][
                     match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_colname],
                           rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])),
                     str_detect(colnames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]]),
                                paste0(time_colname, ":", group_colname))] *
                     (str_replace_all(
                       grep(paste0(time_colname, ":", group_colname),
                            colnames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]]),
                            value = TRUE),
                       paste0(time_colname, ":", group_colname), "") %in%
                        cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, group_colname])))) / time.sd
            
            cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, "intercept"] <-
              coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]][
                match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_colname],
                      rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_colname]])),
                "(Intercept)"]
          }
      }
    }
    return(cpeptide_models_rates)
  }