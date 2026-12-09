#' Estimate rate of C-peptide change over time, by subject (with options!)
#'
#' This function uses linear models to estimate the rate of C-peptide AUC change over time. 
#' There are three options for how to fit models, set using the \code{model_type} argument:
#' "independent" fits a separate, independent intercept and slope for each value of
#' \code{identifier_column}; "random_effect" fits an individual-level random effect for both the
#' intercept and the slope; "grouped_random_effect" fits an individual-level random effect for
#' the intercept, a group-level fixed effect for each unique value of \code{group_column}, and
#' an individual-level random effect around the group means.
#' @param cpeptide_auc_data data frame containing the C-peptide data. Should contain a unique subject identifer, a numeric column for the timing of visits, and C-peptide AUC values. Any non-NA values included in this data frame will be used, so filtering should be done before passing the data to this function.
#' @param model_type character, the type(s) of model to fit. Options are "independent", "random_effect", and "grouped_random_effect". "independent" uses a simple fixed-effects model with slopes and intercepts for each subject. "random_effect" uses a mixed-effects model with subject-level random intercepts and slopes. "grouped_random_effect" uses a mixed-effects model like "random_effect", but with group-level fixed effects for the slopes.
#' @param identifier_column character or numeric, the column containing the subject identifiers. Defaults to "subject". If the contents of the specified column are numeric, they are coerced to character class, with a warning.
#' @param time_column character or numeric, the column with the time variable. Should be numeric and based on a baseline visit, as intercept values only make sense if they are based on a common scale. Default is "cpeptide_study_day".
#' @param auc_column character or numeric, the column containing the C-peptide AUC values. Data should be transformed to whatever form the model is to be fit to (typically log-transformed). Defaults to "auc".
#' @param group_column character or numeric, the column containing the subject grouping. Required if \code{model_type} includes "grouped_random_effect" (an informative error is given if it is missing or not a column of \code{cpeptide_auc_data}), and ignored otherwise.
#' @import stats
#' @import lme4
#' @export
#' @return a list containing, for each value of \code{model_type}, an element with the model fit(s) (as $model) and and a data frame with the extracted slopes and intercepts for each subject (as $rates). Slopes are given in the units of \code{auc_column} / unit of \code{time_column}.
calc_Cpeptide_rates <-
  function(cpeptide_auc_data, model_type = c("independent", "random_effect"),
           identifier_column = "subject", time_column = "cpeptide_study_day",
           auc_column = "auc",
           group_column) {
    
    # ensure character column names (necessary for dplyr functions)
    if (is.numeric(identifier_column)) identifier_column <- colnames(cpeptide_auc_data)[identifier_column]
    if (is.numeric(time_column)) time_column <- colnames(cpeptide_auc_data)[time_column]
    if (is.numeric(auc_column)) auc_column <- colnames(cpeptide_auc_data)[auc_column]
    if (!missing(group_column))
      if (is.numeric(group_column)) group_column <- colnames(cpeptide_auc_data)[group_column]
    
    # if identifier column is numeric, coerce it to a character vector
    if (is.numeric(cpeptide_auc_data[[identifier_column]])) {
      warning("Column `identifier_column` of the input data frame, which was specified ",
              "for subject identifiers, is numeric. ",
              "Coercing identifiers to character strings before fitting the models.")
      cpeptide_auc_data[[identifier_column]] <- as.character(cpeptide_auc_data[[identifier_column]])
    }
    
    
    # scale time variable for better model fitting
    time_scaled <-
      scale(cpeptide_auc_data[[time_column]], center = FALSE,
            scale = sd(cpeptide_auc_data[[time_column]], na.rm = TRUE))
    cpeptide_auc_data[[time_column]] <-
      as.vector(time_scaled)
    time.sd <- attr(time_scaled, "scaled:scale")

    
    model_type <- 
      match.arg(
        model_type, c("independent", "random_effect", "grouped_random_effect"),
        several.ok = TRUE)

    # the grouped model needs a grouping column that exists in the data
    if ("grouped_random_effect" %in% model_type) {
      if (missing(group_column) || is.null(group_column)) {
        stop(
          "calc_Cpeptide_rates with model_type = \"grouped_random_effect\" needs `group_column`, ",
          "the column assigning each subject to a group (e.g. treatment arm).",
          call. = FALSE)
      }
      if (!(length(group_column) == 1 && group_column %in% colnames(cpeptide_auc_data))) {
        stop(
          "`group_column` must name one column of `cpeptide_auc_data`; got ",
          paste0("\"", group_column, "\"", collapse = ", "), ". ",
          "Columns available: ", paste(colnames(cpeptide_auc_data), collapse = ", "), ".",
          call. = FALSE)
      }
    }

    cpeptide_models_rates <- list()
    
    # need to figure out how to structure the output
    if ("independent" %in% model_type) {
      cpeptide_models_rates[["independent"]] <- list()
      cpeptide_models_rates[["independent"]][["model"]] <-
        lm(
          formula(
            paste(paste0(auc_column, " ~ 0"),
                  identifier_column,
                  paste0(time_column, ":", identifier_column),
                  sep = " + ")),
          data = cpeptide_auc_data)
      cpeptide_models_rates[["independent"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_column]]),
          slope = as.numeric(NA),
          intercept = as.numeric(NA),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["independent"]][["rates"]])[1] <-
        identifier_column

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
      intercept_term_index <- which(term_labels == identifier_column)
      slope_term_index <- which(term_labels != identifier_column)
      coefficient_term_index <- independent_model$assign
      fitted_subjects <- independent_model$xlevels[[identifier_column]]

      subject_intercepts <- model_coefficients[coefficient_term_index == intercept_term_index]
      subject_slopes <- model_coefficients[coefficient_term_index == slope_term_index] / time.sd

      rates_row_in_fit <- match(
        as.character(cpeptide_models_rates[["independent"]][["rates"]][[identifier_column]]),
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
              paste(paste0(auc_column, " ~ 1"),
                    paste0("(1|", identifier_column, ")"),
                    time_column,
                    paste0("(", time_column, "-1|", identifier_column, ")"),
                    sep = " + ")),
          data = cpeptide_auc_data)
      
      cpeptide_models_rates[["random_effect"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_column]]),
          slope = as.numeric(NA),
          intercept = as.numeric(NA),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["random_effect"]][["rates"]])[1] <-
        identifier_column
      
      for (i in 1:nrow(cpeptide_models_rates[["random_effect"]][["rates"]])) {
        if (cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_column] %in%
            rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]]))
          if (
            sum(!is.na(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]])[
              match(
                cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_column],
                rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]])),]) == 2) {
            
            cpeptide_models_rates[["random_effect"]][["rates"]][i, "slope"] <-
              coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]][
                match(cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_column],
                      rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]])),
                time_column] / time.sd
            cpeptide_models_rates[["random_effect"]][["rates"]][i, "intercept"] <-
              coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]][
                match(cpeptide_models_rates[["random_effect"]][["rates"]][i, identifier_column],
                      rownames(coef(cpeptide_models_rates[["random_effect"]][["model"]])[[identifier_column]])),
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
              paste(paste0(auc_column, " ~ 1"),
                    paste0("(1|", identifier_column, ")"),
                    time_column,
                    paste0(time_column, ":", group_column),
                    paste0("(", time_column, "-1|", identifier_column, ")"),
                    sep = " + ")),
          data = cpeptide_auc_data)
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]] <-
        data.frame(
          unique(cpeptide_auc_data[[identifier_column]]),
          stringsAsFactors = FALSE)
      colnames(cpeptide_models_rates[["grouped_random_effect"]][["rates"]])[1] <-
        identifier_column
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][[group_column]] <-
        cpeptide_auc_data[[group_column]][
          match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][[identifier_column]],
                cpeptide_auc_data[[identifier_column]])]
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][["slope"]] <- as.numeric(NA)
      cpeptide_models_rates[["grouped_random_effect"]][["rates"]][["intercept"]] <- as.numeric(NA)
      
      for (i in 1:nrow(cpeptide_models_rates[["grouped_random_effect"]][["rates"]])) {
        if (cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_column] %in%
            rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]]))
          if (
            sum(!is.na(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])[
              match(
                cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_column],
                rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])),]) == 
            ncol(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])) {
            
            cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, "slope"] <-
              ((coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]][
                match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_column],
                      rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])),
                time_column]) +
                 (sum(
                   coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]][
                     match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_column],
                           rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])),
                     str_detect(colnames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]]),
                                paste0(time_column, ":", group_column))] *
                     (str_replace_all(
                       grep(paste0(time_column, ":", group_column),
                            colnames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]]),
                            value = TRUE),
                       paste0(time_column, ":", group_column), "") %in%
                        cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, group_column])))) / time.sd
            
            cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, "intercept"] <-
              coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]][
                match(cpeptide_models_rates[["grouped_random_effect"]][["rates"]][i, identifier_column],
                      rownames(coef(cpeptide_models_rates[["grouped_random_effect"]][["model"]])[[identifier_column]])),
                "(Intercept)"]
          }
      }
    }
    return(cpeptide_models_rates)
  }