#' Generate quantitative response (QR) prediction interval plots for treated and placebo subjects
#'
#' This function computes prediction intervals around each subject's quantitative response (QR)
#' estimate and generates waterfall plots showing individual-level QR values with uncertainty
#' bounds. QR measures the difference between a subject's observed log-transformed AUC response
#' and the trajectory expected under placebo; prediction intervals around this estimate are used
#' to classify subjects as responders to therapy. Subjects whose entire prediction interval lies
#' above zero are classified as responders, indicating their response exceeds placebo expectation.
#' Plots can be stratified by study and prediction interval level, and optionally saved to PDF
#' or PNG files.
#'
#' @param data_to_add_QR_values_to data frame containing subject-level data, including AUC
#'   values at baseline and the response timepoint, age at baseline, and columns named
#'   \code{ID}, \code{Study_label}, and \code{Active_versus_Placebo}.
#' @param current_response_time numeric or character, the response (endpoint) time, measured from
#'   \code{baseline_date} (not from the start of the study), used to select the pre-fitted model.
#'   Stored models have response times of 90, 180 and 365 days after baseline. Give the number of
#'   days (e.g. \code{365}, \code{"365"} or \code{"365 days"}; must be exact), months (3, 6 or 12),
#'   weeks (13, 26 or 52) or 1 year, e.g. \code{"12 months"}, \code{"52 wks"} or \code{"1 yr"}.
#'   Units may be abbreviated ("mo", "mos", "wk", "wks", "yr", "yrs"); case is ignored.
#' @param baseline_date numeric or character, the baseline visit used to select the pre-fitted
#'   model. Stored models have baselines at 0, 180 and 365 days. Accepts the same forms as
#'   \code{current_response_time}; day 0 may also be given as \code{"baseline"},
#'   \code{"study baseline"}, \code{"randomization"}, \code{"screening"} or \code{"day 0"}, which
#'   are treated as equivalent.
#'   Some combinations of baseline and response time could not be fully estimated for lack of
#'   data (currently a baseline of 365 days with a response 90 days later); choosing one, or one
#'   without the residual standard deviation the prediction intervals need, is an error listing
#'   the combinations available.
#' @param mean_auc_baseline_colname character, the name of the column containing mean AUC at baseline.
#' @param mean_auc_response_colname character, the name of the column containing mean AUC at the
#'   response timepoint.
#' @param age_at_baseline_colname character, the name of the column containing age at baseline.
#' @details A subject missing any of baseline AUC, response AUC or age has a QR of \code{NA} and is
#'   left out of the plots and the returned plot data, with a warning listing how many values are
#'   missing in each column and the IDs of the subjects left out. Other subjects are unaffected.
#' @param QR_prediction_levels character vector, the prediction interval levels to compute and
#'   plot. Must be a subset of \code{c("55", "60", "65", "70", "80", "90", "95")}. A subject
#'   is classified as a responder at a given level if the lower bound of their QR prediction
#'   interval at that level exceeds zero. Defaults to \code{c("65", "80", "95")}.
#' @param groups_to_plot character vector, which treatment groups to include in the responder
#'   count annotation on each plot. Annotation for a group is suppressed if no subjects from
#'   that group are present in the data. Defaults to \code{c("Active", "Placebo")}.
#' @param study_label character or NULL, an optional single study label to restrict plotting to
#'   one study. If NULL (default), plots are generated for all studies in the data. More than one
#'   label is an error; to plot several studies, leave this NULL or filter the data first.
#' @param ylim numeric vector of length 2 or NULL, y-axis limits for the plots (e.g.
#'   \code{c(-0.5, 1)}). If NULL (default), limits are determined automatically.
#' @param width numeric, width of the output plot in inches. Defaults to 11.
#' @param height numeric, height of the output plot in inches. Defaults to 8.5.
#' @param base_size numeric, base font size for the plot theme. Defaults to 14.
#' @param positive_color character, color used for subjects classified as responders (i.e.
#'   whose entire QR prediction interval lies above zero). Defaults to \code{"darkred"}.
#' @param nonpositive_color character, color used for subjects not classified as responders.
#'   Defaults to \code{"grey70"}.
#' @param pdf_file character or NULL, file path for saving all plots to a single multi-page
#'   PDF. If NULL (default), no PDF is saved.
#' @param png_prefix character or NULL, file path prefix for saving individual plots as PNG
#'   files. If NULL (default), no PNG files are saved. Files are named using the prefix,
#'   study label, and prediction interval level.
#' @param png_units character, units for PNG dimensions, passed to \code{ggplot2::ggsave}.
#'   Defaults to \code{"in"}.
#' @param png_dpi numeric, resolution for PNG output in dots per inch. Defaults to 300.
#' @param show_sd logical, whether to include the placebo model's residual SD in the plot
#'   annotation. The residual SD is used to construct the prediction intervals. Defaults to TRUE.
#' @param mean_auc_baseline_col Deprecated; use \code{mean_auc_baseline_colname} instead. Giving both is an error.
#' @param mean_auc_response_col Deprecated; use \code{mean_auc_response_colname} instead. Giving both is an error.
#' @param age_at_baseline_col Deprecated; use \code{age_at_baseline_colname} instead. Giving both is an error.
#' @importFrom magrittr %>%
#' @importFrom rlang .data
#' @export
#' @return invisibly, a named list with three elements: \code{plots} (a named list of
#'   \code{ggplot} objects, one per study/prediction-level combination), \code{png_files} (a
#'   character vector of any PNG file paths written), and \code{plot_data} (the long-format
#'   data frame used for plotting, with one row per subject per prediction interval level,
#'   including the QR estimate, lower and upper interval bounds, and responder classification).
#' @usage
#' make_QR_prediction_intervals(
#'   data_to_add_QR_values_to,
#'   current_response_time,
#'   baseline_date,
#'   mean_auc_baseline_colname,
#'   mean_auc_response_colname,
#'   age_at_baseline_colname,
#'   QR_prediction_levels = c("65", "80", "95"),
#'   groups_to_plot       = c("Active", "Placebo"),
#'   study_label          = NULL,
#'   ylim                 = NULL,
#'   width                = 11,
#'   height               = 8.5,
#'   base_size            = 14,
#'   positive_color       = "darkred",
#'   nonpositive_color    = "grey70",
#'   pdf_file             = NULL,
#'   png_prefix           = NULL,
#'   png_units            = "in",
#'   png_dpi              = 300,
#'   show_sd              = TRUE,
#'   mean_auc_baseline_col = NULL,
#'   mean_auc_response_col = NULL,
#'   age_at_baseline_col   = NULL)
make_QR_prediction_intervals <- function(data_to_add_QR_values_to,
                                         current_response_time,
                                         baseline_date,
                                         mean_auc_baseline_colname,
                                         mean_auc_response_colname,
                                         age_at_baseline_colname,
                                         QR_prediction_levels = c("65", "80", "95"),
                                         groups_to_plot       = c("Active", "Placebo"),
                                         study_label          = NULL,
                                         ylim                 = NULL,
                                         width                = 11,
                                         height               = 8.5,
                                         base_size            = 14,
                                         positive_color       = "darkred",
                                         nonpositive_color    = "grey70",
                                         pdf_file             = NULL,
                                         png_prefix           = NULL,
                                         png_units            = "in",
                                         png_dpi              = 300,
                                         show_sd              = TRUE,
                                         # deprecated names, kept for now
                                         mean_auc_baseline_col = NULL,
                                         mean_auc_response_col = NULL,
                                         age_at_baseline_col   = NULL) {
  
  # accept the deprecated argument names (before the rename to _colname), with a warning
  mean_auc_baseline_colname <- resolve_renamed_argument(
    mean_auc_baseline_colname, !missing(mean_auc_baseline_colname), mean_auc_baseline_col, !missing(mean_auc_baseline_col),
    "mean_auc_baseline_colname", "mean_auc_baseline_col", "make_QR_prediction_intervals")
  mean_auc_response_colname <- resolve_renamed_argument(
    mean_auc_response_colname, !missing(mean_auc_response_colname), mean_auc_response_col, !missing(mean_auc_response_col),
    "mean_auc_response_colname", "mean_auc_response_col", "make_QR_prediction_intervals")
  age_at_baseline_colname <- resolve_renamed_argument(
    age_at_baseline_colname, !missing(age_at_baseline_colname), age_at_baseline_col, !missing(age_at_baseline_col),
    "age_at_baseline_colname", "age_at_baseline_col", "make_QR_prediction_intervals")

  # ── Input validation ─────────────────────────────────────────────────────────
  all_qr_levels <- c("95", "90", "80", "70", "65", "60", "55")
  if (!all(QR_prediction_levels %in% all_qr_levels)) {
    stop("QR_prediction_levels must contain only: '95', '90', '80', '70', '65', '60', '55'.")
  }
  # one study at a time: comparing a vector of labels with `==` would recycle it down the rows
  # and silently keep only alternating rows
  if (!is.null(study_label) &&
      !(is.character(study_label) && length(study_label) == 1 && !is.na(study_label))) {
    stop(
      "`study_label` must be NULL (all studies) or a single study label; got ",
      length(study_label), " value(s). To plot several studies, leave `study_label` as NULL, or ",
      "filter the data to those studies first.",
      call. = FALSE)
  }
  if (!is.null(ylim)) {
    if (!is.numeric(ylim) || length(ylim) != 2 || any(!is.finite(ylim))) {
      stop("ylim must be NULL or a numeric vector of length 2, e.g. c(-0.5, 1).")
    }
  }
  
  z_values <- c(
    "95" = 1.960, "90" = 1.645, "80" = 1.281, "70" = 1.036,
    "65" = 0.935, "60" = 0.841, "55" = 0.755
  )
  z_values <- z_values[QR_prediction_levels]
  
  # ── Pull model info from sysdata ─────────────────────────────────────────────
  # baseline_date and current_response_time may be given as days or as text such as "6 months"
  # prediction intervals need the model's residual standard deviation as well as its coefficients
  selected_model <- select_QR_model(baseline_date, current_response_time, require_sigma = TRUE)
  coefs          <- selected_model$coef
  sigma_hat      <- selected_model$sigma_hat
  
  # ── Compute fitted placebo values and SE ─────────────────────────────────────
  # Fitted placebo values; NA where baseline AUC or age is missing
  fitted_placebo_vals <- calc_QR_placebo_estimates(
    data_to_add_QR_values_to, coefs, mean_auc_baseline_colname, age_at_baseline_colname)

  QR_dat <- data_to_add_QR_values_to %>%
    dplyr::mutate(
      log_mean_AUC_baseline = log(.data[[mean_auc_baseline_colname]] + 1),
      log_mean_AUC_response = log(.data[[mean_auc_response_colname]] + 1),
      lm_placebo_estimates  = fitted_placebo_vals,
      lm_estimated_te       = log_mean_AUC_response - lm_placebo_estimates,
      lm_estimated_te_se    = sigma_hat
    )
  
  # ── Optional study filter ─────────────────────────────────────────────────────
  if (!is.null(study_label)) {
    QR_dat <- QR_dat %>% dplyr::filter(Study_label == study_label)
  }
  if (nrow(QR_dat) == 0) {
    stop("No data remained after filtering. Check study_label or input data.")
  }

  # A missing baseline AUC, response AUC or age gives NA QR, so that subject is left out of the
  # plots (by the finite-value filter below); say so. Checked after the study filter, so only
  # subjects that would otherwise be plotted are reported.
  warn_missing_QR_inputs(
    QR_dat, mean_auc_baseline_colname, mean_auc_response_colname, age_at_baseline_colname,
    function_name = "make_QR_prediction_intervals",
    observation_labels = QR_dat$ID,
    consequence = "their QR is NA and they are left out of the plots and plot data")
  
  # ── Build one row per (patient × QR level) ────────────────────────────────────
  plot_dat <- purrr::map_dfr(names(z_values), function(nm) {
    z_val <- z_values[[nm]]
    QR_dat %>%
      dplyr::mutate(
        QR_level      = paste0("QR ", nm, " prediction interval"),
        QR_estimate   = lm_estimated_te,
        QR_lower      = lm_estimated_te - z_val * lm_estimated_te_se,
        QR_upper      = lm_estimated_te + z_val * lm_estimated_te_se,
        Responder     = QR_lower > 0,
        interval_sign = ifelse(QR_lower > 0, "positive", "nonpositive"),
        point_sign    = ifelse(QR_estimate > 0, "positive", "nonpositive")
      ) %>%
      dplyr::select(
        ID, Study_label, Active_versus_Placebo,
        QR_level, QR_estimate, QR_lower, QR_upper,
        Responder, interval_sign, point_sign
      )
  }) %>%
    dplyr::filter(is.finite(QR_estimate), is.finite(QR_lower), is.finite(QR_upper)) %>%
    dplyr::mutate(
      Active_versus_Placebo = factor(
        dplyr::case_when(
          Active_versus_Placebo == "Active"  ~ "Treated",
          Active_versus_Placebo == "Placebo" ~ "Placebo",
          TRUE ~ as.character(Active_versus_Placebo)
        ),
        levels = c("Placebo", "Treated")
      ),
      interval_sign = factor(interval_sign, levels = c("nonpositive", "positive")),
      point_sign    = factor(point_sign,    levels = c("nonpositive", "positive"))
    )
  
  if (nrow(plot_dat) == 0) {
    stop("No finite QR intervals could be constructed from the data.")
  }
  
  # ── Annotation helper ─────────────────────────────────────────────────────────
  build_annotation_text <- function(study_dat, sigma_hat, groups_to_plot, show_sd) {
    lines <- character(0)
    if (show_sd) {
      lines <- c(lines, paste0("Residual SD: ", round(sigma_hat, 3)))
    }
    if ("Placebo" %in% groups_to_plot && any(study_dat$Active_versus_Placebo == "Placebo", na.rm = TRUE)) {
      n_tot  <- sum(study_dat$Active_versus_Placebo == "Placebo", na.rm = TRUE)
      n_resp <- sum(study_dat$Active_versus_Placebo == "Placebo" & study_dat$Responder, na.rm = TRUE)
      pct    <- round(100 * n_resp / n_tot, 1)
      lines  <- c(lines, paste0("Placebos called as responders: ", n_resp, " / ", n_tot, " (", pct, "%)"))
    }
    if ("Active" %in% groups_to_plot && any(study_dat$Active_versus_Placebo == "Treated", na.rm = TRUE)) {
      n_tot  <- sum(study_dat$Active_versus_Placebo == "Treated", na.rm = TRUE)
      n_resp <- sum(study_dat$Active_versus_Placebo == "Treated" & study_dat$Responder, na.rm = TRUE)
      pct    <- round(100 * n_resp / n_tot, 1)
      lines  <- c(lines, paste0("Treatment group responders: ", n_resp, " / ", n_tot, " (", pct, "%)"))
    }
    paste(lines, collapse = "\n")
  }
  
  # ── Plotting ──────────────────────────────────────────────────────────────────
  qr_levels_ordered <- paste0("QR ", all_qr_levels, " prediction interval")
  qr_levels_ordered <- qr_levels_ordered[all_qr_levels %in% QR_prediction_levels]
  
  png_files <- character(0)
  plot_list <- list()
  
  make_one_plot <- function(study_dat, plot_title) {
    study_dat <- study_dat %>%
      dplyr::arrange(dplyr::desc(QR_estimate)) %>%
      dplyr::mutate(patient_order = dplyr::row_number())
    
    annotation_text <- build_annotation_text(study_dat, sigma_hat, groups_to_plot, show_sd)
    x_annot <- if (nrow(study_dat) > 0) max(study_dat$patient_order) else 1
    y_annot <- if (!is.null(ylim)) ylim[2] else max(study_dat$QR_upper, na.rm = TRUE)
    
    p <- ggplot2::ggplot(study_dat, ggplot2::aes(x = patient_order, y = QR_estimate)) +
      ggplot2::geom_hline(yintercept = 0, linetype = 2) +
      ggplot2::geom_linerange(
        ggplot2::aes(ymin = QR_lower, ymax = QR_upper, color = interval_sign),
        linewidth = 0.4
      ) +
      ggplot2::geom_point(ggplot2::aes(color = point_sign), size = 1.5) +
      ggplot2::scale_color_manual(
        values = c("nonpositive" = nonpositive_color, "positive" = positive_color),
        guide  = "none"
      ) +
      ggplot2::coord_cartesian(ylim = ylim) +
      ggplot2::theme_bw(base_size = base_size) +
      ggplot2::labs(title = plot_title, x = "Patients", y = "QR value") +
      ggplot2::theme(
        axis.text.x  = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank(),
        plot.title   = ggplot2::element_text(hjust = 0.5)
      )
    
    if (nzchar(annotation_text)) {
      p <- p + ggplot2::annotate(
        "text", x = x_annot, y = y_annot, label = annotation_text,
        hjust = 1, vjust = 1.2, size = base_size / 3.2
      )
    }
    p
  }
  
  if (!is.null(pdf_file) && nzchar(pdf_file)) {
    grDevices::pdf(pdf_file, width = width, height = height, onefile = TRUE)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  
  all_studies <- if (!is.null(study_label)) study_label else unique(plot_dat$Study_label)
  
  for (current_study in all_studies) {
    for (current_qr in qr_levels_ordered) {
      
      QR_val    <- stringr::str_split_i(current_qr, " ", 2)
      study_dat <- plot_dat %>%
        dplyr::filter(Study_label == current_study, QR_level == current_qr)
      
      if (nrow(study_dat) == 0) next
      
      plot_title <- paste0(current_study, " PI", QR_val)
      p          <- make_one_plot(study_dat, plot_title)
      list_key   <- paste(current_study, current_qr, sep = " | ")
      plot_list[[list_key]] <- p
      
      print(p)
      
      if (!is.null(png_prefix) && nzchar(png_prefix)) {
        current_png <- paste0(
          png_prefix, "_",
          gsub("[^A-Za-z0-9]+", "_", current_study),
          "_QR_", QR_val, ".png"
        )
        ggplot2::ggsave(current_png, plot = p, width = width, height = height,
                        units = png_units, dpi = png_dpi)
        png_files <- c(png_files, current_png)
      }
    }
  }
  
  invisible(list(
    plots     = plot_list,
    png_files = png_files,
    plot_data = plot_dat
  ))
}