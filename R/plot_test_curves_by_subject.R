#' Plot MMTT or OGTT curves by subject
#'
#' This function plots mixed meal tolerance test (MMTT) or oral glucose tolerance test (OGTT)
#' curves, one panel per subject, with one curve per visit. Subjects are divided across pages
#' for legibility, and the plots are returned and, optionally, written to a multi-page PDF.
#'
#' Curves are colored by visit. If \code{visit_colname} holds dates or numbers (e.g. study day),
#' the color shows the time since the subject's first visit (in days for dates; in the units of
#' \code{visit_colname} for numbers). If it holds text or a factor (e.g. "baseline", "12 months"),
#' each visit gets its own color.
#'
#' Rows with a missing subject, visit, timepoint or value are dropped, with a message giving the
#' number dropped.
#'
#' @param data data frame containing the MMTT or OGTT values for a single measurement (e.g.
#'   C-peptide), in long or wide format (see \code{input_format}). Filter to one measurement
#'   before plotting.
#' @param input_format character, the layout of \code{data}. "long" (default) has one row per
#'   subject, visit and timepoint, with the timepoint and value in their own columns. "wide" has
#'   one row per subject and visit, with each timepoint in its own column, named with the prefix
#'   given in \code{value_colname} (see \code{value_colname}).
#' @param subject_colname character or numeric, the name or number of the column containing the
#'   subject identifiers. Defaults to "subject".
#' @param visit_colname character or numeric, the name or number of the column identifying each
#'   visit (one test per subject per visit): a date, a number such as study day, or a label.
#'   Defaults to "visit".
#' @param timepoint_colname character or numeric, the name or number of the column containing the
#'   minutes within the test (e.g. 0, 15, 30, ..., 120). Used only if \code{input_format} is
#'   "long". Defaults to "timepoint".
#' @param value_colname character or numeric. If \code{input_format} is "long", the name or number
#'   of the column containing the measured values. If "wide", the text prefix of the timepoint
#'   column names: a timepoint column is named exactly the prefix, an optional separator, and the
#'   minute value, as in \code{\link{calc_AUC}}; a separator ("_", ".", "-" or "m") means minutes
#'   before 0, so with prefix "pep", columns "pep_10", "pep0" and "pep30" are -10, 0 and 30
#'   minutes. Timepoint columns may be in any order, except that a column read as before 0
#'   minutes must not come after a column at 0 minutes or later, and each minute value may appear
#'   only once. Defaults to "value".
#' @param subjects_per_page numeric, a whole number of 1 or more: the number of subjects (panels)
#'   on each page. Defaults to 12.
#' @param subject_order character, the order of subjects across panels and pages: "random"
#'   (default; shuffled using \code{seed}), "sorted" (by identifier), or "as_given" (in order of
#'   first appearance in \code{data}).
#' @param seed numeric, random seed for the shuffling when \code{subject_order} is "random", so
#'   that the same data and seed always give the same pages. Note that this sets the session's
#'   random number seed (\code{set.seed(seed)}). Ignored for other orders. Defaults to 1.
#' @param y_label character, the y-axis label, e.g. "C-peptide (ng/mL)". Defaults to "Value".
#' @param reference_line numeric or NULL, the y value(s) at which to draw a horizontal red
#'   reference line on every panel (e.g. a detection threshold). NULL (default) draws no line.
#' @param file_name character or NULL, the path of a PDF file to write, with one page per page of
#'   subjects. NULL (default) writes no file.
#' @param pdf_width numeric, width of the PDF pages in inches. Defaults to 12.
#' @param pdf_height numeric, height of the PDF pages in inches. Defaults to 8.
#' @importFrom rlang .data
#' @export
#' @return invisibly, a list with two elements: \code{plots}, a list of \code{ggplot} objects, one
#'   per page (named "page 1", "page 2", ...), which can be displayed with \code{print()}; and
#'   \code{data}, the plotted data in long format, with columns \code{subject}, \code{visit},
#'   \code{timepoint}, \code{value}, \code{time_since_first_visit} (NA when visits are labels),
#'   and \code{page}.
#' @usage
#' plot_test_curves_by_subject(
#'   data,
#'   input_format      = "long",
#'   subject_colname    = "subject",
#'   visit_colname      = "visit",
#'   timepoint_colname  = "timepoint",
#'   value_colname      = "value",
#'   subjects_per_page = 12,
#'   subject_order     = "random",
#'   seed              = 1,
#'   y_label           = "Value",
#'   reference_line    = NULL,
#'   file_name         = NULL,
#'   pdf_width         = 12,
#'   pdf_height        = 8)
plot_test_curves_by_subject <- function(data,
                                        input_format      = "long",
                                        subject_colname    = "subject",
                                        visit_colname      = "visit",
                                        timepoint_colname  = "timepoint",
                                        value_colname      = "value",
                                        subjects_per_page = 12,
                                        subject_order     = "random",
                                        seed              = 1,
                                        y_label           = "Value",
                                        reference_line    = NULL,
                                        file_name         = NULL,
                                        pdf_width         = 12,
                                        pdf_height        = 8) {
  function_name <- "plot_test_curves_by_subject"

  # ── Check arguments ─────────────────────────────────────────────────────────
  checkmate::assert_data_frame(data)
  input_format <- match.arg(input_format, choices = c("long", "wide"))
  subject_order <- match.arg(subject_order, choices = c("random", "sorted", "as_given"))
  checkmate::assert_int(subjects_per_page, lower = 1)
  checkmate::assert_number(seed)
  checkmate::assert_string(y_label)
  checkmate::assert_numeric(reference_line, finite = TRUE, any.missing = FALSE, min.len = 1,
                            null.ok = TRUE)
  checkmate::assert_string(file_name, null.ok = TRUE)
  checkmate::assert_number(pdf_width, lower = 0)
  checkmate::assert_number(pdf_height, lower = 0)

  subject_colname <- resolve_column_name(data, subject_colname, "subject_colname", "data")
  visit_colname <- resolve_column_name(data, visit_colname, "visit_colname", "data")

  # ── Put the data in one long layout: subject, visit, timepoint, value ───────
  if (input_format == "long") {
    timepoint_colname <- resolve_column_name(data, timepoint_colname, "timepoint_colname", "data")
    value_colname <- resolve_column_name(data, value_colname, "value_colname", "data")
    plot_data <- data.frame(
      subject   = data[[subject_colname]],
      visit     = data[[visit_colname]],
      timepoint = data[[timepoint_colname]],
      value     = data[[value_colname]],
      stringsAsFactors = FALSE)
  } else {
    if (!(is.character(value_colname) && length(value_colname) == 1 && !is.na(value_colname))) {
      stop(
        "With input_format = \"wide\", `value_colname` must be the text prefix of the timepoint ",
        "column names (e.g. \"pep\" for columns \"pep0\", \"pep15\", ...), not a column number.",
        call. = FALSE)
    }
    timepoints <- find_timepoint_columns(
      colnames(data), prefix = value_colname, function_name = function_name, check_order = TRUE)
    if (nrow(timepoints) == 0) {
      stop(
        "With input_format = \"wide\", ", function_name, " found no timepoint columns named with ",
        "the prefix '", value_colname, "' (from `value_colname`), e.g. '", value_colname, "0' or '",
        value_colname, "30'. Columns of `data`: ", paste(colnames(data), collapse = ", "), ".",
        call. = FALSE)
    }
    # one block of rows per timepoint column, stacked
    plot_data <- do.call(rbind, lapply(seq_len(nrow(timepoints)), function(timepoint_index) {
      data.frame(
        subject   = data[[subject_colname]],
        visit     = data[[visit_colname]],
        timepoint = timepoints$timepoint_val[timepoint_index],
        value     = data[[timepoints$timepoint_col[timepoint_index]]],
        stringsAsFactors = FALSE)
    }))
  }

  if (!is.numeric(plot_data$timepoint)) {
    stop("`timepoint_colname` must contain numbers (minutes within the test).", call. = FALSE)
  }
  if (!is.numeric(plot_data$value)) {
    stop(
      "The values to plot (from `value_colname`) must be numbers; values such as \"<0.01\" must be ",
      "resolved first.",
      call. = FALSE)
  }
  visit_is_time <- inherits(plot_data$visit, c("Date", "POSIXt")) || is.numeric(plot_data$visit)
  if (!(visit_is_time || is.character(plot_data$visit) || is.factor(plot_data$visit))) {
    stop(
      "`visit_colname` must contain dates, numbers, text or a factor; got class ",
      paste(class(plot_data$visit), collapse = "/"), ".",
      call. = FALSE)
  }

  # ── Drop incomplete rows ────────────────────────────────────────────────────
  row_is_complete <- !is.na(plot_data$subject) & !is.na(plot_data$visit) &
    !is.na(plot_data$timepoint) & !is.na(plot_data$value)
  if (any(!row_is_complete)) {
    message(
      function_name, ": dropped ", sum(!row_is_complete), " of ", length(row_is_complete),
      " row(s) with a missing subject, visit, timepoint or value.")
  }
  plot_data <- plot_data[row_is_complete, , drop = FALSE]
  if (nrow(plot_data) == 0) {
    stop(function_name, ": no complete rows to plot.", call. = FALSE)
  }

  # ── Visit color: time since each subject's first visit, or the visit label ──
  if (visit_is_time) {
    first_visit <- stats::ave(
      as.numeric(plot_data$visit), plot_data$subject, FUN = min)
    plot_data$time_since_first_visit <- as.numeric(plot_data$visit) - first_visit
    if (inherits(plot_data$visit, "POSIXt")) {
      # date-times are stored in seconds; show days
      plot_data$time_since_first_visit <- plot_data$time_since_first_visit / (24 * 60 * 60)
    }
    color_title <- if (inherits(plot_data$visit, c("Date", "POSIXt"))) {
      "Days since first visit"
    } else {
      paste0(visit_colname, " since first visit")
    }
  } else {
    plot_data$time_since_first_visit <- NA_real_
    color_title <- visit_colname
  }

  # ── Order subjects and assign pages ─────────────────────────────────────────
  subjects <- unique(plot_data$subject)
  if (subject_order == "random") {
    set.seed(seed)
    # sample.int() on positions, rather than sample(subjects): sample(n) for a single number n
    # would shuffle 1:n
    subjects <- subjects[sample.int(length(subjects))]
  } else if (subject_order == "sorted") {
    subjects <- sort(subjects)
  }
  page_of_subject <- ceiling(seq_along(subjects) / subjects_per_page)
  plot_data$page <- page_of_subject[match(plot_data$subject, subjects)]
  plot_data <- plot_data[order(plot_data$page, match(plot_data$subject, subjects),
                               as.numeric(plot_data$timepoint)), , drop = FALSE]
  rownames(plot_data) <- NULL

  # ── Build one plot per page ─────────────────────────────────────────────────
  n_pages <- max(page_of_subject)
  plots <- list()
  for (page in seq_len(n_pages)) {
    page_data <- plot_data[plot_data$page == page, , drop = FALSE]
    # panels in subject order; one curve per subject and visit
    page_data$subject_panel <- factor(
      as.character(page_data$subject),
      levels = as.character(subjects[page_of_subject == page]))
    page_data$curve <- paste(page_data$subject, page_data$visit, sep = "_")
    page_data$visit_color <- if (visit_is_time) page_data$time_since_first_visit else
      factor(page_data$visit)

    page_plot <- ggplot2::ggplot(
      page_data,
      ggplot2::aes(x = .data$timepoint, y = .data$value, group = .data$curve,
                   color = .data$visit_color)) +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::facet_wrap(ggplot2::vars(.data$subject_panel)) +
      ggplot2::scale_x_continuous(breaks = sort(unique(page_data$timepoint))) +
      ggplot2::theme_bw() +
      ggplot2::labs(
        x = "Time within test (minutes)", y = y_label, color = color_title,
        title = paste0("Page ", page, " of ", n_pages))
    page_plot <- page_plot +
      if (visit_is_time) ggplot2::scale_color_viridis_c() else ggplot2::scale_color_viridis_d()
    if (!is.null(reference_line)) {
      page_plot <- page_plot + ggplot2::geom_hline(yintercept = reference_line, color = "red")
    }
    plots[[paste("page", page)]] <- page_plot
  }

  # ── Optionally write the PDF ────────────────────────────────────────────────
  if (!is.null(file_name)) {
    grDevices::pdf(file_name, width = pdf_width, height = pdf_height)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (page_plot in plots) print(page_plot)
  }

  invisible(list(plots = plots, data = plot_data))
}
