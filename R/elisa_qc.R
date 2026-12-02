# Internal ELISA QC checks on the long table from elisa_read_curated().

# Per analyte: values (n), below / above the quantification range
# (OOR< / OOR> status) and numeric values under the LLOQ / over the ULOQ.
elisa_qc_range_ <- function(data) {
  data |>
    dplyr::summarise(
      n = dplyr::n(),
      n_oor_low = sum(result_status == "OOR<", na.rm = TRUE),
      n_oor_high = sum(result_status == "OOR>", na.rm = TRUE),
      n_below_lloq = sum(value < lloq, na.rm = TRUE),
      n_above_uloq = sum(value > uloq, na.rm = TRUE),
      .by = analyte
    ) |>
    dplyr::mutate(dplyr::across(!analyte, as.integer)) |>
    dplyr::arrange(analyte)
}

# `data` plus `timepoint` and `range`, a factor classifying every replicate
# value: OOR< / OOR> (instrument status), < LLOQ / > ULOQ (numeric value
# outside the quantification limits), in range, or empty (no value, status ok).
elisa_qc_range_class_ <- function(data) {
  lv <- c("OOR<", "< LLOQ", "in range", "> ULOQ", "OOR>", "empty")
  data |>
    dplyr::mutate(
      timepoint = qc_timepoint_(collected_at),
      range = dplyr::case_when(
        result_status %in% c("OOR<", "OOR>") ~ result_status,
        is.na(value) ~ "empty",
        !is.na(lloq) & value < lloq ~ "< LLOQ",
        !is.na(uloq) & value > uloq ~ "> ULOQ",
        .default = "in range"
      ),
      range = factor(range, levels = lv)
    )
}

# Horizontal stacked bars of counts `n` per analyte (y) filled by `fill_col`;
# facets timepoint (plus tissue if several). `colours` = named fill values.
elisa_qc_bar_plot_ <- function(counts, fill_col, colours) {
  counts$timepoint <- factor(counts$timepoint,
                             levels = qc_timepoint_levels_(counts$timepoint))
  counts$analyte <- factor(counts$analyte,
                           levels = rev(sort(unique(counts$analyte))))
  cols <- if (length(unique(counts$tissue)) > 1) {
    ggplot2::vars(tissue, timepoint)
  } else {
    ggplot2::vars(timepoint)
  }
  ggplot2::ggplot(counts, ggplot2::aes(x = n, y = analyte,
                                       fill = .data[[fill_col]])) +
    ggplot2::geom_col(position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::facet_grid(cols = cols) +
    ggplot2::scale_fill_manual(values = colours, drop = TRUE) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::labs(x = "replicate values", y = NULL, fill = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")
}

# Figure height (inches) for a bar plot with `n_analytes` bars per panel.
elisa_qc_bar_height_ <- function(n_analytes) {
  max(2.5, 0.3 * n_analytes + 1.5)
}

# Replicate values per analyte x tissue x timepoint: with a value, empty
# because reported out of range, or missing (empty, status ok).
elisa_qc_empty_plot_ <- function(data) {
  lv <- c("value", "empty: OOR", "empty: missing")
  counts <- data |>
    dplyr::mutate(
      timepoint = qc_timepoint_(collected_at),
      status = dplyr::case_when(
        !is.na(value) ~ "value",
        result_status %in% c("OOR<", "OOR>") ~ "empty: OOR",
        .default = "empty: missing"
      ),
      status = factor(status, levels = lv)
    ) |>
    dplyr::count(analyte, tissue, timepoint, status)
  elisa_qc_bar_plot_(counts, "status", c(
    "value" = "grey75", "empty: OOR" = "darkorange", "empty: missing" = "red3"
  ))
}

# Replicate values per range class (elisa_qc_range_class_()) per analyte x
# tissue x timepoint.
elisa_qc_range_plot_ <- function(data) {
  counts <- elisa_qc_range_class_(data) |>
    dplyr::count(analyte, tissue, timepoint, range)
  elisa_qc_bar_plot_(counts, "range", c(
    "OOR<" = "#08519c", "< LLOQ" = "#6baed6", "in range" = "grey75",
    "> ULOQ" = "#fc9272", "OOR>" = "#cb181d", "empty" = "grey92"
  ))
}

# CV (sd / mean x 100, percent) of every sample x analyte with >= 2 numeric
# replicates: mouse_ID, tissue, collected_at, analyte, n, cv, values.
elisa_qc_cv_ <- function(data) {
  data |>
    dplyr::filter(!is.na(value)) |>
    dplyr::summarise(
      n = dplyr::n(),
      cv = stats::sd(value) / mean(value) * 100,
      values = paste(format(value, trim = TRUE, digits = 4), collapse = ", "),
      .by = c(mouse_ID, tissue, collected_at, analyte)
    ) |>
    dplyr::filter(n >= 2, !is.na(cv))
}

# Samples x analyte whose replicate CV exceeds `max_cv`, highest first.
elisa_qc_replicates_ <- function(data, max_cv = 20) {
  elisa_qc_cv_(data) |>
    dplyr::filter(cv > max_cv) |>
    dplyr::select(!n) |>
    dplyr::arrange(dplyr::desc(cv))
}

# Jittered CVs (elisa_qc_cv_()) per analyte, facets timepoint (plus tissue if
# several); dashed line at `max_cv`, points above it red with a black
# mouse_ID label; samples in `excluded_keys` (qc_excluded_keys_()) drawn as
# crosses with a red label. NULL without any CV.
elisa_qc_cv_plot_ <- function(cv, max_cv = 20, excluded_keys = NULL) {
  if (nrow(cv) == 0) {
    return(NULL)
  }
  d <- cv
  d$timepoint <- qc_timepoint_(d$collected_at)
  d$.excluded <- qc_excluded_col_(qc_is_excluded_(d, excluded_keys), nrow(d))
  d$timepoint <- factor(d$timepoint, levels = qc_timepoint_levels_(d$timepoint))
  d$.high <- d$cv > max_cv
  d <- qc_add_labels_(d, d$.high)
  pos <- ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
  cols <- if (length(unique(d$tissue)) > 1) {
    ggplot2::vars(tissue, timepoint)
  } else {
    ggplot2::vars(timepoint)
  }
  ggplot2::ggplot(d, ggplot2::aes(x = analyte, y = cv)) +
    ggplot2::geom_hline(yintercept = max_cv, linetype = "dashed",
                        colour = "red3") +
    ggplot2::geom_point(ggplot2::aes(colour = .high, shape = .excluded),
                        position = pos, alpha = 0.7, size = 1.5) +
    qc_label_layers_(pos) +
    qc_excluded_shape_(d$.excluded) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "grey20",
                                            "TRUE" = "red3"),
                                 guide = "none") +
    ggplot2::facet_grid(cols = cols) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = NULL, y = "replicate CV (%)") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
}

# Adds a dashed LLOQ line per analyte facet (per tissue too when the plot
# splits by tissue) to the outlier plot from qc_table_plot_(). `scored` must
# carry `lloq`; missing or non-positive LLOQs (log axis) draw nothing.
elisa_qc_add_lloq_ <- function(p, scored, log_scale = FALSE) {
  if (is.null(p) || !"lloq" %in% names(scored)) {
    return(p)
  }
  by <- if (length(unique(p$data$tissue)) > 1) c("analyte", "tissue") else "analyte"
  lines <- scored |>
    dplyr::filter(!is.na(lloq), !isTRUE(log_scale) | lloq > 0) |>
    dplyr::distinct(dplyr::across(dplyr::all_of(c(by, "lloq"))))
  if (nrow(lines) == 0) {
    return(p)
  }
  lines$.row <- as.character(lines$analyte)
  p + ggplot2::geom_hline(
    data = lines, ggplot2::aes(yintercept = lloq),
    linetype = "dashed", colour = "grey30", inherit.aes = FALSE
  )
}

# Replicate means per sample x analyte; keeps every other column that is
# constant per sample (unit, LLOQ / ULOQ, joined group / batch columns).
elisa_qc_means_ <- function(data) {
  keys <- setdiff(names(data), c("replicate", "value", "result_status"))
  data |>
    dplyr::summarise(
      value = if (all(is.na(value))) NA_real_ else mean(value, na.rm = TRUE),
      .by = dplyr::all_of(keys)
    ) |>
    dplyr::relocate(value, .after = analyte)
}

# ---- incubation comparison ------------------------------------------------------
# Several reads of one plate (column `incubation`, e.g. 20min / 40min). Inputs
# are replicate means (elisa_qc_means_()) and the control-well rows set aside
# by elisa_prep_run() (info$controls: mouse_ID pos / neg / Blank).

# Reads in order of first appearance.
elisa_qc_reads_ <- function(x) unique(as.character(x$incubation))

# Saturation limit per analyte: its ULOQ when given, else `od_max`.
elisa_qc_limit_ <- function(means, od_max = 3) {
  means |>
    dplyr::summarise(
      limit = if (all(is.na(uloq))) od_max else uloq[!is.na(uloq)][1],
      .by = analyte
    )
}

# Median over timepoints of fun(values) computed per timepoint (NA if none).
elisa_qc_median_tp_ <- function(d, fun) {
  per_tp <- vapply(split(d, qc_timepoint_(d$collected_at)), fun, numeric(1))
  if (all(is.na(per_tp))) NA_real_ else stats::median(per_tp, na.rm = TRUE)
}

# IQR of the mouse values of one timepoint (NA with < 2 values).
elisa_qc_tp_iqr_ <- function(d) {
  v <- d$value[!is.na(d$value)]
  if (length(v) < 2L) NA_real_ else stats::IQR(v)
}

# (max - min group median) / pooled IQR of within-group centred values, for
# one timepoint; NA with < 2 groups holding values or a zero pooled IQR.
elisa_qc_tp_group_effect_ <- function(d, group_col) {
  d <- d[!is.na(d$value) & !is.na(d[[group_col]]), , drop = FALSE]
  if (length(unique(d[[group_col]])) < 2L) return(NA_real_)
  med <- stats::ave(d$value, d[[group_col]], FUN = stats::median)
  pooled <- stats::IQR(d$value - med)
  if (!is.finite(pooled) || pooled == 0) return(NA_real_)
  (max(med) - min(med)) / pooled
}

# Samples (mouse_ID, tissue, collected_at, analyte, incubation) with any
# replicate reported OOR> -- above the reader range, stored as NA values.
elisa_qc_oor_high_ <- function(data) {
  data |>
    dplyr::filter(result_status == "OOR>") |>
    dplyr::distinct(mouse_ID, tissue, collected_at, analyte, incubation)
}

# Sample key for matching OOR> flags (NA date = "end").
elisa_qc_sample_key_ <- function(x) {
  paste(x$mouse_ID, x$tissue, qc_timepoint_(x$collected_at), x$analyte,
        x$incubation, sep = "\r")
}

# One row per analyte x incubation: limit, near_max (share of samples with a
# mean >= 0.85 x limit or any OOR> replicate, from elisa_qc_oor_high_()),
# pos_neg / pos_blank (control means), median_iqr, group_effect (NA without
# group_col) and a note on missing / implausible controls.
elisa_qc_incubation_summary_ <- function(means, controls, od_max = 3,
                                         group_col = NULL, oor_high = NULL) {
  oor_keys <- if (is.null(oor_high)) character() else elisa_qc_sample_key_(oor_high)
  limits <- elisa_qc_limit_(means, od_max)
  ctrl <- if (is.null(controls) || nrow(controls) == 0L) {
    tibble::tibble(analyte = character(), incubation = character(),
                   ctrl = character(), value = numeric())
  } else {
    if (!"incubation" %in% names(controls)) {
      controls <- tidyr::crossing(dplyr::select(controls, !dplyr::any_of("incubation")),
                                  incubation = elisa_qc_reads_(means))
    }
    controls |>
      dplyr::mutate(ctrl = tolower(stringr::str_trim(mouse_ID))) |>
      dplyr::summarise(value = mean(value, na.rm = TRUE),
                       .by = c(analyte, incubation, ctrl))
  }
  ctrl_value <- function(a, i, id) {
    v <- ctrl$value[ctrl$analyte == a & ctrl$incubation == i & ctrl$ctrl == id]
    if (length(v) == 0L || is.na(v[1])) NA_real_ else v[1]
  }
  keys <- dplyr::distinct(means, analyte, incubation)
  rows <- purrr::pmap(keys, function(analyte, incubation) {
    d <- means[means$analyte == analyte & means$incubation == incubation, , drop = FALSE]
    limit <- limits$limit[limits$analyte == analyte]
    oor <- elisa_qc_sample_key_(d) %in% oor_keys
    counted <- !is.na(d$value) | oor
    near <- oor | (!is.na(d$value) & d$value >= 0.85 * limit)
    pos <- ctrl_value(analyte, incubation, "pos")
    neg <- ctrl_value(analyte, incubation, "neg")
    blank <- ctrl_value(analyte, incubation, "blank")
    note <- c(
      if (is.na(pos)) "no pos well",
      if (is.na(neg)) "no neg well",
      if (is.na(blank)) "no blank well",
      if (!is.na(blank) && !is.na(neg) && blank > neg) "blank > neg -- check the blank"
    )
    tibble::tibble(
      analyte = analyte, incubation = incubation, limit = limit,
      near_max = if (!any(counted)) NA_real_ else sum(near) / sum(counted),
      pos_neg = pos / neg, pos_blank = pos / blank,
      median_iqr = elisa_qc_median_tp_(d, elisa_qc_tp_iqr_),
      group_effect = if (is.null(group_col)) NA_real_ else
        elisa_qc_median_tp_(d, function(x) elisa_qc_tp_group_effect_(x, group_col)),
      note = paste(note, collapse = "; ")
    )
  })
  purrr::list_rbind(rows)
}

# Suggested read per analyte: lowest near_max; reads within 5 percentage points
# of the lowest are decided by the larger median_iqr ("spread"). `differs` =
# the suggestion is not `exported`.
elisa_qc_incubation_suggest_ <- function(summary, exported = NULL) {
  purrr::map(split(summary, summary$analyte), function(s) {
    s <- s[!is.na(s$near_max), , drop = FALSE]
    if (nrow(s) == 0L) {
      return(tibble::tibble(analyte = NA_character_, suggested = NA_character_,
                            reason = NA_character_, differs = NA))
    }
    close <- s[s$near_max <= min(s$near_max) + 0.05 + 1e-9, , drop = FALSE]
    if (nrow(close) > 1L && any(!is.na(close$median_iqr))) {
      pick <- close$incubation[which.max(close$median_iqr)]
      reason <- "spread"
    } else {
      pick <- s$incubation[which.min(s$near_max)]
      reason <- "near max"
    }
    tibble::tibble(analyte = s$analyte[1], suggested = pick, reason = reason,
                   differs = !is.null(exported) && !identical(pick, exported))
  }) |>
    purrr::list_rbind()
}

# Mouse values of every pair of reads (x = earlier read, y = later), coloured
# by timepoint; identity line, dashed limit lines, Spearman rho in the facet
# label. NULL with fewer than two reads.
elisa_qc_incubation_scatter_ <- function(means, od_max = 3, excluded_keys = NULL) {
  reads <- elisa_qc_reads_(means)
  if (length(reads) < 2L) return(NULL)
  wide <- means |>
    dplyr::select(mouse_ID, tissue, collected_at, analyte, incubation, value) |>
    tidyr::pivot_wider(names_from = incubation, values_from = value)
  pairs <- utils::combn(reads, 2L, simplify = FALSE)
  d <- purrr::map(pairs, function(p) {
    x <- wide[[p[1]]]; y <- wide[[p[2]]]
    tibble::tibble(mouse_ID = wide$mouse_ID, tissue = wide$tissue,
                   collected_at = wide$collected_at, analyte = wide$analyte,
                   pair = paste(p[1], "vs", p[2]), x = x, y = y)
  }) |>
    purrr::list_rbind() |>
    dplyr::filter(!is.na(x), !is.na(y))
  if (nrow(d) == 0L) return(NULL)
  d$timepoint <- qc_timepoint_(d$collected_at)
  d$timepoint <- factor(d$timepoint, levels = qc_timepoint_levels_(d$timepoint))
  d$.excluded <- qc_excluded_col_(qc_is_excluded_(d, excluded_keys), nrow(d))
  rho <- d |>
    dplyr::summarise(
      rho = if (dplyr::n() < 3L) NA_real_ else
        suppressWarnings(stats::cor(x, y, method = "spearman")),
      .by = c(analyte, pair)
    )
  d <- dplyr::left_join(d, rho, by = c("analyte", "pair")) |>
    dplyr::mutate(panel = paste0(pair, " (rho = ", format(round(rho, 2), nsmall = 2), ")"))
  lim <- elisa_qc_limit_(means, od_max)
  ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey60") +
    ggplot2::geom_hline(data = lim, ggplot2::aes(yintercept = limit),
                        linetype = "dashed", colour = "red3") +
    ggplot2::geom_vline(data = lim, ggplot2::aes(xintercept = limit),
                        linetype = "dashed", colour = "red3") +
    ggplot2::geom_point(ggplot2::aes(colour = timepoint, shape = .excluded),
                        alpha = 0.8, size = 2) +
    qc_excluded_shape_(d$.excluded) +
    ggplot2::facet_wrap(ggplot2::vars(analyte, panel), scales = "free") +
    ggplot2::labs(x = "earlier read", y = "later read", colour = "timepoint") +
    ggplot2::theme_bw()
}

# Mouse values per timepoint and read (jittered), control wells as labelled
# horizontal lines, dashed line at the limit. NULL without values.
elisa_qc_incubation_dist_ <- function(means, controls, od_max = 3,
                                      excluded_keys = NULL) {
  d <- means[!is.na(means$value), , drop = FALSE]
  if (nrow(d) == 0L) return(NULL)
  d$timepoint <- qc_timepoint_(d$collected_at)
  d$timepoint <- factor(d$timepoint, levels = qc_timepoint_levels_(d$timepoint))
  d$.excluded <- qc_excluded_col_(qc_is_excluded_(d, excluded_keys), nrow(d))
  d$incubation <- factor(d$incubation, levels = elisa_qc_reads_(means))
  lim <- elisa_qc_limit_(means, od_max)
  pos <- ggplot2::position_jitter(width = 0.15, height = 0, seed = 1)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = timepoint, y = value)) +
    ggplot2::geom_hline(data = lim, ggplot2::aes(yintercept = limit),
                        linetype = "dashed", colour = "red3") +
    ggplot2::geom_point(ggplot2::aes(shape = .excluded), position = pos,
                        alpha = 0.7, size = 1.5) +
    qc_excluded_shape_(d$.excluded)
  if (!is.null(controls) && nrow(controls) > 0L && "incubation" %in% names(controls)) {
    ctrl <- controls |>
      dplyr::filter(analyte %in% d$analyte, incubation %in% levels(d$incubation)) |>
      dplyr::summarise(value = mean(value, na.rm = TRUE),
                       .by = c(analyte, incubation, mouse_ID)) |>
      dplyr::filter(!is.na(value)) |>
      dplyr::mutate(incubation = factor(incubation, levels = levels(d$incubation)))
    if (nrow(ctrl) > 0L) {
      p <- p +
        ggplot2::geom_hline(data = ctrl, ggplot2::aes(yintercept = value),
                            colour = "steelblue", linewidth = 0.4) +
        ggplot2::geom_text(data = ctrl, ggplot2::aes(x = Inf, y = value, label = mouse_ID),
                           hjust = 1.1, vjust = -0.3, size = 3, colour = "steelblue",
                           inherit.aes = FALSE)
    }
  }
  p +
    ggplot2::facet_grid(rows = ggplot2::vars(analyte), cols = ggplot2::vars(incubation),
                        scales = "free_y") +
    ggplot2::labs(x = NULL, y = "value (replicate mean)") +
    ggplot2::theme_bw()
}
