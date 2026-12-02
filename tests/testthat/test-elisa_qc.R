fixture_data <- function() {
  suppressMessages(elisa_read_curated(
    test_path("..", "fixtures", "elisa_curated.xlsx"), tissue = "spleen"
  ))
}

test_that("qc_timepoint_ formats dates and NA as end", {
  expect_equal(qc_timepoint_(as.Date(c("2026-05-06", NA))), c("2026-05-06", "end"))
})

test_that("elisa_qc_range_ counts out-of-range values per analyte", {
  d <- fixture_data()
  r <- elisa_qc_range_(d)
  tnfa <- d[d$analyte == "TNFa", ]
  expect_equal(r$n_below_lloq[r$analyte == "TNFa"],
               sum(tnfa$value < tnfa$lloq, na.rm = TRUE))
  expect_equal(r$n_oor_low[r$analyte == "IL-2"], 1L)
  expect_named(r, c("analyte", "n", "n_oor_low", "n_oor_high",
                    "n_below_lloq", "n_above_uloq"))
})

test_that("elisa_qc_replicates_ lists samples above the CV threshold", {
  d <- fixture_data()
  hit <- elisa_qc_replicates_(d, max_cv = 5)
  expect_equal(hit$mouse_ID, "M1")
  expect_equal(hit$analyte, "TNFa")
  expect_equal(round(hit$cv, 1), 5.2)
  expect_match(hit$values, "4.2")
  expect_equal(nrow(elisa_qc_replicates_(d, max_cv = 20)), 0L)
})

test_that("elisa_qc_range_class_ classifies every replicate value", {
  d <- fixture_data()
  d$value[d$mouse_ID == "M2" & d$analyte == "IL-2" & d$replicate == 2] <- NA
  d$value[d$mouse_ID == "M2" & d$analyte == "IL-2" & d$replicate == 1] <- 300
  r <- elisa_qc_range_class_(d)
  expect_s3_class(r$range, "factor")
  expect_equal(levels(r$range),
               c("OOR<", "< LLOQ", "in range", "> ULOQ", "OOR>", "empty"))
  il2 <- r[r$analyte == "IL-2", ]
  expect_equal(as.character(il2$range),
               c("OOR<", "< LLOQ", "> ULOQ", "empty", "< LLOQ"))
  expect_true(all(r$range[r$analyte == "TNFa"] == "< LLOQ"))
  expect_true(all(r$timepoint %in% c("end", "2026-05-06")))
})

test_that("elisa_qc_empty_plot_ stacks value / OOR / missing per analyte", {
  d <- fixture_data()
  d$value[d$mouse_ID == "M2" & d$analyte == "TNFa" & d$replicate == 1] <- NA
  p <- elisa_qc_empty_plot_(d)
  expect_s3_class(p, "ggplot")
  n <- p$data |>
    dplyr::summarise(n = sum(n), .by = c(analyte, status))
  expect_equal(n$n[n$analyte == "IL-2" & n$status == "empty: OOR"], 1L)
  expect_equal(n$n[n$analyte == "TNFa" & n$status == "empty: missing"], 1L)
  expect_equal(sum(p$data$n), nrow(d))
})

test_that("elisa_qc_range_plot_ counts range classes per panel", {
  d <- fixture_data()
  p <- elisa_qc_range_plot_(d)
  expect_s3_class(p, "ggplot")
  expect_equal(sum(p$data$n), nrow(d))
  il2_end <- p$data[p$data$analyte == "IL-2" & p$data$timepoint == "end", ]
  expect_equal(il2_end$n[il2_end$range == "OOR<"], 1L)
  expect_equal(il2_end$n[il2_end$range == "in range"], 2L)
})

test_that("elisa_qc_cv_ returns every sample with >= 2 numeric replicates", {
  d <- fixture_data()
  cv <- elisa_qc_cv_(d)
  # M1 x IL-2 x end has one numeric replicate; dated samples have one
  expect_equal(nrow(cv), 3L)
  expect_setequal(paste(cv$mouse_ID, cv$analyte),
                  c("M1 TNFa", "M2 TNFa", "M2 IL-2"))
  expect_equal(cv$cv[cv$mouse_ID == "M1" & cv$analyte == "TNFa"],
               stats::sd(c(4.2, 3.9)) / mean(c(4.2, 3.9)) * 100)
})

test_that("elisa_qc_cv_plot_ labels only samples above the CV limit", {
  d <- fixture_data()
  p <- elisa_qc_cv_plot_(elisa_qc_cv_(d), max_cv = 5)
  expect_s3_class(p, "ggplot")
  expect_equal(p$data$.label[p$data$.label != ""], "M1")
  expect_true(all(p$data$.label[p$data$cv <= 5] == ""))
  expect_null(elisa_qc_cv_plot_(elisa_qc_cv_(d[d$replicate == 1, ]), 20))
})

test_that("elisa_qc_add_lloq_ draws one dashed LLOQ line per analyte", {
  m <- elisa_qc_means_(fixture_data())
  m$grp <- "g"
  s <- qc_table_score_(m, "analyte", "grp", FALSE)
  p <- elisa_qc_add_lloq_(qc_table_plot_(s, "analyte", "grp", FALSE), s)
  hl <- p$layers[[length(p$layers)]]
  expect_s3_class(hl$geom, "GeomHline")
  expect_equal(hl$aes_params$linetype, "dashed")
  expect_equal(hl$data$lloq[order(hl$data$.row)], c(15.6, 7.81))
  expect_null(elisa_qc_add_lloq_(NULL, s))
  s$lloq <- NA_real_
  p0 <- qc_table_plot_(s, "analyte", "grp", FALSE)
  expect_identical(length(elisa_qc_add_lloq_(p0, s)$layers), length(p0$layers))
})

test_that("elisa_qc_means_ averages replicates per sample x analyte", {
  m <- elisa_qc_means_(fixture_data())
  v <- m$value[m$mouse_ID == "M1" & m$analyte == "TNFa" & is.na(m$collected_at)]
  expect_equal(v, mean(c(4.2, 3.9)))
  expect_false("replicate" %in% names(m))
})

test_that("qc_table_completeness_ lists missing mice per tissue x timepoint", {
  d <- fixture_data()
  comp <- qc_table_completeness_(d, c("M1", "M2", "M3"))
  expect_equal(comp$missing[comp$timepoint == "end"], "M3")
  expect_equal(comp$missing[comp$timepoint == "2026-05-06"], "M2, M3")
  expect_length(attr(comp, "unknown"), 0L)
  unk <- qc_table_completeness_(d, "M1")
  expect_equal(attr(unk, "unknown"), "M2")
})

test_that("qc_table_completeness_ expects end-point mice only at their end date", {
  d1 <- as.Date("2026-06-01")
  d2 <- as.Date("2026-06-02")
  d <- tibble::tibble(
    mouse_ID = c("A", "B", "C", "D", "A", "C", "D"),
    tissue = "serum",
    collected_at = as.Date(c(NA, NA, NA, NA, "2026-05-20", "2026-05-20",
                             "2026-05-20")),
    value = 1
  )
  ends <- c(A = d1, B = d1, C = d2, D = d2)
  comp <- qc_table_completeness_(d, c("A", "B", "C", "D", "E"), ends)
  miss <- stats::setNames(comp$missing, comp$timepoint)
  # end points: d1 column only expects A + B, d2 only C + D
  expect_equal(miss[["2026-06-01"]], "")
  expect_equal(miss[["2026-06-02"]], "")
  # serial bleed: everyone alive that day -> B (and E, no end date) missing
  expect_equal(miss[["2026-05-20"]], "B, E")

  # D's end-point sample missing -> only listed on d2
  comp <- qc_table_completeness_(d[d$mouse_ID != "D" | !is.na(d$collected_at), ],
                                 c("A", "B", "C", "D"), ends)
  miss <- stats::setNames(comp$missing, comp$timepoint)
  expect_equal(miss[["2026-06-01"]], "")
  expect_equal(miss[["2026-06-02"]], "D")

  # serial date after a mouse's death: not expected there
  late <- tibble::tibble(mouse_ID = "C", tissue = "serum",
                         collected_at = as.Date("2026-06-02"), value = 1)
  comp <- qc_table_completeness_(late, c("A", "C"), ends)
  expect_equal(comp$missing, "")

  # end dates unknown for some mice -> they stay in the "end" column
  comp <- qc_table_completeness_(d[is.na(d$collected_at), ], c("A", "E"),
                                 ends["A"])
  miss <- stats::setNames(comp$missing, comp$timepoint)
  expect_equal(miss[["end"]], "E")
  expect_equal(miss[["2026-06-01"]], "")
})

test_that("qc_table_empty_ counts NA values", {
  d <- fixture_data()
  e <- qc_table_empty_(d, "analyte")
  expect_equal(sum(e$n_empty), sum(is.na(d$value)))
  expect_equal(sum(e$n_values), nrow(d))
})

synthetic_scores <- function() {
  tibble::tibble(
    mouse_ID = paste0("S", 1:6), tissue = "spleen",
    collected_at = as.Date(NA), analyte = "A", grp = "g",
    value = c(1, 2, 2, 3, 2, 50)
  )
}

test_that("qc_table_score_ flags the extreme point only", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", FALSE)
  expect_equal(s$mouse_ID[s$flag], "S6")
  expect_equal(s$side[s$flag], "high")
  none <- qc_table_score_(synthetic_scores(), "analyte", NULL, FALSE)
  expect_false(any(none$flag))
})

test_that("qc_table_score_ scores on the log axis when asked", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", TRUE)
  expect_equal(s$t, log10(synthetic_scores()$value))
})

test_that("qc_table_plot_ and flag table work", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", FALSE)
  s$batch <- rep(c("b1", "b2"), 3)
  expect_s3_class(qc_table_plot_(s, "analyte", "grp", FALSE), "ggplot")
  expect_s3_class(qc_table_plot_(s, "analyte", "grp", TRUE, batch_col = "batch"),
                  "ggplot")
  ft <- qc_table_flag_table_(s, "analyte")
  expect_equal(ft$mouse_ID, "S6")
  expect_equal(ft$n_flagged, 1L)
})

test_that("qc_table_time_plot_ needs two dates", {
  d <- synthetic_scores()
  expect_null(qc_table_time_plot_(d, "analyte", "grp"))
  d$collected_at <- as.Date("2026-05-01") + c(0, 0, 0, 7, 7, 7)
  expect_s3_class(qc_table_time_plot_(d, "analyte", "grp"), "ggplot")
})

# ---- end dates / duplicates / exclusion keys ---------------------------------

test_that("qc_end_dates_ normalises named vectors and data frames", {
  v <- qc_end_dates_(c(M1 = "2026-06-10", M2 = NA))
  expect_equal(v, c(M1 = as.Date("2026-06-10")))
  df <- tibble::tibble(mouse_ID = c("M1", "M2", NA),
                       death_date = as.POSIXct(c("2026-06-10", "2026-06-11", "2026-01-01"),
                                               tz = "UTC"))
  expect_equal(qc_end_dates_(df),
               c(M1 = as.Date("2026-06-10"), M2 = as.Date("2026-06-11")))
  expect_null(qc_end_dates_(NULL))
  expect_error(qc_end_dates_(as.Date("2026-06-10")), "named")
  expect_error(qc_end_dates_(tibble::tibble(mouse_ID = "M1", a = 1, b = 2)),
               "one date column")
  expect_error(qc_end_dates_(c(M1 = "2026-06-10", M1 = "2026-06-11")),
               "several dates.*M1")
})

test_that("resolved end dates put the end bleed on the time plot", {
  d <- fixture_data()
  ends <- c(M1 = as.Date("2026-06-10"), M2 = as.Date("2026-06-11"))
  r <- qc_resolve_end_dates_(d, ends)
  expect_false(anyNA(r$collected_at))
  expect_equal(r$collected_at[d$mouse_ID == "M2"],
               rep(as.Date("2026-06-11"), sum(d$mouse_ID == "M2")))
  # unchanged without end dates (older preps); unknown mice stay NA
  expect_identical(qc_resolve_end_dates_(d, NULL)$collected_at, d$collected_at)
  expect_equal(sum(is.na(qc_resolve_end_dates_(d, ends["M1"])$collected_at)),
               sum(d$mouse_ID == "M2"))

  expect_null(qc_table_time_plot_(elisa_qc_means_(d), "analyte"))
  p <- qc_table_time_plot_(elisa_qc_means_(r), "analyte")
  expect_s3_class(p, "ggplot")
  m1 <- p$data[p$data$mouse_ID == "M1" & p$data$analyte == "TNFa", ]
  expect_setequal(m1$collected_at, as.Date(c("2026-05-06", "2026-06-10")))
  expect_true(as.Date("2026-06-11") %in% p$data$collected_at)
})

test_that("qc_duplicate_keys_ finds an empty-date row dated at the end date", {
  d <- fixture_data()
  key <- c("mouse_ID", "tissue", "collected_at", "analyte", "replicate")
  expect_equal(nrow(qc_duplicate_keys_(d, key)), 0)
  r <- qc_resolve_end_dates_(d, c(M1 = as.Date("2026-05-06")))
  dups <- qc_duplicate_keys_(r, key)
  expect_equal(nrow(dups), 2)   # M1 x 2026-05-06 x 2 analytes, replicate 1
  expect_equal(unique(dups$mouse_ID), "M1")
})

test_that("flag table and exclusion keys match on mouse x tissue x timepoint", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", FALSE)
  s$tissue <- "serum"
  s$collected_at <- as.Date(NA)
  s$timepoint <- "end"
  ex_samples <- tibble::tibble(mouse_ID = "S6", tissue = "serum",
                               collected_at = as.Date(NA), reason = "x")
  keys <- qc_excluded_keys_(ex_samples, c(S6 = as.Date("2026-06-10")))
  expect_equal(keys$timepoint, "2026-06-10")
  expect_equal(qc_table_flag_table_(s, "analyte", keys)$excluded, "")
  keys <- qc_excluded_keys_(ex_samples, NULL)
  expect_equal(keys$timepoint, "end")
  expect_equal(qc_table_flag_table_(s, "analyte", keys)$excluded, "excluded")
  # another tissue of the same mouse is not this sample
  keys$tissue <- "spleen"
  expect_equal(qc_table_flag_table_(s, "analyte", keys)$excluded, "")
  expect_false("excluded" %in% names(qc_table_flag_table_(s, "analyte")))
})

point_shapes_tbl_ <- function(p) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))[1]
  ggplot2::ggplot_build(p)$data[[i]]$shape
}

test_that("qc_table_plot_ draws excluded samples as crosses", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", FALSE)
  s$batch <- rep(c("b1", "b2"), 3)
  keys <- tibble::tibble(mouse_ID = "S6", tissue = "spleen", timepoint = "end")
  p <- qc_table_plot_(s, "analyte", "grp", FALSE, excluded_keys = keys)
  sh <- point_shapes_tbl_(p)
  expect_equal(sh[p$data$mouse_ID == "S6"], 4)
  expect_true(all(sh[p$data$mouse_ID != "S6"] == 16))
  b <- qc_table_plot_(s, "analyte", "grp", FALSE, batch_col = "batch",
                      excluded_keys = keys)
  expect_equal(point_shapes_tbl_(b)[b$data$mouse_ID == "S6"], 4)
  expect_true(all(point_shapes_tbl_(qc_table_plot_(s, "analyte", "grp", FALSE)) == 16))
})

text_colours_ <- function(p) {
  ls <- Filter(function(l) inherits(l$geom, c("GeomText", "GeomTextRepel")), p$layers)
  unname(vapply(ls, function(l) l$aes_params$colour, character(1)))
}

test_that("qc_table_plot_ labels outliers black and excluded samples red", {
  s <- qc_table_score_(synthetic_scores(), "analyte", "grp", FALSE)
  s$batch <- rep(c("b1", "b2"), 3)
  keys <- tibble::tibble(mouse_ID = "S2", tissue = "spleen", timepoint = "end")
  p <- qc_table_plot_(s, "analyte", "grp", FALSE, excluded_keys = keys)
  expect_equal(text_colours_(p), c("black", "red3"))
  expect_equal(p$data$.label[p$data$.label != ""], "S6")
  expect_equal(p$data$.label_excl[p$data$.label_excl != ""], "S2")
  # batch view keeps the batch colour scale for points and fixed label colours
  b <- qc_table_plot_(s, "analyte", "grp", FALSE, batch_col = "batch",
                      excluded_keys = keys)
  expect_equal(text_colours_(b), c("black", "red3"))
  expect_no_error(ggplot2::ggplot_build(b))
  # excluded outlier: red label only
  keys$mouse_ID <- "S6"
  p6 <- qc_table_plot_(s, "analyte", "grp", FALSE, excluded_keys = keys)
  expect_true(all(p6$data$.label == ""))
  expect_equal(p6$data$.label_excl[p6$data$.label_excl != ""], "S6")
})

test_that("elisa_qc_cv_plot_ draws excluded samples as crosses", {
  cv <- elisa_qc_cv_(fixture_data())
  m1 <- cv[cv$mouse_ID == "M1", ][1, ]
  keys <- tibble::tibble(mouse_ID = "M1", tissue = m1$tissue,
                         timepoint = qc_timepoint_(m1$collected_at))
  p <- elisa_qc_cv_plot_(cv, 5, excluded_keys = keys)
  sh <- point_shapes_tbl_(p)
  hit <- p$data$mouse_ID == "M1" & p$data$timepoint == keys$timepoint
  expect_true(all(sh[hit] == 4))
  expect_true(all(sh[!hit] == 16))
  expect_true(all(point_shapes_tbl_(elisa_qc_cv_plot_(cv, 5)) == 16))
  # M1 is above the limit and excluded: red label only
  expect_true(all(p$data$.label[hit] == ""))
  expect_true(all(p$data$.label_excl[hit] == "M1"))
})

# ---- incubation comparison ------------------------------------------------------

inc_means_ <- function() {
  tibble::tibble(
    mouse_ID = rep(paste0("M", 1:4), 2), tissue = "serum",
    collected_at = as.Date(NA), analyte = "titer",
    incubation = rep(c("20min", "40min"), each = 4),
    value = c(1.0, 1.5, 2.0, 2.4, 2.6, 2.7, 2.75, 2.8),
    unit = NA_character_, lloq = NA_real_, uloq = NA_real_,
    group = rep(c("a", "a", "b", "b"), 2))
}
inc_controls_ <- function() {
  tibble::tibble(mouse_ID = rep(c("pos", "neg", "Blank"), 2), tissue = "serum",
                 collected_at = as.Date(NA), analyte = "titer",
                 incubation = rep(c("20min", "40min"), each = 3),
                 replicate = 1L, value = c(2.3, 0.13, 0.1, 2.7, 0.15, 0.96),
                 result_status = "ok")
}

test_that("incubation summary computes near max, ratios, spread", {
  s <- elisa_qc_incubation_summary_(inc_means_(), inc_controls_(), od_max = 3)
  expect_equal(s$incubation, c("20min", "40min"))
  expect_equal(s$near_max, c(0, 1))          # 0.85 * 3 = 2.55
  expect_equal(s$pos_neg, c(2.3 / 0.13, 2.7 / 0.15))
  expect_equal(s$pos_blank, c(2.3 / 0.1, 2.7 / 0.96))
  expect_true(all(is.na(s$group_effect)))
  expect_match(s$note[2], "blank > neg")
  expect_equal(s$note[1], "")
  expect_gt(s$median_iqr[1], s$median_iqr[2])
})

test_that("summary uses uloq as limit; missing controls give NA with a note", {
  m <- inc_means_(); m$uloq <- 2.0
  s <- elisa_qc_incubation_summary_(m, inc_controls_()[0, ], od_max = 3)
  expect_equal(s$limit, c(2, 2))
  expect_true(all(is.na(s$pos_neg)))
  expect_match(s$note[1], "no pos well")
  s2 <- elisa_qc_incubation_summary_(inc_means_(), NULL)
  expect_true(all(is.na(s2$pos_blank)))
})

test_that("all-NA read gives NA metrics, no error", {
  m <- inc_means_(); m$value[m$incubation == "40min"] <- NA
  s <- elisa_qc_incubation_summary_(m, inc_controls_())
  expect_true(is.na(s$near_max[2]))
  expect_true(is.na(s$median_iqr[2]))
  expect_equal(elisa_qc_incubation_suggest_(s)$suggested, "20min")
})

test_that("suggestion: lowest near max, spread breaks ties within 5 points", {
  s <- tibble::tibble(analyte = "t", incubation = c("20min", "40min"),
                      near_max = c(0.10, 0.13), median_iqr = c(0.2, 0.5))
  g <- elisa_qc_incubation_suggest_(s, exported = "20min")
  expect_equal(g$suggested, "40min")
  expect_equal(g$reason, "spread")
  expect_true(g$differs)
  s$near_max <- c(0.10, 0.30)
  g <- elisa_qc_incubation_suggest_(s, exported = "20min")
  expect_equal(g$suggested, "20min")
  expect_equal(g$reason, "near max")
  expect_false(g$differs)
})

test_that("group effect with group_col; plots build; scatter NULL with one read", {
  s <- elisa_qc_incubation_summary_(inc_means_(), inc_controls_(), group_col = "group")
  expect_false(anyNA(s$group_effect))
  expect_gt(s$group_effect[1], s$group_effect[2])
  p <- elisa_qc_incubation_scatter_(inc_means_())
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  p <- elisa_qc_incubation_dist_(inc_means_(), inc_controls_())
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_null(elisa_qc_incubation_scatter_(dplyr::filter(inc_means_(), incubation == "20min")))
})

test_that("OOR> samples count as near max (most saturated wells are not dropped)", {
  m <- inc_means_()
  m$value[m$incubation == "40min"] <- c(0.5, 2.0, NA, NA)
  m$value[m$incubation == "20min"] <- c(1.0, 1.3, 1.6, 2.0)
  oor <- tibble::tibble(mouse_ID = c("M3", "M4"), tissue = "serum",
                        collected_at = as.Date(NA), analyte = "titer",
                        incubation = "40min")
  s <- elisa_qc_incubation_summary_(m, inc_controls_(), od_max = 3, oor_high = oor)
  expect_equal(s$near_max, c(0, 0.5))
  expect_equal(elisa_qc_incubation_suggest_(s)$suggested, "20min")
  all_oor <- m; all_oor$value[all_oor$incubation == "40min"] <- NA
  oor4 <- dplyr::mutate(oor[c(1, 1, 2, 2), ], mouse_ID = paste0("M", 1:4))
  s <- elisa_qc_incubation_summary_(all_oor, inc_controls_(), oor_high = oor4)
  expect_equal(s$near_max[2], 1)
})

test_that("elisa_qc_oor_high_ lists samples with any OOR> replicate", {
  d <- tibble::tibble(mouse_ID = c("M1", "M1", "M2"), tissue = "serum",
                      collected_at = as.Date(NA), analyte = "titer",
                      incubation = "40min", replicate = c(1L, 2L, 1L),
                      value = c(NA, 2.9, 1), result_status = c("OOR>", "ok", "ok"))
  o <- elisa_qc_oor_high_(d)
  expect_equal(o$mouse_ID, "M1")
  expect_named(o, c("mouse_ID", "tissue", "collected_at", "analyte", "incubation"))
})
