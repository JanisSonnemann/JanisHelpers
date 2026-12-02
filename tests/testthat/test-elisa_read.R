library(testthat)
library(JanisHelpers)

il17a_path <- testthat::test_path("../fixtures/Results_IL-17A.xlsx")
tnfa_path  <- testthat::test_path("../fixtures/Results_TNFa.xlsx")
il17a_skip_msg <- "Results_IL-17A.xlsx fixture not available"
tnfa_skip_msg  <- "Results_TNFa.xlsx fixture not available"

test_that("elisa_read_results() returns the expected columns and types", {
  skip_if_not(file.exists(il17a_path), il17a_skip_msg)
  dat <- elisa_read_results(il17a_path)
  expect_s3_class(dat, "tbl_df")
  expect_equal(
    names(dat),
    c("cytokine", "sample_id", "replicate", "value", "unit", "result_status")
  )
  expect_type(dat$cytokine, "character")
  expect_type(dat$sample_id, "character")
  expect_type(dat$replicate, "integer")
  expect_type(dat$value, "double")
  expect_type(dat$unit, "character")
  expect_type(dat$result_status, "character")
  expect_equal(nrow(dat), 56L)
})

test_that("elisa_read_results() derives cytokine from filename (no cytokine-prefixed sheet)", {
  skip_if_not(file.exists(il17a_path), il17a_skip_msg)
  dat <- elisa_read_results(il17a_path)
  expect_equal(unique(dat$cytokine), "IL-17A")
})

test_that("elisa_read_results() derives cytokine from filename (cytokine-prefixed sheet)", {
  skip_if_not(file.exists(tnfa_path), tnfa_skip_msg)
  dat <- elisa_read_results(tnfa_path)
  expect_equal(unique(dat$cytokine), "TNFa")
  expect_equal(nrow(dat), 56L)
})

test_that("elisa_read_results() parses the unit from the Backcalc column header", {
  skip_if_not(file.exists(il17a_path), il17a_skip_msg)
  dat <- elisa_read_results(il17a_path)
  expect_equal(unique(dat$unit), "pg/ml")
})

test_that("elisa_read_results() sets value to NA for OOR rows and keeps result_status", {
  skip_if_not(file.exists(il17a_path), il17a_skip_msg)
  dat <- elisa_read_results(il17a_path)
  oor <- dplyr::filter(dat, result_status == "OOR<")
  expect_equal(nrow(oor), 20L)
  expect_true(all(is.na(oor$value)))
  expect_setequal(
    unique(oor$sample_id),
    c("25-7-5", "25-7-11", "25-7-12", "25-7-13", "25-7-14",
      "25-7-20", "25-7-21", "25-7-24", "25-7-25", "25-7-28")
  )
})

test_that("elisa_read_results() keeps a non-NA value for <LLOQ rows (below quantification, not out of range)", {
  skip_if_not(file.exists(tnfa_path), tnfa_skip_msg)
  dat <- elisa_read_results(tnfa_path)
  lloq <- dplyr::filter(dat, result_status == "<LLOQ")
  expect_equal(nrow(lloq), 11L)
  expect_true(all(!is.na(lloq$value)))
  row <- dplyr::filter(lloq, sample_id == "25-7-3", replicate == 1L)
  expect_equal(row$value, 1.303633, tolerance = 1e-6)
})

test_that("elisa_read_results() uses the cytokine argument when supplied, overriding the filename", {
  skip_if_not(file.exists(tnfa_path), tnfa_skip_msg)
  dat <- elisa_read_results(tnfa_path, cytokine = "Custom")
  expect_equal(unique(dat$cytokine), "Custom")
})

# ---- elisa_read_curated() ---------------------------------------------------

curated_path <- testthat::test_path("../fixtures/elisa_curated.xlsx")

write_curated_ <- function(values, range = NULL) {
  testthat::skip_if_not_installed("writexl")
  f <- tempfile(fileext = ".xlsx")
  sheets <- list(values = values)
  if (!is.null(range)) sheets$range <- range
  writexl::write_xlsx(sheets, f)
  f
}

test_that("elisa_read_curated returns long rows with replicates and range", {
  d <- suppressMessages(elisa_read_curated(curated_path, tissue = "spleen"))
  expect_named(d, c("mouse_ID", "tissue", "collected_at", "analyte", "replicate", "value", "result_status", "unit", "lloq", "uloq"))
  m1 <- dplyr::filter(d, mouse_ID == "M1", is.na(collected_at), analyte == "IL-2")
  expect_equal(m1$replicate, 1:2)
  expect_equal(m1$result_status, c("OOR<", "ok"))
  expect_true(is.na(m1$value[1]))
  expect_equal(unique(d$lloq[d$analyte == "TNFa"]), 7.81)
  expect_equal(unique(d$unit), "pg/ml")
  expect_equal(unique(d$tissue), "spleen")
  expect_equal(sum(!is.na(d$collected_at)), 2)
  expect_equal(d$replicate[d$analyte == "TNFa"], c(1L, 2L, 1L, 2L, 1L))
})

test_that("elisa_read_curated: tissue column overrides the argument where non-empty", {
  f <- write_curated_(data.frame(
    mouse_ID = c("M1", "M2"), tissue = c("serum", NA), A = c(1, 2)
  ))
  d <- suppressMessages(elisa_read_curated(f, tissue = "spleen"))
  expect_equal(d$tissue, c("serum", "spleen"))
})

test_that("elisa_read_curated errors without any tissue", {
  f <- write_curated_(data.frame(mouse_ID = "M1", A = 1))
  expect_error(suppressMessages(elisa_read_curated(f)), "tissue")
})

test_that("elisa_read_curated without range sheet gives NA lloq/uloq/unit", {
  f <- write_curated_(data.frame(mouse_ID = "M1", A = 1))
  d <- suppressMessages(elisa_read_curated(f, tissue = "serum"))
  expect_true(all(is.na(d$lloq)))
  expect_true(all(is.na(d$uloq)))
  expect_true(all(is.na(d$unit)))
})

test_that("elisa_read_curated errors on unreadable analyte cells", {
  f <- write_curated_(data.frame(mouse_ID = c("M1", "M7"), TNFa = c("1.5", "n.d.")))
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")), "n\\.d\\.")
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")), "TNFa")
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")), "M7")
})

test_that("parse_curated_dates_ handles the supported types", {
  x <- list(as.POSIXct("2026-05-06", tz = "UTC"), "2026-05-20", 46147, NA)
  r <- parse_curated_dates_(x, paste0("M", 1:4))
  expect_s3_class(r, "Date")
  expect_equal(r, as.Date(c("2026-05-06", "2026-05-20", "2026-05-05", NA)))
  expect_error(parse_curated_dates_(list("15/16.6.2026"), "M9"), "M9")
})

test_that("elisa_read_curated errors on empty or duplicated analyte headers", {
  skip_if_not_installed("writexl")
  v <- data.frame(mouse_ID = "M1", A = 1, B = 2)
  names(v)[3] <- ""
  f <- write_curated_(v)
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")),
               "without a header")
  v <- data.frame(mouse_ID = "M1", A = 1, A = 2, check.names = FALSE)
  f <- write_curated_(v)
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")),
               "duplicated analyte column\\(s\\): A")
})

test_that("elisa_read_curated reads a range sheet with an empty first header quietly", {
  skip_if_not_installed("writexl")
  r <- data.frame(x = c("LLOQ", "ULOQ"), A = c("1", "9"))
  names(r)[1] <- ""
  f <- write_curated_(data.frame(mouse_ID = "M1", A = 2), range = r)
  msgs <- testthat::capture_messages(d <- elisa_read_curated(f, tissue = "serum"))
  expect_length(msgs, 1L)
  expect_match(msgs, "Extraction Summary")
  expect_equal(d$lloq, 1)
  expect_equal(d$uloq, 9)
})

test_that("the shipped ELISA template reads once filled in", {
  skip_if_not_installed("writexl")
  tpl <- system.file("templates", "elisa_curated_template.xlsx", package = "JanisHelpers")
  expect_true(nzchar(tpl))
  expect_equal(readxl::excel_sheets(tpl), c("values", "range", "README"))

  values <- readxl::read_excel(tpl, "values")
  expect_equal(names(values)[1:3], c("mouse_ID", "tissue", "date"))
  filled <- tibble::tibble(
    mouse_ID = c("M1", "M1"), tissue = NA_character_, date = as.Date(NA),
    TNFa = c("4.2", "OOR<"), `IL-2` = c("10", "12")
  )
  range <- readxl::read_excel(tpl, "range")
  range$TNFa[1:2] <- c("7.81", "31.3")
  range$`IL-2`[1:2] <- c("15.6", "250")
  path <- tempfile(fileext = ".xlsx")
  writexl::write_xlsx(list(values = filled, range = range,
                           README = readxl::read_excel(tpl, "README")), path)

  d <- suppressMessages(elisa_read_curated(path, tissue = "spleen"))
  expect_equal(nrow(d), 4)
  expect_equal(d$replicate[d$analyte == "TNFa"], 1:2)
  expect_equal(d$result_status[d$analyte == "TNFa"], c("ok", "OOR<"))
  expect_equal(unique(d$lloq[d$analyte == "IL-2"]), 15.6)
  expect_equal(unique(d$unit), "pg/ml")
})

test_that("elisa_read_curated keeps incubation and numbers replicates within it", {
  f <- write_curated_(data.frame(
    mouse_ID = c("M1", "M1", "M1"), incubation = c("20min", "40min", " 40min "),
    A = c(1, 2, 3)))
  d <- suppressMessages(elisa_read_curated(f, tissue = "serum"))
  expect_equal(names(d)[1:5], c("mouse_ID", "tissue", "collected_at", "incubation", "analyte"))
  expect_equal(d$incubation, c("20min", "40min", "40min"))
  expect_equal(d$replicate, c(1L, 1L, 2L))
  expect_false("incubation" %in% d$analyte)
})

test_that("elisa_read_curated errors on an empty incubation cell", {
  f <- write_curated_(data.frame(mouse_ID = c("M1", "M2"),
                                 incubation = c("20min", NA), A = c(1, 2)))
  expect_error(suppressMessages(elisa_read_curated(f, tissue = "serum")),
               "incubation.*M2")
})

test_that("elisa_read_curated without incubation column has no incubation column", {
  f <- write_curated_(data.frame(mouse_ID = "M1", A = 1))
  d <- suppressMessages(elisa_read_curated(f, tissue = "serum"))
  expect_false("incubation" %in% names(d))
})
