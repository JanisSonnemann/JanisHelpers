# ELISA Incubation Reads Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One curated ELISA workbook can hold several incubation reads (column `incubation`); the prep loop keeps them all, the QC report runs its checks per read plus an "Incubation comparison" section, and only `incubation_exported` goes to the DB.

**Architecture:** The `incubation` column flows reshape -> reader -> prep `data`. Control wells are split off in `elisa_prep_run()` into `info$controls`. The QC template moves its existing sections into a child Rmd knit once per read; new `elisa_qc_incubation_*_()` helpers feed the comparison section. `db_export_elisa()` filters to the exported read before anything else. No DB schema change.

**Tech Stack:** R, dplyr/tidyr/ggplot2, readxl/writexl, rmarkdown/knitr, testthat 3, DuckDB.

**Spec:** `docs/superpowers/specs/2026-12-02-elisa-incubation-reads-design.md`

## Global Constraints

- Conventions from `CLAUDE.md`: `|>` only; every external call `pkg::fn()`; `dplyr::select(!col)`; non-ASCII in R strings as `\uXXXX`, plain ASCII in roxygen.
- Files without an `incubation` column: output shape, report layout and export identical to today.
- Never export a mix of reads, never a read other than the one the report was rendered for.
- No existing QC check (CV, means, outliers, completeness, range, empty) ever combines rows of different reads.
- No DB schema change; `plot_timecourse()` and `db_*` query functions untouched.
- Histology (`histo_read_curated()`, shares `read_curated_values_()`) behaviour unchanged.
- Defaults: `controls = c("pos", "neg", "Blank")`, `od_max = 3.0`, near-max threshold `0.85 x limit`, suggestion tie band 5 percentage points, `compare_incubations = TRUE`.
- `devtools::document()` after roxygen changes; `devtools::check()` 0 errors / 0 warnings before the final commit.
- Run R with the libs from memory: `R_LIBS="$S/lib:$HOME/Library/Caches/org.R-project.R/R/renv/library/facs-pipeline-workflow-0ff3068e/macos/R-4.6/aarch64-apple-darwin23:$HOME/Library/Caches/org.R-project.R/R/renv/library/JanisHelpers-b26afe2b/macos/R-4.6/aarch64-apple-darwin23" Rscript --vanilla`, where `$S/lib` holds a `writexl` symlink from the renv cache.

## Review Focus

1. Incubation spelled differently in script vs sheet (`"20 min"` vs `"20min"`) -> error listing the exact values found, not a silent empty export. (Task 3 test.)
2. A plate without control wells, or missing only `Blank` -> comparison shows `NA` ratios with a note, no error. (Task 5 test.)
3. An analyte/read with all values `NA` (all OOR) -> summary row with `NA` metrics, scatter/suggestion skip it without error. (Task 5 test.)
4. File with an `incubation` column holding a single value and `incubation_exported = NULL` -> works, that value is used and exported. (Task 3 + Task 4 tests.)
5. Exclusion rule for a sample present only in the non-exported read -> treated as unmatched at export (message), export succeeds. (Task 4 test.)

---

### Task 1: Reader keeps `incubation`

**Files:**
- Modify: `R/elisa_read.R` (`elisa_read_curated()`, roxygen)
- Test: `tests/testthat/test-elisa_read.R` (reuse `write_curated_()`)

**Interfaces:**
- Produces: `elisa_read_curated(path, tissue)` returns, when the sheet has an `incubation` column, a character column `incubation` placed right after `collected_at`; replicates numbered per `mouse_ID x tissue x collected_at x incubation`. Without the column: no `incubation` column.

- [ ] **Step 1: Write the failing tests**

```r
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
```

- [ ] **Step 2: Run, expect FAIL** -- `devtools::test(filter = "elisa_read")`; the first two fail (`incubation` read as an analyte).

- [ ] **Step 3: Implement in `elisa_read_curated()`**

Exclude `"incubation"` from `analytes`; read it with `curated_cell_()` + `stringr::str_trim()`; error naming the mice with empty cells; add it to `base` and to the replicate `group_by`; insert into the final `dplyr::select()` only when present. Document the column in `@description` / `@returns`. Do not touch `read_curated_values_()`.

- [ ] **Step 4: Run, expect PASS** -- `devtools::test(filter = "elisa_read")`, all tests pass.

- [ ] **Step 5: Commit** -- `feat(elisa): curated reader keeps an incubation column`

---

### Task 2: Reshape carries `incubation`

**Files:**
- Modify: `R/elisa_reshape.R` (`elisa_reshape_wide_table_()`, roxygen of `elisa_reshape_wide()`)
- Test: `tests/testthat/test-elisa_reshape.R`

**Interfaces:**
- Produces: `elisa_reshape_wide_table_(raw, ...)$values` has column `incubation` after `date` when the sheet has an `incubation` column (header any case); replicates per `mouse_ID x tissue x analyte x incubation`; sort order tissue, incubation (first appearance), date, mouse, replicate.

- [ ] **Step 1: Write the failing tests**

```r
test_that("incubation column (any case) is kept and separates replicates", {
  raw <- tibble::tibble(`Lab ID` = c("M1", "M1", "M2", "M2"),
                        Incubation = c("20min", "40min", "20min", "40min"),
                        final = c("1", "2", "3", "4"))
  r <- elisa_reshape_wide_table_(raw, analyte = "titer")
  expect_named(r$values, c("mouse_ID", "date", "incubation", "titer"))
  expect_equal(r$values$incubation, c("20min", "20min", "40min", "40min"))
  expect_equal(r$values$mouse_ID, c("M1", "M2", "M1", "M2"))
  expect_false("Incubation" %in% r$dropped)
})

test_that("round trip with incubation through elisa_read_curated", {
  # write a wide file with two incubations to a temp dir, elisa_reshape_wide(),
  # read the result: one replicate per mouse x date x incubation
  # expect all(d$replicate == 1L) and setequal(d$incubation, c("20min", "40min"))
})
```

Write the round-trip test body following the existing `"round trip through elisa_read_curated"` test.

- [ ] **Step 2: Run, expect FAIL** -- `devtools::test(filter = "elisa_reshape")`.

- [ ] **Step 3: Implement** -- detect `incubation_col` like `tissue_col`; exclude it from `rest`; add to `base`, the replicate `.by`, the `dplyr::arrange()` and the final `dplyr::select()` (only when present). Document in roxygen.

- [ ] **Step 4: Run, expect PASS** -- all reshape tests pass (existing "unchanged content is not rewritten" included).

- [ ] **Step 5: Commit** -- `feat(elisa): reshape carries an incubation column`

---

### Task 3: Prep -- controls, `incubation_exported`, new QC settings

**Files:**
- Modify: `R/elisa_prep.R` (`elisa_prep_save()`, `elisa_prep_run()`, roxygen)
- Test: `tests/testthat/test-elisa_prep.R`

**Interfaces:**
- Consumes: `incubation` column from Task 1.
- Produces:
  - `elisa_prep_save(data, path, assay, group_col, batch_col, expected_mice, max_cv, log_scale, end_dates, od_max = 3.0, incubation_exported = NULL, compare_incubations = TRUE, controls_data = NULL)`; writes `info$incubation_exported` (character or `NULL`), `info$controls` (tibble; zero rows if `NULL`), `info$qc$od_max`, `info$qc$compare_incubations`.
  - `elisa_prep_run(final, path, assay, tissue, prepare, mice, exclusions, con, group_col, batch_col, ..., incubation_exported = NULL, compare_incubations = TRUE, controls = c("pos", "neg", "Blank"), meta_path, data_dir, snapshot_root, overwrite)`.
  - Internal `elisa_check_incubation_(data, incubation_exported)` returns the resolved exported read (character or `NULL`) or errors.

- [ ] **Step 1: Write the failing tests**

```r
test_that("elisa_check_incubation_ resolves or errors", {
  d2 <- tibble::tibble(incubation = c("20min", "40min"))
  expect_equal(elisa_check_incubation_(d2, "20min"), "20min")
  expect_error(elisa_check_incubation_(d2, NULL), "20min, 40min")
  expect_error(elisa_check_incubation_(d2, "20 min"), "20min, 40min")
  expect_equal(elisa_check_incubation_(tibble::tibble(incubation = "20min"), NULL), "20min")
  expect_null(elisa_check_incubation_(tibble::tibble(x = 1), NULL))
  expect_error(elisa_check_incubation_(tibble::tibble(x = 1), "20min"), "no 'incubation' column")
})

test_that("elisa_prep_run sets control wells aside and stores the incubation settings", {
  # temp curated file: M1/M2 x 20min/40min + pos/neg/Blank rows (both reads)
  # elisa_prep_run(FALSE, path, "titer", tissue = "serum", incubation_exported = "20min")
  # with report_knit_elisa_qc mocked (testthat::local_mocked_bindings) to return a path
  # prep <- readRDS(<processed rds>):
  expect_false(any(prep$data$mouse_ID %in% c("pos", "neg", "Blank")))
  expect_setequal(unique(prep$info$controls$mouse_ID), c("pos", "neg", "Blank"))
  expect_equal(prep$info$incubation_exported, "20min")
  expect_setequal(unique(prep$data$incubation), c("20min", "40min"))
  expect_equal(prep$info$qc$od_max, 3)
  expect_true(prep$info$qc$compare_incubations)
})

test_that("elisa_prep_run(final = TRUE) refuses a changed incubation_exported", {
  # prep saved with "20min" + fake newer QC report (as elisa_prep_in_root pattern)
  # elisa_prep_run(TRUE, path, "titer", con = con, incubation_exported = "40min")
  # expect_error(..., "rendered for '20min'.*final <- FALSE")
})
```

Fill the commented setup in each test with the temp-dir patterns already in this file (`local_elisa_dir()`, `write_curated_`-style `writexl::write_xlsx()`, `local_test_db()`).

- [ ] **Step 2: Run, expect FAIL** -- `devtools::test(filter = "elisa_prep")`.

- [ ] **Step 3: Implement**

`elisa_prep_run(final = FALSE)`: after `prepare()`, split `mouse_ID %in% controls` into `controls_data` (before `meta_annotate()`), resolve `incubation_exported` with `elisa_check_incubation_()`, pass both plus `compare_incubations` to `elisa_prep_save()`. `final = TRUE`: after `elisa_prep_load()`, resolve the script value with `elisa_check_incubation_(prep$data, incubation_exported)`; if it is not `identical()` to `prep$info$incubation_exported`, stop with "The QC report was rendered for '<old>' -- rerun with final <- FALSE." Older preps lack the new `info` fields: the template and export treat a missing `incubation_exported` as `NULL`, missing `od_max` as 3, missing `compare_incubations` as `TRUE`, missing `controls` as zero rows.

- [ ] **Step 4: Run, expect PASS** -- `devtools::test(filter = "elisa_prep")`, all pass.

- [ ] **Step 5: Commit** -- `feat(elisa): prep sets control wells aside and records the exported incubation`

---

### Task 4: Export only the chosen read

**Files:**
- Modify: `R/db_export_elisa.R`
- Test: `tests/testthat/test-db_export_elisa.R`

**Interfaces:**
- Consumes: `prep$info$incubation_exported`, `incubation` column in `prep$data`.
- Produces: `db_export_elisa(con, prep, ...)` writes only rows with `incubation == info$incubation_exported`, column dropped, message `"Exporting incubation '<x>' (<n> of <m> rows; other reads not stored)."`.

- [ ] **Step 1: Write the failing tests**

```r
test_that("only the exported incubation is written", {
  # data = fixture_data() duplicated with incubation "20min" (value) / "40min" (value * 2)
  # p <- elisa_prep_in_root(data); set incubation_exported via elisa_prep_save(..., incubation_exported = "20min")
  # export_quiet(con, p$prep, data_dir = p$data_dir)
  stored <- dplyr::collect(db_query_elisa(con))
  expect_equal(nrow(stored), nrow(fixture_data()))
  expect_equal(sort(stored$value), sort(fixture_data()$value))
  expect_false("incubation" %in% names(stored))
})

test_that("a single-read incubation column with NULL exported read exports all rows", {
  # all rows incubation = "20min", incubation_exported resolved to "20min" at prep
  # expect nrow(stored) == nrow(fixture_data())
})

test_that("an exclusion for a sample only in the other read is unmatched, export succeeds", {
  # sample M2 only in "40min"; rule for M2; export "20min"
  # expect_message(db_export_elisa(...), "match") and import_id not NULL
})
```

Extend `elisa_prep_in_root()` with `...` passed to `elisa_prep_save()` so tests can set `incubation_exported`.

- [ ] **Step 2: Run, expect FAIL** -- `devtools::test(filter = "db_export_elisa")`.

- [ ] **Step 3: Implement** -- at the top of `db_export_elisa()`, before key checks / exclusion matching: if `"incubation" %in% names(data)`, filter to `prep$info$incubation_exported` (error if it is `NULL` while several reads exist -- defensive, Task 3 prevents it), message, `dplyr::select(!"incubation")`.

- [ ] **Step 4: Run, expect PASS** -- all export tests pass.

- [ ] **Step 5: Commit** -- `feat(elisa): export writes only the chosen incubation`

---

### Task 5: Comparison helpers

**Files:**
- Modify: `R/elisa_qc.R`
- Test: `tests/testthat/test-elisa_qc.R`

**Interfaces:**
- Consumes: replicate means from `elisa_qc_means_()` (keeps `incubation`), `info$controls`, `info$qc$od_max`, `group_col`.
- Produces (all internal):
  - `elisa_qc_incubation_summary_(means, controls, od_max = 3, group_col = NULL)` -> tibble `analyte`, `incubation`, `limit`, `near_max` (0-1), `pos_neg`, `pos_blank`, `median_iqr`, `group_effect` (`NA` without `group_col`), `note` (character, `""` if none).
  - `elisa_qc_incubation_suggest_(summary, exported = NULL)` -> tibble per analyte: `analyte`, `suggested`, `reason` (`"near max"` or `"spread"`), `differs` (logical vs `exported`).
  - `elisa_qc_incubation_scatter_(means, od_max = 3, excluded_keys = NULL)` -> ggplot or `NULL` (< 2 reads).
  - `elisa_qc_incubation_dist_(means, controls, od_max = 3, excluded_keys = NULL)` -> ggplot or `NULL`.

Metric definitions (from the spec): `limit` = analyte's `uloq` if not `NA`, else `od_max`; `near_max` = share of non-`NA` mouse values `>= 0.85 * limit`; `pos_neg` / `pos_blank` = mean control value ratios per incubation x analyte (`NA` + note `"no <id> well"` when missing; note `"blank > neg"` when so); `median_iqr` = median over timepoints of `stats::IQR()` of mouse values; `group_effect` = median over timepoints of `(max group median - min group median) / pooled IQR` where pooled IQR = IQR of within-group centred values. Suggestion: lowest `near_max`; if the two lowest differ by `<= 0.05`, the larger `median_iqr` wins (`reason = "spread"`).

- [ ] **Step 1: Write the failing tests**

```r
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
  expect_equal(s$near_max, c(0, 1))          # 0.85 * 3 = 2.55
  expect_equal(s$pos_neg, c(2.3 / 0.13, 2.7 / 0.15))
  expect_true(all(is.na(s$group_effect)))
  expect_match(s$note[2], "blank > neg")
  expect_gt(s$median_iqr[1], s$median_iqr[2])
})

test_that("summary uses uloq as limit; missing controls give NA with a note", {
  m <- inc_means_(); m$uloq <- 2.0
  s <- elisa_qc_incubation_summary_(m, inc_controls_()[0, ], od_max = 3)
  expect_equal(s$limit, c(2, 2))
  expect_true(all(is.na(s$pos_neg)))
  expect_match(s$note[1], "no pos well")
})

test_that("all-NA read gives NA metrics, no error", {
  m <- inc_means_(); m$value[m$incubation == "40min"] <- NA
  s <- elisa_qc_incubation_summary_(m, inc_controls_())
  expect_true(is.na(s$near_max[2]))
  expect_equal(elisa_qc_incubation_suggest_(s)$suggested, "20min")
})

test_that("suggestion: lowest near max, spread breaks ties within 5 points", {
  s <- tibble::tibble(analyte = "t", incubation = c("20min", "40min"),
                      near_max = c(0.10, 0.13), median_iqr = c(0.2, 0.5))
  g <- elisa_qc_incubation_suggest_(s, exported = "20min")
  expect_equal(g$suggested, "40min"); expect_equal(g$reason, "spread"); expect_true(g$differs)
})

test_that("group effect with group_col; plots build; scatter NULL with one read", {
  s <- elisa_qc_incubation_summary_(inc_means_(), inc_controls_(), group_col = "group")
  expect_false(anyNA(s$group_effect))
  expect_s3_class(elisa_qc_incubation_scatter_(inc_means_()), "ggplot")
  expect_s3_class(elisa_qc_incubation_dist_(inc_means_(), inc_controls_()), "ggplot")
  expect_null(elisa_qc_incubation_scatter_(dplyr::filter(inc_means_(), incubation == "20min")))
})
```

- [ ] **Step 2: Run, expect FAIL** -- `devtools::test(filter = "elisa_qc")`.

- [ ] **Step 3: Implement the four helpers** -- styling as `elisa_qc_cv_plot_()` (`theme_bw`, crosses for `excluded_keys` via `qc_is_excluded_()` / `qc_excluded_shape_()`). Scatter: pivot means wider by `incubation`, one panel per read pair (x first read, y second, in order of first appearance), colour = `qc_timepoint_()`, `geom_abline()` identity, dashed `geom_hline`/`geom_vline` at limit, Spearman rho (`stats::cor(method = "spearman", use = "complete.obs")`) in the subtitle; facet by analyte if several. Distribution: jitter per timepoint, facet `incubation`, controls as labelled `geom_hline`s, dashed line at limit.

- [ ] **Step 4: Run, expect PASS**.

- [ ] **Step 5: Commit** -- `feat(elisa): incubation comparison helpers for the QC report`

---

### Task 6: QC report -- per-read sections and comparison section

**Files:**
- Create: `inst/rmarkdown/templates/elisa-qc-template/skeleton/elisa-qc-sections.Rmd` (child; the existing sections from "Completeness" through "Flagged samples")
- Modify: `inst/rmarkdown/templates/elisa-qc-template/skeleton/skeleton.Rmd`
- Modify: `R/report_knit.R` only if the child must be copied next to the rendered skeleton (check `render_qc_()`)
- Test: `tests/testthat/test-elisa_prep.R` (render tests, real `report_knit_elisa_qc()`)

**Interfaces:**
- Consumes: Task 3 `info` fields, Task 5 helpers.
- Produces: rendered HTML with, for multi-read preps, headings `Incubation comparison`, `<read> (exported)`, `<read>`; single-read/no-column preps: today's headings without a read level.

- [ ] **Step 1: Write the failing tests**

```r
test_that("QC report with two reads has a comparison and one block per read", {
  # elisa_prep_run(FALSE, two-read file with controls, incubation_exported = "20min", group_col = NULL)
  html <- paste(readLines(report), collapse = "\n")
  expect_match(html, "Incubation comparison")
  expect_match(html, "20min \\(exported\\)")
  expect_match(html, "40min")
  expect_equal(lengths(regmatches(html, gregexpr(">Completeness<", html))), 2L)
})

test_that("compare_incubations = FALSE drops the comparison section", {
  # same with compare_incubations = FALSE
  expect_no_match(html, "Incubation comparison")
})

test_that("QC report without incubation column keeps today's layout", {
  # existing fixture, elisa_prep_run(FALSE, ...)
  expect_equal(lengths(regmatches(html, gregexpr(">Completeness<", html))), 1L)
  expect_no_match(html, "Incubation comparison|exported\\)")
})
```

- [ ] **Step 2: Run, expect FAIL**.

- [ ] **Step 3: Implement**

Skeleton setup: `reads <- if ("incubation" %in% names(prep$data)) c(info$incubation_exported, setdiff(unique(prep$data$incubation), info$incubation_exported)) else NA`. Overview gains rows "Incubations" and "Control wells" (only when relevant). Comparison section (only `isTRUE(qc$compare_incubations) && length(reads) >= 2`): summary `kable` (near max as %), suggestion sentence with `**Note:** the exported read differs from the suggestion.` when `differs`, scatter, distribution, via `emit_plot()`. Then loop `reads`: per read subset `prep$data` / `data` / `means` / `scored` / `excluded_keys` inputs, print `## <read>` (+ ` (exported)`) when `!is.na(read)`, and `knitr::knit_child("elisa-qc-sections.Rmd", envir = <env with the subsets>)`. Inside the child, section headings are `##` without a read and `###` with one (pass the prefix as a variable, e.g. `h <- if (is.na(read)) "##" else "###"`, and emit headings with `cat()` in `results = "asis"` chunks). Completeness for a read uses that read's `prep$data` rows.

- [ ] **Step 4: Run, expect PASS** -- `devtools::test(filter = "elisa_prep")`; open one rendered report manually and check the layout.

- [ ] **Step 5: Commit** -- `feat(elisa): QC report per incubation read plus comparison section`

---

### Task 7: Script template, curated template, docs, check

**Files:**
- Modify: `inst/scripts/elisa_prep_template.R` (INPUT assay block + PIPELINE call)
- Modify: `data-raw/make_curated_templates.R`, regenerate `inst/templates/elisa_curated_template.xlsx` (README sheet: `incubation` column)
- Modify: `CLAUDE.md` (ELISA bullets: reader, `elisa_reshape_wide()`, prep loop -- `incubation`, `incubation_exported`, `controls`, `od_max`, comparison section)
- Run: `devtools::document()`, `devtools::check()`

- [ ] **Step 1: Add to the script template's assay block** exactly the block from the spec ("Prep script" section) and pass `incubation_exported`, `compare_incubations`, `controls`, `od_max` in the `elisa_prep_run()` call.

- [ ] **Step 2: Verify the template still parses** -- the existing template parse test (`devtools::test(filter = "template")` or the file that parses `inst/scripts/*`) passes.

- [ ] **Step 3: Update curated template + CLAUDE.md**, run `Rscript data-raw/make_curated_templates.R`.

- [ ] **Step 4: `devtools::document()` then `devtools::check()`** -- expected: 0 errors, 0 warnings, only the NOTEs listed in CLAUDE.md.

- [ ] **Step 5: Commit** -- `docs(elisa): incubation reads in prep template, curated template and CLAUDE.md`
