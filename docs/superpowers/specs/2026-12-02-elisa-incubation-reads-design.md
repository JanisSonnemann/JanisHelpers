# ELISA: several incubation reads in one curated file

Date: 2026-12-02
Status: draft -- awaiting approval

## Intent

Anti-MPO titer ELISAs are read at two (or more) incubation times, e.g. the same
plate after 20 and 40 min. Today each read needs its own curated file and its
own prep / QC / export run, and nothing helps choose between them. Putting both
reads in one file as repeated rows silently turns them into technical
replicates.

Goal: one curated workbook per plate holds every read, marked by an
`incubation` column. It runs through the normal `elisa_prep_run()` loop as one
import unit. The QC report runs its existing checks once per read and adds an
"Incubation comparison" section that helps pick the best read. Only the chosen
read is exported to the database.

This will run on every anti-MPO ELISA, so it belongs in the package, not in an
analysis doc.

## Goals

- Optional `incubation` column in the wide sheet (`elisa_reshape_wide()`) and
  the curated long sheet (`elisa_read_curated()`), kept as its own column and
  never numbered as replicates.
- The prep script names the read that goes to the DB in a clearly labelled
  setting, `incubation_exported`, plus a switch `compare_incubations` for the
  new report section.
- The existing QC report sections run once per read.
- A new report section compares the reads (saturation, signal over controls,
  spread across mice, agreement between reads, group effect, suggested read).
- Control wells (`pos`, `neg`, `Blank`) can stay in the sheet: they are set
  aside before QC and export, and used by the comparison.
- The export writes only the rows of `incubation_exported`.

## Non-goals

- No DB schema change. `elisa_measurements` gets no incubation column; the
  non-exported read is kept only in the workbook, the prep `.rds` and the QC
  report.
- No change to `plot_timecourse()` or any analysis / `db_` query function:
  downstream data always comes from a single read.
- No standard-curve fitting or titer calculation from ODs.
- No automatic choice: the report suggests a read, the user sets
  `incubation_exported`.

## Anti-goals

- Files without an `incubation` column must behave exactly as today (same
  data, same report layout, same export).
- Never export a mix of reads, and never export a read different from the one
  the QC report was rendered for.
- Never average or CV across reads in any existing QC check.

## Constraints

- Follows the package conventions in `CLAUDE.md` (domain prefixes, `|>`,
  `pkg::fn()`, roxygen, tests mirroring source, `devtools::check()` clean).
- The prep stale check (`elisa_prep_load()`) must keep working; `elisa_reshape_wide()`
  must keep rewriting the long file only when its content changes.
- Histology (`histo_read_curated()` shares `read_curated_values_()`) must not
  change behaviour.

## Approaches considered

- **A. Function only** (`elisa_compare_reads(paths)` over one file per read):
  no pipeline change, but no saved record and two files per plate.
- **B. Function + separate comparison report**: saved record, pipeline
  untouched, still one file per read.
- **C. Reads in one file, built into the prep loop** -- picked by the user.
  One workbook per plate, one prep script, comparison inside the normal QC
  report. Costs changes to reshape, reader, prep, QC template, export and the
  script template. Variant chosen: only the chosen read goes to the DB (the
  "store both reads" variant was rejected -- it needs a schema change and
  every analysis would have to filter).

## Design

### Workbook layout

- Wide sheet: optional column `incubation` (header matched case-insensitively,
  like `analyte` / `tissue`). One row per mouse x incubation (x analyte x
  tissue). Values are free text, e.g. `20min`, `40min`; trimmed.
- `elisa_reshape_wide()` carries it into the `_long.xlsx` as column
  `incubation`, placed after `date`. Rows of different incubations are never
  replicates of each other (replicate numbering is per mouse x tissue x
  analyte x incubation). Output sorting adds incubation (in order of first
  appearance) after tissue.
- Curated long sheet: optional column `incubation`. `elisa_read_curated()`
  returns it as a character column after `collected_at`; replicates are
  numbered per mouse x tissue x date x incubation. Without the column the
  output has no `incubation` column (unchanged shape). If the column exists,
  an empty cell on a row with a `mouse_ID` is an error naming the mouse(s).
  `incubation` is excluded from the analyte columns.
- Controls stay in the sheet with their IDs (`pos`, `neg`, `Blank`); reshape
  and reader treat them like any other row.

### Prep script (`inst/scripts/elisa_prep_template.R`)

New settings in the INPUT section, assay block:

```r
# Several incubation reads in the file (column `incubation`, e.g. 20min / 40min)?
incubation_exported <- NULL      # the read exported to the DB, e.g. "20min"; NULL = file has one read
compare_incubations <- TRUE      # QC report: section comparing all reads
controls            <- c("pos", "neg", "Blank")  # control-well IDs, set aside before QC / export
od_max              <- 3.0       # plate reader's upper OD limit (saturation check)
```

All four are passed to `elisa_prep_run()`. The project script
`mpo-elisa-20min-prep.R` is not changed by this work; the user copies the new
block in.

### `elisa_prep_run()` / `elisa_prep_save()`

New arguments on `elisa_prep_run()`: `incubation_exported = NULL`,
`compare_incubations = TRUE`, `controls = c("pos", "neg", "Blank")`;
`od_max` goes through `...` to `elisa_prep_save()` (new QC setting, default
3.0, stored in `info$qc`).

`final = FALSE`:
1. Read the curated file, apply `prepare()`.
2. Split off control rows (`mouse_ID %in% controls`, exact match after trim)
   into `controls_data` before the `meta_annotate()` join. Stored in the prep
   as `info$controls` (tibble, same columns as `data` minus joined ones);
   zero rows if none. Controls never reach completeness, outliers or export.
   Applies to files without an `incubation` column too (also fixes control
   rows counted as unknown mice today).
3. If `data` has an `incubation` column with more than one distinct value:
   `incubation_exported` must be one of them, else error listing the values.
   If the column has exactly one value, `incubation_exported` may be `NULL`
   (that value is used) or must equal it. If there is no column,
   `incubation_exported` must be `NULL` (error otherwise).
4. Save every read in `data`; store `info$incubation_exported` (character or
   `NULL`) and `info$qc$compare_incubations`, `info$qc$od_max`.

`final = TRUE`:
- `elisa_prep_load()` as today, then: if the script's `incubation_exported`
  differs from `info$incubation_exported`, stop -- "the QC report was rendered
  for <old>; rerun with final <- FALSE". (Stale check for a changed choice.)
- Pass the prep on to `db_export_elisa()`.

### Export (`db_export_elisa()`)

- If `data` has an `incubation` column, keep only rows with
  `incubation == info$incubation_exported`, then drop the column, before any
  key check, sample write or exclusion matching. Message: "Exporting
  incubation '<x>' (<n> of <m> rows; other reads not stored)."
- Controls are never in `data`, so nothing changes for them here.
- `import_unit` = file root as today. The chosen read is not stored in the DB
  (no schema change); it is visible in the QC report and the prep `.rds`.

### QC report (`elisa-qc-template`)

Overview table gains rows: "Incubations" (all values, exported one marked
`(exported)`) and "Control wells" (count per ID, or "none"). Only shown when
relevant (incubation column present / controls found).

**Existing sections per read.** Completeness, duplicate samples, exclusions,
empty values, range, replicate agreement, outliers and flagged samples run
once per incubation on that read's rows only. Layout: one level-2 heading per
read (`## 20min (exported)`, `## 40min`), exported read first, the existing
sections as level-3 headings below it (TOC depth already 4). Implementation
suggestion: move the existing sections into a child Rmd knit once per read
with that read's `data` / `means` / `scored`. Without an `incubation` column
the report renders the sections exactly as today (no extra heading level).

**New section "Incubation comparison"** -- only when `compare_incubations` is
`TRUE` and the file has >= 2 reads; placed after Overview, before the per-read
sections. Uses replicate means per mouse x tissue x timepoint x analyte x
incubation (excluded samples stay in, drawn as crosses where points are
drawn, like other QC plots). Per analyte (facet / sub-heading if several):

1. **Summary table**, one row per read:
   - `near max`: share of mouse values >= 0.85 x limit, where limit = ULOQ of
     that analyte if the `range` sheet gives one, else `od_max`.
   - `pos/neg`, `pos/blank`: ratio of the control means for that read
     (`NA` with a note when a control is missing; a note when a control value
     looks implausible, e.g. blank > neg).
   - `median IQR`: median over timepoints of the IQR of mouse values.
   - `group effect` (only with `group_col`): median over timepoints of
     (max group median - min group median) / pooled IQR. Descriptive, no test.
2. **Scatter** of every pair of reads: mouse values read A (x) vs read B (y),
   per timepoint colour, identity line, dashed lines at the limit, Spearman
   rho in the subtitle. Bending below the identity-parallel trend near the
   limit shows saturation.
3. **Distribution** per read: jittered mouse values per timepoint, control
   wells as labelled horizontal marks, dashed line at the limit.
4. **Suggested read**: the read with the lowest `near max`; if within 5
   percentage points of each other, the one with the larger `median IQR`. One
   sentence naming it and the deciding metric, and whether it equals
   `incubation_exported` (if not: "**Note:** the exported read differs from
   the suggestion.").

New internal helpers in `R/elisa_qc.R` (`elisa_qc_incubation_summary_()`,
`elisa_qc_incubation_scatter_()`, `elisa_qc_incubation_dist_()`,
`elisa_qc_incubation_suggest_()`), each testable on a small tibble.

## Decided by the user

- Approach C, only the chosen read in the DB.
- Script setting is called `incubation_exported`; a switch turns the
  comparison section on/off.
- Existing QC sections run per read.
- Comparison section contents as above (saturation, signal/controls, spread,
  agreement, group effect, suggestion).
- `plot_timecourse()` and downstream functions unchanged.

## Calls made in this design (check these)

- Column name `incubation` (the user's term was "duration"/"incubation
  timepoint").
- Controls identified by ID (`controls` argument), set aside for all files,
  stored in `info$controls`.
- Saturation threshold 0.85 x `od_max` (default 3.0) or ULOQ; suggestion rule
  and 5-point tie band.
- A changed `incubation_exported` between QC and export is an error, not a
  silent re-filter.
- Empty `incubation` cell is an error rather than "applies to all reads".

## Left to the builder

- Exact child-Rmd mechanics and plot styling (follow existing `elisa_qc_*`
  plots and `emit_plot()`).
- Message wording.
- Test fixtures: a small curated `.xlsx` with two incubations, controls and
  two timepoints under `tests/fixtures/` (or built in a temp dir by the test).
- Updating `CLAUDE.md` (ELISA bullets: reader, reshape, prep loop) and the
  curated template README / `data-raw/make_curated_templates.R` to mention the
  `incubation` column.
