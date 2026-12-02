#' Export a QC-approved ELISA prep result to the database
#'
#' The final step of the ELISA prep / QC loop, run from the prep script with
#' `final <- TRUE`. Takes the prep result exactly as the last QC report showed
#' it ([elisa_prep_load()]), writes every sample (exclusions are flagged on read, see
#' [db_write_exclusions()]) and replaces the import unit (the curated file's
#' name) in `elisa_measurements`. Calling it is the user's "QC passed".
#'
#' Checks first and writes nothing if: a sample without date belongs to a
#' mouse with no `end_date`; one mouse x tissue x date x analyte x replicate occurs
#' twice (after empty dates are resolved to the subject's `end_date`); the
#' source file or QC report lies outside `data_dir`. Experiment and subjects
#' must already be registered; samples and the assay are registered here.
#'
#' If the import unit is already in the database, asks before overwriting
#' ("no" changes nothing). On "yes", one transaction deletes its rows, inserts
#' the new ones and writes an `import_log` row (linked to the previous export
#' via `supersedes_import_id`). Exclusion rows matching no sample only give a
#' message.
#'
#' If the data has an `incubation` column (several reads of one plate), only
#' the rows of `info$incubation_exported` are exported, without the column;
#' the other reads are not stored.
#'
#' @param con A `DBI` connection from [db_connect()].
#' @param prep A prep result from [elisa_prep_load()].
#' @param exclusions Optional tibble -- the meta workbook's `exclusions` sheet.
#'   `NULL` = nothing reported. Only used for the export message about
#'   this unit's own rows -- rules are stored by [db_write_exclusions()]. A
#'   dated row matches the stored date; end-point samples carry the mouse's
#'   end date.
#' @param data_dir The project's `data/` folder; `source_file` and
#'   `qc_report` are stored relative to it.
#' @param overwrite `NULL` (default) asks interactively when the import unit
#'   exists (errors in a non-interactive session); `TRUE` / `FALSE` answers
#'   without asking.
#' @returns Invisibly, the new `import_id`, or `NULL` if the overwrite was
#'   declined.
#' @examples
#' \dontrun{
#' prep <- elisa_prep_load(path)
#' db_export_elisa(con, prep, meta_read(meta_path)$exclusions)
#' }
#' @export
db_export_elisa <- function(con, prep, exclusions = NULL, data_dir = "data",
                            overwrite = NULL) {
  if (is.null(prep$paths)) {
    stop("`prep` must come from elisa_prep_load().", call. = FALSE)
  }
  info <- prep$info
  root <- info$root
  data <- elisa_export_incubation_(prep$data, info$incubation_exported)

  prepared <- prepare_sample_export_(
    con, data, exclusions, info$assay,
    key = c("mouse_ID", "tissue", "collected_at", "analyte", "replicate"),
    key_label = "mouse_ID x tissue x date x analyte x replicate"
  )
  data <- prepared$data
  matched <- prepared$matched

  source_file <- relative_to_data_dir_(info$source_path, data_dir)
  qc_report <- relative_to_data_dir_(prep$paths$qc, data_dir)

  if (!confirm_replace_(con, "elisa_measurements", root, overwrite)) {
    message("Not exported -- nothing changed.")
    return(invisible(NULL))
  }

  db_write_samples(con, dplyr::distinct(
    data, mouse_id = mouse_ID, tissue, collected_at))
  db_write_assay(con, info$assay, domain = "elisa")
  assay_id <- lookup_assay_id_(con, info$assay, domain = "elisa")
  rows <- tibble::tibble(
    sample_id = as.integer(lookup_sample_ids_(
      con, data$mouse_ID, data$tissue, data$collected_at)),
    assay_id = as.integer(assay_id),
    import_unit = root,
    analyte = as.character(data$analyte),
    replicate = as.integer(data$replicate),
    value = as.numeric(data$value),
    unit = as.character(data$unit),
    result_status = as.character(data$result_status),
    lloq = as.numeric(data$lloq),
    uloq = as.numeric(data$uloq),
    source_file = source_file
  )

  import_id <- replace_import_(
    con, "elisa", "elisa_measurements", rows, root, source_file, qc_report
  )
  message(
    "Exported '", root, "': ", nrow(dplyr::distinct(data, mouse_ID, tissue, collected_at)),
    " samples, ", n_rows_written_(con, import_id), " measurement rows, ",
    nrow(dplyr::distinct(matched$excluded_samples, mouse_ID, tissue, collected_at)),
    " sample(s) match an exclusion rule (stored, flagged on read)."
  )
  invisible(import_id)
}

# Internal: keep only the exported incubation read and drop the column. Data
# without an `incubation` column is returned unchanged.
elisa_export_incubation_ <- function(data, incubation_exported) {
  if (!"incubation" %in% names(data)) return(data)
  reads <- unique(as.character(data$incubation))
  if (is.null(incubation_exported)) {
    if (length(reads) > 1L) {
      stop("The prep holds several incubation reads (", paste(reads, collapse = ", "),
           ") but no `incubation_exported` -- rerun the prep script with it set.",
           call. = FALSE)
    }
    incubation_exported <- reads
  }
  keep <- data$incubation %in% incubation_exported
  message("Exporting incubation '", incubation_exported, "' (", sum(keep), " of ",
          nrow(data), " rows; other reads not stored).")
  dplyr::select(data[keep, , drop = FALSE], !"incubation")
}
