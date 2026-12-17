# .............................................................................
# diagnosis_batch.R - every diagnosis condition in one query
#
# PURPOSE
#   mb_extract_diagnosis() runs one condition at a time and collect()s every
#   matching diagnosis row into R before finding each person's first one.
#   For a large condition (hypertension) that can be millions of rows, and
#   with a lazy LPR built from joined files, the joins run again for every
#   condition.
#
#   mb_extract_diagnosis_batch() gives the same result, but builds ONE query
#   for all conditions: a UNION ALL of per-condition branches over one shared
#   base, then the first diagnosis per person and condition worked out inside
#   the database. Only one row per person and condition is collect()ed.
#
#   On a lazy table the shared base is saved as a temporary DuckDB table
#   (compute()) before the branches are built. Without that, dbplyr writes
#   the base query out again inside every branch, and DuckDB's plan shows
#   the source (and any LPR joins) read once per condition (EXPLAIN on
#   synthetic data, 2026-11-20).
#
# THE SAME ANSWER AS mb_extract_diagnosis()
#   Every matching rule is copied from mb_diagnose_one() (R/diagnosis.R): the
#   loose "D optional" filter on the raw code, the exact match on the code in
#   WHO form, exclude codes, same-day de-duplication keeping the
#   alphabetically-first code, and dropping rows with no id, date or code.
#   Tests compare the two functions row by row, on a data frame and on DuckDB.
#
# WHY NOT A CHANGE TO mb_extract_diagnosis()
#   Sara, 2026-10-02: a separate function, at least for now, as on the
#   medication side. The existing function stays untouched and is still the
#   one to use for keep_events or per-condition resume.
#
# NOT RUN ON REAL DATA
#   Tested on synthetic data only. Not yet run on DST, and neither has the
#   sequential mb_extract_diagnosis(): this is not a new function next to a
#   validated one, both are unvalidated on real register data.
#
# CONTENTS
#   1. Writing a code in WHO form, in the database
#   2. The batched query
#   3. mb_extract_diagnosis_batch()
# .............................................................................


# 1. Writing a code in WHO form, in the database ----

#' Add `mb_norm`: the raw code in WHO form, the same as mb_normalize_icd10()
#'
#' Two paths, because R's sub()/gsub() have no dbplyr translation for DuckDB
#' (they are passed through by name and fail), and the back-reference a
#' one-line regex would need does not survive the trip into SQL. So on a lazy
#' table the rule is spelled out in DuckDB SQL: remove spaces and dots, upper
#' case, then drop a leading D only when a LETTER follows - the same
#' discrimination as mb_normalize_icd10(). A test checks both paths give the
#' same codes, including lower case, dots, spaces, "D" alone and NA.
#'
#' The SQL is DuckDB's (regexp_replace with 'g', regexp_matches). Other
#' databases are not supported on the lazy path.
#' @keywords internal
mb_add_who_code <- function(query) {
  if (!mb_is_lazy(query)) {
    return(dplyr::mutate(query, mb_norm = mb_normalize_icd10(.data$mb_raw)))
  }
  cleaned <- "UPPER(regexp_replace(mb_raw, '[[:space:].]', '', 'g'))"
  dplyr::mutate(query, mb_norm = dplyr::sql(paste0(
    "CASE WHEN regexp_matches(", cleaned, ", '^D[A-Z]') ",
    "THEN substr(", cleaned, ", 2) ELSE ", cleaned, " END"
  )))
}


# 2. The batched query ----

#' Build the lazy query: one row per person and condition
#'
#' Returns an UNCOLLECTED table with mb_id, condition, first_date, last_date,
#' onset_code, n_days (days with a matching record) and n_rows (matching
#' records). The caller collects once and splits by condition. On a lazy
#' table, building it already runs the shared base once, into a temporary
#' table (compute()).
#' @keywords internal
mb_diagnosis_batch_query <- function(lpr, codes, conditions, id_col, code_col,
                                     date_col, from, to, diag_types,
                                     diagtype_col, ids) {

  base <- mb_restrict_ids(lpr, id_col, ids)
  base <- mb_restrict_dates(base, date_col, from, to)
  if (!is.null(diag_types)) {
    base <- dplyr::filter(base, .data[[diagtype_col]] %in% !!diag_types)
  }

  rules <- lapply(conditions, function(condition) {
    rows    <- codes[codes$condition == condition, , drop = FALSE]
    include <- mb_normalize_icd10(unique(rows$code[!rows$exclude]))
    exclude <- mb_normalize_icd10(unique(rows$code[rows$exclude]))
    if (!length(include)) {
      stop("no include codes for condition '", condition, "'", call. = FALSE)
    }
    pattern <- mb_pattern(include)
    list(condition = condition,
         pattern   = pattern,
         # the same loose pre-filter as mb_diagnose_one(): the raw column
         # still carries the Danish D
         raw       = paste0("^D?(", substring(pattern, 3L)),
         exclude   = if (length(exclude)) mb_pattern(exclude) else NULL)
  })

  # One loose filter for all conditions together, so the shared base only
  # carries rows that some condition could match. Each branch below still
  # applies its own filters, so this cannot change any condition's result.
  all_raw <- paste0("^D?(", paste(vapply(rules, function(r)
    substring(r$pattern, 3L, nchar(r$pattern) - 1L), character(1)),
    collapse = "|"), ")")
  base <- dplyr::filter(base, grepl(!!all_raw, .data[[code_col]]))

  base <- dplyr::transmute(base,
                           mb_id   = .data[[id_col]],
                           mb_raw  = .data[[code_col]],
                           mb_date = .data[[date_col]])
  base <- mb_add_who_code(base)
  base <- dplyr::filter(base, !is.na(.data$mb_id), !is.na(.data$mb_date),
                        !is.na(.data$mb_norm), .data$mb_norm != "")
  # Saved once, so each branch reads this table rather than re-running the
  # source query (see the header). It holds only the four columns above and
  # the rows some condition could match, but on full LPR that can still be
  # large: it lives in the DuckDB session, not in R.
  if (mb_is_lazy(base)) {
    base <- dplyr::compute(base)
  }

  branches <- lapply(rules, function(r) {
    branch <- dplyr::filter(base, grepl(!!r$raw, .data$mb_raw),
                            grepl(!!r$pattern, .data$mb_norm))
    if (!is.null(r$exclude)) {
      branch <- dplyr::filter(branch, !grepl(!!r$exclude, .data$mb_norm))
    }
    # Same column order in every branch: UNION ALL lines columns up by
    # position, not by name.
    dplyr::transmute(branch, mb_id = .data$mb_id, mb_date = .data$mb_date,
                     mb_code = .data$mb_norm, condition = !!r$condition)
  })
  # Reduce(), not union_all(a, b, c): union_all's extra arguments are options,
  # so a third table passed directly would be silently dropped.
  matched <- Reduce(dplyr::union_all, branches)

  # na.rm = TRUE: SQL skips missing values anyway, and says so in a warning
  # on every run unless told it is intended. suppressWarnings(): on a local
  # data frame with no matching rows, dplyr test-runs min() on an empty
  # column and warns although the result is correctly empty - the same
  # harmless case as in R/extract_batch.R.
  daily <- suppressWarnings(
    matched %>%
      dplyr::group_by(.data$mb_id, .data$condition, .data$mb_date) %>%
      # One row per person, condition and day, keeping the alphabetically-
      # first code - the tie-break mb_diagnose_one() gets from sorting.
      dplyr::summarise(mb_code = min(.data$mb_code, na.rm = TRUE),
                       mb_rows = dplyr::n(), .groups = "drop")
  )
  people <- suppressWarnings(
    daily %>%
      dplyr::group_by(.data$mb_id, .data$condition) %>%
      dplyr::summarise(first_date = min(.data$mb_date, na.rm = TRUE),
                       last_date  = max(.data$mb_date, na.rm = TRUE),
                       n_days     = dplyr::n(),
                       n_rows     = sum(.data$mb_rows, na.rm = TRUE),
                       .groups    = "drop")
  )

  # The onset code is the code on the first day.
  onset <- dplyr::transmute(daily, mb_id = .data$mb_id,
                            condition = .data$condition,
                            first_date = .data$mb_date,
                            onset_code = .data$mb_code)
  dplyr::inner_join(people, onset, by = c("mb_id", "condition", "first_date"))
}


# 3. mb_extract_diagnosis_batch() ----

#' Extract every diagnosis condition in one query
#'
#' Gives the same result as [mb_extract_diagnosis()], but runs all conditions
#' in ONE query and works out each person's first diagnosis inside the
#' database, so only one row per person and condition is loaded into R. On a
#' lazy LPR built by joining the four LPR files, the rows any condition could
#' match are saved once as a temporary DuckDB table, so the joins run once
#' instead of once per condition. See the vignette, section *Building the LPR
#' table on DST*.
#'
#' **Tested on synthetic data only.** Neither this function nor
#' [mb_extract_diagnosis()] has been run on real register data. An option
#' next to [mb_extract_diagnosis()], not a replacement.
#'
#' The onset date means the same as in [mb_extract_diagnosis()]: the first
#' matching ICD-10 record in the `from`/`to` window, left-truncated at 1994
#' (ICD-10) and 1995 (outpatient, emergency and psychiatric records). See the
#' section "Onset date" there.
#'
#' @inheritParams mb_extract_diagnosis
#' @param lpr The diagnosis register: a lazy DuckDB table (dbplyr), or a
#'   plain data frame. On a lazy table the work runs in DuckDB; other
#'   databases are not supported, and neither are Arrow datasets (use
#'   [mb_extract_diagnosis()] for those).
#' @param resume Skip the query when every condition's `.rds` already exists
#'   in `outdir`. Coarser than [mb_extract_diagnosis()]'s resume: if one
#'   condition is missing, all of them are extracted again.
#'
#' @details
#' Differences from [mb_extract_diagnosis()]:
#' * No `keep_events`: the raw rows are never loaded into R, which is the
#'   point. Use [mb_extract_diagnosis()] to inspect them.
#' * One query for all conditions, so an error in it stops every condition,
#'   not just one. The summary marks them all `"error"`.
#' * Resume works for the whole run, not per condition (see `resume`).
#'
#' @return With `outdir`: a summary data frame, invisibly. Without: a named
#'   list of per-condition data frames, with the summary attached as an
#'   attribute. The columns are the same as [mb_extract_diagnosis()]'s, so
#'   [mb_merge_all()] and [mb_load_conditions()] work on either. The summary
#'   counts are defined the same way too (see [mb_extract_diagnosis()]).
#' @examples
#' # A tiny made-up diagnosis register (LPR-style column names)
#' lpr <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   C_DIAG     = c("DE110", "DE109", "DI500"),
#'   D_INDDTO   = as.Date(c("2010-05-01", "2012-03-01", "2015-01-01")),
#'   C_DIAGTYPE = c("B", "A", "A")
#' )
#' codes <- mb_codelist(conditions = c("diabetes", "heart_failure"))
#'
#' # Same result as mb_extract_diagnosis(), from one query
#' dx <- mb_extract_diagnosis_batch(lpr, codes = codes, verbose = FALSE)
#' dx$diabetes
#' @export
mb_extract_diagnosis_batch <- function(lpr,
                                       conditions      = NULL,
                                       codes           = mb_codelist(),
                                       outdir          = NULL,
                                       resume          = TRUE,
                                       id_col          = "pnr",
                                       code_col        = "C_DIAG",
                                       date_col        = "D_INDDTO",
                                       from            = NULL,
                                       to              = NULL,
                                       diag_types      = NULL,
                                       diagtype_col    = "C_DIAGTYPE",
                                       dedupe_same_day = TRUE,
                                       ids             = NULL,
                                       verbose         = TRUE) {

  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.", call. = FALSE)
  }
  if (inherits(lpr, c("arrow_dplyr_query", "ArrowObject"))) {
    stop("mb_extract_diagnosis_batch() needs a DuckDB table or a data frame, ",
         "not an Arrow dataset.\n",
         "Fix: open the parquet files with DuckDB as in the README, or use ",
         "mb_extract_diagnosis(), which accepts Arrow.", call. = FALSE)
  }

  checked    <- mb_check_diagnosis_input(lpr, conditions, codes, id_col,
                                         code_col, date_col, diag_types,
                                         diagtype_col)
  codes      <- checked$codes
  conditions <- checked$conditions

  from <- mb_as_bound(from, "from")
  to   <- mb_as_bound(to,   "to")
  mb_check_window(from, to)
  lpr  <- mb_prepare_date_col(lpr, date_col)
  mb_check_ids(lpr, id_col, ids)

  if (!is.null(outdir) && !dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }

  # Diagnoses have no prescription rule to group by, so every condition goes
  # into the same, single batch.
  # min_prescriptions / window_days are NA: they are medication rules, but
  # the shared driver writes them into every summary row.
  batch <- list(conditions        = conditions,
                label             = "diagnoses, all conditions in one query",
                unit              = "diagnosis records",
                min_prescriptions = NA_integer_,
                window_days       = NA_integer_)

  worker <- function(batch) {
    collected <- dplyr::collect(mb_diagnosis_batch_query(
      lpr, codes, batch$conditions, id_col, code_col, date_col, from, to,
      diag_types, diagtype_col, ids))

    stats::setNames(lapply(batch$conditions, function(condition) {
      rows <- collected[collected$condition == condition, , drop = FALSE]
      if (!nrow(rows)) {
        # mb_null_diagnosis() returns a whole worker result; only its empty,
        # correctly-shaped data frame is needed here.
        return(list(data = mb_null_diagnosis(id_col, condition, NA, NA)$data,
                    n_rows = 0L, n_persons_any = 0L, n_persons = 0L))
      }
      # Sorted by person in byte order, as data.table sorts in
      # mb_diagnose_one(), so the two functions return rows in the same order.
      rows <- rows[order(rows$mb_id, method = "radix"), , drop = FALSE]

      out <- data.frame(
        id         = rows$mb_id,
        condition  = condition,
        source     = "diagnosis",
        onset_date = mb_as_date(rows$first_date, date_col),
        onset_code = rows$onset_code,
        n_records  = as.integer(if (dedupe_same_day) rows$n_days
                                else rows$n_rows),
        first_date = mb_as_date(rows$first_date, date_col),
        last_date  = mb_as_date(rows$last_date, date_col),
        stringsAsFactors = FALSE
      )
      names(out)[1] <- id_col
      rownames(out) <- NULL

      # n_rows is the sum of n_records, the definition every extractor uses,
      # so it counts days when dedupe_same_day = TRUE. It used to be the raw
      # row count here, which made this summary disagree with
      # mb_extract_diagnosis()'s on identical onset tables.
      list(data = out, n_rows = as.integer(sum(out$n_records)),
           n_persons_any = nrow(out), n_persons = nrow(out))
    }), batch$conditions)
  }

  run <- mb_run_batches(list(batch), worker, outdir, resume, verbose,
                        source = "diagnosis")
  mb_finish_run(run, outdir, verbose)
}
