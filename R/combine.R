# .............................................................................
# combine.R - putting the per-condition files back together
#
# PURPOSE
#   mb_extract_medication() writes one .rds per condition, which is what makes a
#   long run resumable but is not what anyone analyses. These functions read
#   them back into the two shapes an analysis actually uses: long (one row per
#   person-condition) and wide (one column per condition).
#
# INPUT   the outdir used for mb_extract_medication()
# OUTPUT  data frames; nothing is written
#
# WHY THE SHAPES ARE SEPARATE
#   Long keeps every detail - which code triggered onset, how many dispensings,
#   first and last date - and is what you check before trusting anything. Wide
#   throws all of that away to keep one date per condition, and is what goes
#   into a regression. Going long -> wide is lossy on purpose.
#
# CONTENTS
#   1. Reading the extraction output
#   2. Reshaping
#   3. Counting
# .............................................................................
# 1. Reading the extraction output ----

#' The .rds files in a directory that are conditions
#'
#' `keep_events` writes `<condition>_all_events.rds` alongside the results.
#' Those are raw records with a different shape, so reading them back as
#' conditions fails - which it did, until this was factored out and used by
#' both readers.
#' @keywords internal
mb_condition_files <- function(dir, full.names = TRUE) {
  files <- list.files(dir, pattern = "\\.rds$")
  files <- files[!grepl("_all_events\\.rds$", files)]
  if (full.names) file.path(dir, files) else files
}


#' Load the per-condition .rds files written by mb_extract_medication()
#'
#' @param dir The `outdir` used for [mb_extract_medication()].
#' @param conditions Conditions to load. `NULL` = every `.rds` in `dir`.
#' @return One long data frame, one row per person-condition. `NULL` if every
#'   file was empty.
#' @examples
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' rx_dir <- file.path(tempdir(), "example_load")
#' mb_extract_medication_batch(lmdb,
#'                             codes = mb_codelist(conditions = c("diabetes",
#'                                                                "dyslipidemia")),
#'                             outdir = rx_dir, from = as.Date("1997-01-01"),
#'                             verbose = FALSE)
#'
#' # Every condition in the folder, stacked into one long table
#' mb_load_conditions(rx_dir)
#' @export
mb_load_conditions <- function(dir, conditions = NULL) {

  if (!dir.exists(dir)) stop("No such directory: ", dir, call. = FALSE)

  files <- mb_condition_files(dir)
  if (!length(files)) stop("No condition .rds files in ", dir, call. = FALSE)

  if (!is.null(conditions)) {
    wanted  <- file.path(dir, paste0(conditions, ".rds"))
    # Silently returning fewer conditions than asked for would quietly
    # undercount multimorbidity, so a missing file is an error.
    not_yet <- conditions[!file.exists(wanted)]
    if (length(not_yet)) {
      stop("Not extracted yet: ", paste(not_yet, collapse = ", "),
           call. = FALSE)
    }
    files <- wanted
  }

  parts <- lapply(files, function(f) {
    one_condition <- readRDS(f)
    if (!nrow(one_condition)) return(NULL)
    # The file name is authoritative. A stale `condition` column can survive a
    # renamed code list; the file name cannot.
    one_condition$condition <- tools::file_path_sans_ext(basename(f))
    one_condition
  })

  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) {
    warning("Every file was empty - no one met the criteria.", call. = FALSE)
    return(NULL)
  }

  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}
# 2. Reshaping ----

#' Turn the long result into one column per condition
#'
#' @param long Output of [mb_load_conditions()].
#' @param id_col Person id column name.
#' @param value Which column to spread: `"onset_date"` (default) or a count
#'   column. Counts are stored as `"n_records"`; `"n_dispensations"` is
#'   accepted as an alias for the same column when present under either name.
#' @return A wide data frame: one row per person, one column per condition.
#'   `NA` means the person never met that condition's criteria. Always a
#'   plain data frame, also when `long` is a data.table.
#' @examples
#' long <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   condition  = c("diabetes", "ihd", "ihd"),
#'   onset_date = as.Date(c("2010-01-01", "2018-01-01", "2012-01-01"))
#' )
#'
#' # One row per person, one onset-date column per condition
#' mb_to_wide(long)
#' @export
mb_to_wide <- function(long, id_col = "pnr", value = "onset_date") {

  mb_check_table(long, "long")
  # A data.table evaluates long[long$condition == condition, ] inside the
  # table, so `condition` there is the COLUMN, not the loop variable below:
  # every row matched and every person got every condition (review code-01,
  # 2026-10-18). A plain data frame has no such scoping.
  long <- as.data.frame(long)
  # Count column is n_records everywhere; keep n_dispensations as a friendly
  # alias so older docs / scripts still work.
  if (!value %in% names(long)) {
    if (value == "n_dispensations" && "n_records" %in% names(long)) {
      value <- "n_records"
    } else if (value == "n_records" && "n_dispensations" %in% names(long)) {
      value <- "n_dispensations"
    }
  }
  for (nm in c(id_col, "condition", value)) {
    if (!nm %in% names(long)) {
      stop("Column '", nm, "' not found in `long`.", call. = FALSE)
    }
  }

  # Only people who met at least one condition appear here, because that is all
  # the extraction wrote. Join onto the study population to get the healthy
  # ones back - they are not absent from the data, they are absent from these
  # files by construction.
  ids        <- sort(unique(long[[id_col]]))
  conditions <- sort(unique(long$condition))

  out <- data.frame(ids, stringsAsFactors = FALSE)
  names(out) <- id_col

  for (condition in conditions) {
    one <- long[long$condition == condition, , drop = FALSE]
    # match() silently takes the first row. One person should appear once per
    # condition; more than that means two runs were stacked, and quietly
    # keeping whichever came first would be an arbitrary choice of onset date.
    if (anyDuplicated(one[[id_col]])) {
      warning("Condition '", condition, "': ",
              sum(duplicated(one[[id_col]])), " duplicated person row(s). ",
              "Keeping the first of each - check the input.", call. = FALSE)
    }
    out[[condition]] <- one[[value]][match(ids, one[[id_col]])]
  }
  out
}


#' Stop with a useful message when a reshaping input is not a table
#'
#' [mb_merge_all()] and [mb_load_conditions()] return `NULL` when nobody met
#' any condition. Passed on, that used to stop with "is.data.frame(long) is
#' not TRUE", which says neither what happened nor what to do.
#' @param x What the caller passed.
#' @param arg The argument name, for the message.
#' @keywords internal
mb_check_table <- function(x, arg) {
  if (is.data.frame(x)) return(invisible(NULL))
  if (is.null(x)) {
    stop("`", arg, "` is NULL. mb_merge_all() and mb_load_conditions() ",
         "return NULL when nobody met any condition, so there is nothing ",
         "here to reshape or count. Check the extraction summaries and the ",
         "merge messages for why nobody qualified.", call. = FALSE)
  }
  stop("`", arg, "` must be a data frame, not ", class(x)[1], ".",
       call. = FALSE)
}
# 3. Counting ----

#' Count how many of the conditions each person has
#'
#' @param wide Output of [mb_to_wide()], or that table joined onto your study
#'   population (so people with no conditions are included and count 0).
#' @param id_col Person id column name.
#' @param as_of Optional. Count only conditions that started before this date.
#'   One of:
#'   * `NULL` (default): count every condition, whenever it started.
#'   * one date, the same for everyone, e.g. `"2015-01-01"`.
#'   * the NAME of a date column in `wide`, e.g. `"index_date"`, to give each
#'     row its own date. That column is never counted as a condition.
#'   * a vector of dates, one per row of `wide`.
#'
#'   Dates are a `Date`, a date-time (taken in its own time zone, not UTC)
#'   or text written `"YYYY-MM-DD"`. A number such as `2015` is an error: R
#'   would read it as days since 1970 (1975-07-08). So is a single text value
#'   that is neither a column of `wide` nor such a date (a misspelt column
#'   name, say).
#' @param include_same_day Also count a condition that started ON the `as_of`
#'   date. `FALSE` (default): only conditions that started before it, so a
#'   diagnosis made on the index date is not counted as already present.
#' @param conditions Names of the condition columns to count. `NULL`
#'   (default): every date column except `id_col` and the `as_of` column
#'   (when `as_of` names a column). The columns used are printed, and a date
#'   column whose name is not a condition key in the bundled code lists (an
#'   `index_date` or entry date, say) gives a warning, because it would be
#'   counted as a condition. Name the columns here to rule that out, e.g.
#'   `conditions = setdiff(names(wide), "pnr")` with `wide` from
#'   [mb_to_wide()]. This matters most with a literal `as_of` date: then a
#'   cohort's `index_date` column is NOT skipped.
#'
#'   Columns named here may also hold 0/1 indicators, `TRUE`/`FALSE` or
#'   counts (for example the output of `indicators = TRUE`, or
#'   `mb_to_wide(long, value = "n_records")`): a value above 0, or `TRUE`,
#'   counts, and 0, `FALSE` and `NA` do not. Such columns hold no date, so
#'   `as_of` cannot be used with them. Text and factor columns are an error.
#' @param indicators Replace each condition's onset date with 1 (present at
#'   `as_of`) or 0 (absent), for use as covariates. `FALSE` (default) keeps
#'   the dates.
#' @param verbose Print which columns were counted.
#' @return `wide` with `n_conditions` and `multimorbid` added. A data.table
#'   is accepted and returned as one.
#'
#' The input must be wide. Long output (from [mb_load_conditions()] or
#' [mb_merge_all()]: one row per person-condition, with a `condition` column
#' and date columns such as `onset_date`, `icd_date` and `rx_date`) is an
#' error, because its date columns would be counted as conditions and its
#' rows are not people. Call [mb_to_wide()] first.
#'
#' @section What this does not do:
#' Conditions are counted independently here. Cross-condition exclusions
#' (for example statins after IHD not counting towards dyslipidemia; rule
#' table in [mb_exclusion_rules()]) are an optional stage-2 pass via
#' [mb_apply_exclusions()] on `long` before [mb_to_wide()], not baked into
#' extract or this counter. There is still no diagnosis+prescription AND
#' logic here - that lives in [mb_merge_conditions()]. See the sections
#' "Optional: cross-condition exclusion rules" and "Merge logic (OR / AND)"
#' in `vignette("regmorbidity")`.
#'
#' `as_of` counts onsets up to a date but cannot express recovery: once a
#' condition starts here, it never ends. The Stata original splits follow-up
#' into spells that can close again. That is a different estimand, not an
#' approximation of this one.
#' @examples
#' long <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   condition  = c("diabetes", "ihd", "ihd"),
#'   onset_date = as.Date(c("2010-01-01", "2018-01-01", "2012-01-01"))
#' )
#' wide <- mb_to_wide(long)
#'
#' # The same date for everyone. On `wide` alone every date column is a
#' # condition, but only people with at least one condition are rows: join
#' # onto your study population before computing a prevalence or a mean
#' # count (below).
#' mb_count_conditions(wide, as_of = "2015-01-01")
#'
#' # Each person's own index date. `cohort` stands for YOUR study population
#' # (one row per person, with pnr and index_date). Join onto it first, so
#' # people with no conditions are included (and count 0).
#' cohort <- data.frame(pnr = c("a", "b", "c"),
#'                      index_date = as.Date(c("2015-01-01", "2011-01-01",
#'                                             "2016-01-01")))
#' cohort_with_conditions <- merge(cohort, wide, by = "pnr", all.x = TRUE)
#' mb_count_conditions(cohort_with_conditions, as_of = "index_date",
#'                     indicators = TRUE)
#'
#' # The same date for everyone on the cohort table: name the condition
#' # columns, or index_date would be counted as a condition too.
#' mb_count_conditions(cohort_with_conditions, as_of = "2015-01-01",
#'                     conditions = setdiff(names(wide), "pnr"))
#' @export
mb_count_conditions <- function(wide, id_col = "pnr", as_of = NULL,
                                include_same_day = FALSE, conditions = NULL,
                                indicators = FALSE, verbose = TRUE) {

  mb_check_table(wide, "wide")
  # A data.table reads wide[, conditions] as a column called `conditions`
  # and stops (review code-01, 2026-10-18). Work on a plain data frame and
  # give a data.table back at the end, as mb_apply_exclusions() does.
  was_data_table <- inherits(wide, "data.table")
  wide <- as.data.frame(wide)
  mb_stop_if_long(wide, conditions, id_col)

  # as_of given as a column name: each row gets its own date, and that column
  # must not be mistaken for a condition below.
  as_of_col <- NULL
  if (is.character(as_of) && length(as_of) == 1L && as_of %in% names(wide)) {
    as_of_col <- as_of
    as_of     <- wide[[as_of_col]]
  } else if (is.character(as_of) && length(as_of) == 1L &&
             !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", trimws(as_of))) {
    # A misspelt column name used to reach as.Date() and fail with R's
    # "character string is not in a standard unambiguous format".
    stop("as_of = \"", as_of, "\" is neither a column of `wide` nor a date ",
         "written YYYY-MM-DD. Columns: ", paste(names(wide), collapse = ", "),
         ".", call. = FALSE)
  }
  # Numbers are refused (R reads 2015 as 1975-07-08) and date-times are taken
  # in their own time zone, as for from/to.
  if (!is.null(as_of)) {
    as_of <- mb_as_of_dates(as_of, if (is.null(as_of_col)) "as_of" else
      as_of_col)
  }

  if (is.null(conditions)) {
    # Earlier versions counted EVERY column except the id. Joined onto a
    # cohort, that counted the index date (and sex, age, ...) as conditions,
    # silently adding one per extra column. Date columns only, and say which.
    skip <- c(id_col, as_of_col, "n_conditions", "multimorbid")
    is_date <- vapply(wide, function(x) inherits(x, "Date"), logical(1))
    conditions <- setdiff(names(wide)[is_date], skip)
    if (!length(conditions)) {
      stop("No condition columns found: mb_count_conditions() looks for ",
           "date columns (onset dates from mb_to_wide()). If your table ",
           "holds 0/1 indicators, TRUE/FALSE or counts instead, name the ",
           "columns with `conditions =`: a value above 0 (or TRUE) counts, ",
           "and 0, FALSE and NA do not. `as_of` cannot be used then, ",
           "because such columns hold no date.", call. = FALSE)
    }
    if (verbose) {
      message("Counting ", length(conditions), " condition column(s): ",
              paste(conditions, collapse = ", "))
    }
    mb_warn_unknown_date_columns(conditions)
  } else {
    missing_cols <- setdiff(conditions, names(wide))
    if (length(missing_cols)) {
      stop("These condition columns are not in the table: ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
  }
  mb_check_condition_column_types(wide, conditions, as_of)

  # One logical column per condition: does this row have it (at as_of)?
  # Dates are compared as day counts. Before 2026-10-18 every column went
  # through as.Date(), which turned a 0/1 column into 1970-01-01/1970-01-02:
  # both non-missing, so every 0 counted as a condition (review code-04).
  as_of_days <- if (is.null(as_of)) NULL else as.numeric(as_of)
  if (!is.null(as_of_days) && !length(as_of_days) %in% c(1L, nrow(wide))) {
    stop("`as_of` must be one date, one date per row, or the name of a ",
         "date column. Got ", length(as_of_days), " dates for ", nrow(wide),
         " rows.", call. = FALSE)
  }
  has_one <- function(x) {
    if (inherits(x, "POSIXt")) x <- mb_posix_to_date(x)
    if (inherits(x, "Date")) {
      days <- as.numeric(x)
      if (is.null(as_of_days)) return(!is.na(days))
      before <- if (include_same_day) days <= as_of_days else days < as_of_days
      return(!is.na(days) & before)
    }
    # 0/1, TRUE/FALSE or counts. NA is absent, as a missing onset date is.
    if (is.logical(x)) return(!is.na(x) & x)
    !is.na(x) & x > 0
  }
  # vapply() drops the matrix dimension when wide has exactly one row, so
  # that case is reshaped back explicitly.
  has_condition <- vapply(wide[conditions], has_one, logical(nrow(wide)))
  has_condition <- matrix(has_condition, nrow = nrow(wide),
                          ncol = length(conditions),
                          dimnames = list(NULL, conditions))

  if (!is.null(as_of)) {
    # No date means "unknown", not "none": NA for the whole row, also for
    # people with no conditions, rather than a 0 that looks like a finding.
    no_date <- rep_len(is.na(as_of_days), nrow(wide))
    if (any(no_date)) {
      has_condition[no_date, ] <- NA
      if (verbose) {
        message(sum(no_date), " row(s) have no `as_of` date; their count ",
                "is NA.")
      }
    }
  }

  out <- wide
  if (indicators) {
    for (j in seq_along(conditions)) {
      out[[conditions[j]]] <- as.integer(has_condition[, j])
    }
  }
  out$n_conditions <- rowSums(has_condition)
  out$multimorbid  <- out$n_conditions >= 2L
  if (was_data_table) out <- data.table::as.data.table(out)
  out
}


#' Check that every condition column can be counted
#'
#' A date column counts when it holds an onset (before `as_of`, if given). A
#' 0/1, TRUE/FALSE or count column counts when it is above 0 or TRUE, but it
#' has no date, so it cannot be compared with `as_of`. Anything else (text,
#' factors) has no defined meaning and is refused by name.
#' @param wide The table, already a plain data frame.
#' @param conditions The condition column names.
#' @param as_of The parsed `as_of`, or NULL.
#' @keywords internal
mb_check_condition_column_types <- function(wide, conditions, as_of) {
  kind <- vapply(wide[conditions], function(x) {
    if (inherits(x, c("Date", "POSIXt"))) "date"
    else if (is.logical(x) || is.numeric(x)) "flag"
    else "other"
  }, character(1))
  if (any(kind == "other")) {
    bad <- conditions[kind == "other"]
    stop("Cannot count these columns: ", paste(bad, collapse = ", "),
         " (", paste(unique(vapply(wide[bad], function(x) class(x)[1],
                                   character(1))), collapse = ", "),
         "). A condition column must hold onset dates (from mb_to_wide()), ",
         "0/1, TRUE/FALSE or counts. Fix: convert the column, or leave it ",
         "out of `conditions`.", call. = FALSE)
  }
  if (!is.null(as_of) && any(kind == "flag")) {
    stop("`as_of` needs onset dates, but ",
         paste(conditions[kind == "flag"], collapse = ", "),
         " hold 0/1, TRUE/FALSE or counts, which have no date to compare ",
         "with it. Fix: count the onset dates from mb_to_wide() with `as_of`, ",
         "or count these columns without `as_of`.", call. = FALSE)
  }
  invisible(NULL)
}


#' Read `as_of` as dates, refusing numbers and guessed formats
#'
#' `from` and `to` already refuse a bare year through [mb_as_bound()];
#' `as_of` did not, so as_of = 2015 meant 1975-07-08 and every count
#' collapsed to 0 with no message (review code-05, 2026-10-18). A date-time
#' is taken in its own time zone, as everywhere else, not in UTC.
#' @param x The `as_of` value or column.
#' @param label Its name, for the message.
#' @keywords internal
mb_as_of_dates <- function(x, label = "as_of") {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(mb_posix_to_date(x))
  if (all(is.na(x))) return(as.Date(rep(NA_character_, length(x))))
  if (is.numeric(x)) {
    first <- x[!is.na(x)][1]
    stop("`", label, "` holds numbers, not dates. R reads a number as days ",
         "since 1970-01-01, so ", first, " would mean ",
         format(as.Date(first, origin = "1970-01-01")), ". Fix: write a ",
         "date, e.g. as_of = \"2015-01-01\" or as.Date(\"2015-01-01\").",
         call. = FALSE)
  }
  if (is.character(x) || is.factor(x)) return(mb_parse_date_text(x, label))
  stop("`", label, "` must hold dates, not ", class(x)[1], ".", call. = FALSE)
}


#' Stop when mb_count_conditions() is handed long output
#'
#' Long output has a `condition` column holding condition keys (text) and
#' date columns named onset_date, icd_date, rx_date, first_date, last_date.
#' Counted as if it were wide, those dates became "conditions" and each row
#' was counted as a person: one person with diabetes alone came out with
#' n_conditions 2 and multimorbid TRUE, with only a message to show for it.
#'
#' A text `condition` column alone is not proof of long input: a comorbidity
#' cohort can keep its index condition in a column of that name. It counts
#' only when the caller did not name the condition columns and the ids
#' repeat, which is what makes data long. (Before 2026-10-18 such a cohort
#' was refused even with `conditions =` given.)
#' @param wide What the caller passed.
#' @param conditions The caller's `conditions` argument.
#' @param id_col Person id column name.
#' @keywords internal
mb_stop_if_long <- function(wide, conditions, id_col = "pnr") {
  ids_repeat <- !id_col %in% names(wide) || anyDuplicated(wide[[id_col]]) > 0L
  has_key_column <- is.null(conditions) && "condition" %in% names(wide) &&
    (is.character(wide$condition) || is.factor(wide$condition)) &&
    ids_repeat
  long_dates <- c("onset_date", "icd_date", "rx_date", "first_date",
                  "last_date")
  long_date_cols <- if (is.null(conditions))
    intersect(names(wide), long_dates) else intersect(conditions, long_dates)

  if (has_key_column || length(long_date_cols)) {
    stop("This looks like long output (one row per person-condition",
         if (has_key_column) ", with a `condition` column",
         if (length(long_date_cols))
           paste0(", with ", paste(long_date_cols, collapse = ", ")),
         "), not one row per person. Counted as it is, its date columns ",
         "would be taken for conditions and every row for a person. ",
         "Fix: wide <- mb_to_wide(long); mb_count_conditions(wide).",
         call. = FALSE)
  }
  invisible(NULL)
}


#' Warn about auto-detected date columns that are not condition keys
#'
#' The usual one is a cohort's index_date when `as_of` is a literal date:
#' only an `as_of` given as a column name is skipped, so the index date is
#' counted as one more condition for everyone whose index date is before
#' `as_of`. The bundled code lists are the reference because they are the
#' only list this function can know about; with your own condition keys,
#' name the columns with `conditions =` and the warning goes away.
#' @param conditions The auto-detected column names.
#' @keywords internal
mb_warn_unknown_date_columns <- function(conditions) {
  # If the bundled lists cannot be read the check is skipped, not failed:
  # it is a warning about a likely mistake, not part of the count.
  known <- tryCatch(
    unique(mb_codelist_raw(mb_bundled_codelist_dir())$condition),
    error = function(e) NULL)
  if (is.null(known)) return(invisible(NULL))
  unknown <- setdiff(conditions, known)
  if (length(unknown)) {
    warning("Counting ", paste(unknown, collapse = ", "), " as condition(s), ",
            "but ", if (length(unknown) == 1L) "it is" else "they are",
            " not a condition key in the bundled code lists. A date column ",
            "such as an index or entry date is counted as one more ",
            "condition for every person who has a date in it. If ",
            if (length(unknown) == 1L) "it is not a condition" else
              "these are not conditions",
            ", fix: name the condition columns, e.g. ",
            "mb_count_conditions(x, conditions = setdiff(names(wide), \"pnr\")",
            ") with `wide` from mb_to_wide(). If ",
            if (length(unknown) == 1L) "it is" else "they are",
            " your own condition key(s), pass them in `conditions =` to ",
            "silence this.", call. = FALSE)
  }
  invisible(NULL)
}
