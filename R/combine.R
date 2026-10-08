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
#'   `NA` means the person never met that condition's criteria.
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

  stopifnot(is.data.frame(long))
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
#' @param include_same_day Also count a condition that started ON the `as_of`
#'   date. `FALSE` (default): only conditions that started before it, so a
#'   diagnosis made on the index date is not counted as already present.
#' @param conditions Names of the condition columns to count. `NULL`
#'   (default): every date column except `id_col` and the `as_of` column. The
#'   columns used are always printed, so an extra date column (an entry date,
#'   say) is easy to spot; name the columns here to rule that out.
#' @param indicators Replace each condition's onset date with 1 (present at
#'   `as_of`) or 0 (absent), for use as covariates. `FALSE` (default) keeps
#'   the dates.
#' @param verbose Print which columns were counted.
#' @return `wide` with `n_conditions` and `multimorbid` added.
#'
#' @section What this does not do:
#' Conditions are counted independently here. Cross-condition exclusions
#' (for example statins after IHD not counting towards dyslipidemia; rule
#' table in [mb_exclusion_rules()]) are an optional stage-2 pass via
#' [mb_apply_exclusions()] on `long` before [mb_to_wide()], not baked into
#' extract or this counter. There is still no diagnosis+prescription AND
#' logic here - that lives in [mb_merge_conditions()]. See
#' `ASSUMPTIONS_AND_LIMITATIONS.txt` section 7.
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
#' # The same date for everyone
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
#' @export
mb_count_conditions <- function(wide, id_col = "pnr", as_of = NULL,
                                include_same_day = FALSE, conditions = NULL,
                                indicators = FALSE, verbose = TRUE) {

  stopifnot(is.data.frame(wide))

  # as_of given as a column name: each row gets its own date, and that column
  # must not be mistaken for a condition below.
  as_of_col <- NULL
  if (is.character(as_of) && length(as_of) == 1L && as_of %in% names(wide)) {
    as_of_col <- as_of
    as_of     <- wide[[as_of_col]]
  }

  if (is.null(conditions)) {
    # Earlier versions counted EVERY column except the id. Joined onto a
    # cohort, that counted the index date (and sex, age, ...) as conditions,
    # silently adding one per extra column. Date columns only, and say which.
    skip <- c(id_col, as_of_col, "n_conditions", "multimorbid")
    is_date <- vapply(wide, function(x) inherits(x, "Date"), logical(1))
    conditions <- setdiff(names(wide)[is_date], skip)
    if (!length(conditions)) {
      stop("No condition columns found: mb_count_conditions() counts date ",
           "columns (onset dates from mb_to_wide()). If your table holds ",
           "counts or 0/1 values instead, name the columns with ",
           "`conditions =`.", call. = FALSE)
    }
    if (verbose) {
      message("Counting ", length(conditions), " condition column(s): ",
              paste(conditions, collapse = ", "))
    }
  } else {
    missing_cols <- setdiff(conditions, names(wide))
    if (length(missing_cols)) {
      stop("These condition columns are not in the table: ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
  }

  # as.matrix() on a data frame of Date columns silently formats them to
  # date STRINGS, not the numeric day count `as_of` is compared against below
  # - so every as_of comparison was a string against a number and effectively
  # always false. Converting column by column keeps the numeric day count
  # instead. vapply() drops the matrix dimension when wide has exactly one
  # row, so that case is reshaped back explicitly.
  onset_dates <- vapply(wide[, conditions, drop = FALSE],
                        function(x) as.numeric(as.Date(x)),
                        numeric(nrow(wide)))
  if (is.null(dim(onset_dates))) {
    onset_dates <- matrix(onset_dates, nrow = nrow(wide),
                          dimnames = list(NULL, conditions))
  }

  if (is.null(as_of)) {
    has_condition <- !is.na(onset_dates)
  } else {
    as_of <- as.numeric(as.Date(as_of))
    if (!length(as_of) %in% c(1L, nrow(wide))) {
      stop("`as_of` must be one date, one date per row, or the name of a ",
           "date column. Got ", length(as_of), " dates for ", nrow(wide),
           " rows.", call. = FALSE)
    }
    # A matrix compared with a vector of length nrow() lines up row by row,
    # which is what gives each row its own date.
    has_condition <- !is.na(onset_dates) &
      (if (include_same_day) onset_dates <= as_of else onset_dates < as_of)
    # No date means "unknown", not "none": NA for the whole row, also for
    # people with no conditions, rather than a 0 that looks like a finding.
    no_date <- rep_len(is.na(as_of), nrow(wide))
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
  out
}
