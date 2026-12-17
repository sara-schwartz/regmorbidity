# .............................................................................
# extract.R - deriving medication conditions from the dispensing register
#
# PURPOSE
#   Turn a code list plus LMDB into one row per person per condition, with the
#   date the person met the condition's prescription rule.
#
# INPUT   lmdb  - dispensing records, lazy (dbplyr or Arrow) or in memory
#         codes - a code list from mb_codelist()
# OUTPUT  one .rds per condition in `outdir`, plus a summary data frame
#
# WHY ONE CONDITION AT A TIME
#   A single pass matching every condition at once does not finish on the full
#   register. Each condition is written to disk the moment it is done, so an
#   interrupted run resumes instead of starting over, and a condition that fails
#   does not discard the others that already succeeded.
#
# WHY THE FILTER RUNS TWICE
#   The two-stage filter is Jie Zhang's, from dgt_medication.R, and it is the
#   part of this package that is known to run on DST:
#
#     lmdb |> filter(year >= 1997 & grepl('C01', atc2)) |> select(...) |> collect()
#     ... |> filter(grepl('C01DA', ATC))
#
#   Stage 1 is a cheap grepl on the 3-character level-2 column. It pushes down
#   into parquet/duckdb, so the register is narrowed before anything enters RAM.
#   Stage 2 applies the real codes to the full ATC column after collect().
#
#   Stage 1 on its own is not a definition and must never be used as one: atc2
#   holds 3 characters, so a 4-character code matches nothing there and returns
#   an empty result with no error. C01 is every cardiac drug; C01DA is nitrates.
#
# TWO DELIBERATE CHANGES TO dgt_medication.R
#   1. Patterns are anchored with "^", so a code can only match at the start of
#      an ATC code. This is Jie's own idiom - see the commented-out line 60,
#      ## atc_antihypertens <- "^C03|^C02CA|^G04CA|^C07|^C08|^C09"
#   2. Codes come from the code list rather than being written into each call,
#      so a condition is named in exactly one place. Both the duplicated
#      flag_users() bugs at lines 175 and 196 of that script were possible only
#      because the condition was named twice.
#
# SEE ALSO
#   ASSUMPTIONS_AND_LIMITATIONS.txt - what the rules mean and where they came
#   from. Cross-condition exclusions are not applied here: they are the
#   optional stage 2 in R/exclusions.R (rule table exclusion_rules.csv).
#
# CONTENTS
#   1. Constants
#   2. Flagging users of one medication
#   3. Extracting many conditions
#        3.1 Fail on setup mistakes before the loop
#        3.2 One condition at a time
#        3.3 Stage 1: cheap filter, pushed down into the query
#        3.4 Stage 2: the real codes, against the full ATC code
#        3.5 The prescription rule
#   4. Small helpers
# .............................................................................
# 1. Constants ----

# The defaults for prefilter_col and prefilter_len are written as literals in
# the signature rather than as named constants. A named constant would be
# invisible: it is not exported, so args(mb_extract_medication) and the help
# page would show a symbol the reader cannot resolve. For a default argument
# the value IS the documentation, and the reasoning lives in @param.
#
#   prefilter_col = "atc2" ATC level 2, exactly 3 characters (C09, A10, N06).
#   prefilter_len = 3      verify with mb_inspect_code_lengths() on a new extract.
#   from                   REQUIRED Date for LMDB medication extracts (error if
#                          NULL). Typical: from = as.Date("1997-01-01") for the
#                          mother-CPR artifact - see DECISIONS.md.
#   to = NULL              optional upper bound (NULL = no upper bound).
# 2. Flagging users of one medication ----

#' Flag people who meet a medication criterion
#'
#' Takes dispensing records already filtered to one condition and returns one
#' row per person who reached `min_prescriptions` dispensings, with the date of
#' the qualifying dispensing as `onset_date` - the 2nd, or the 4th for pain, not
#' the first.
#'
#' Replaces Jie Zhang's `flag_users()`, as defined in her `streamlineMM.R`
#' (two dispensings at most 365 days apart; `dgt_medication.R` calls it but
#' does not define it), and takes the same first two arguments, so
#' `flag_users(aht_filtered, ATC, min_prescriptions = 2)` still works
#' unchanged. With `window_days = 365` it applies her rule. It adds same-day
#' de-duplication, which comes from the Stata original.
#'
#' @param data Dispensing records for one condition, already collected.
#' @param code_col Column holding the ATC code. Bare name or string.
#' @param min_prescriptions Dispensings needed before the condition counts.
#' @param window_days They must fall within this many days of each other.
#'   `NA` = no window, i.e. any distance apart. That is not Jie Zhang's rule:
#'   her `flag_users()` has a 365-day window.
#' @param id_col,date_col Person id and dispensing date columns. Bare or string.
#' @param dedupe_same_day Count several packages picked up on one day as one
#'   dispensing. The Stata original does this
#'   (`bys pid eksd: keep if _n == 1`). Leaving it off lets a single pharmacy
#'   visit satisfy a two-prescription rule on its own.
#' @param keep_all Also return people who matched the codes but never reached
#'   `min_prescriptions` (`onset_date` is `NA`). Use it to count how many people
#'   the rule excluded.
#' @return One row per person: id, `onset_date`, `onset_code`,
#'   `n_records`, `first_date`, `last_date`.
#' @keywords internal
mb_flag_users <- function(data,
                       code_col          = atc,
                       min_prescriptions = 2L,
                       window_days       = NA,
                       id_col            = pnr,
                       date_col          = eksd,
                       dedupe_same_day   = TRUE,
                       keep_all          = FALSE) {

  # ensym() accepts both a bare column name and a string, so an explicit call
  # naming the actual column - e.g. flag_users(aht_filtered, ATC, ...) from
  # dgt_medication.R, whatever case that column happens to be - still works
  # unchanged; only the DEFAULT below is lowercase.
  code_col <- rlang::as_name(rlang::ensym(code_col))
  id_col   <- rlang::as_name(rlang::ensym(id_col))
  date_col <- rlang::as_name(rlang::ensym(date_col))

  mb_flag_users_impl(data, code_col, min_prescriptions, window_days,
                id_col, date_col, dedupe_same_day, keep_all)
}


#' The implementation behind [mb_flag_users()], taking column names as strings
#'
#' Separate because quasiquotation does not survive a plain function call: an
#' internal caller already holds the column names as strings, and passing them
#' through the `ensym()` path would capture the variable name rather than what
#' it contains. `mb_flag_users()` is the thin wrapper that does the capturing;
#' everything the function actually does happens here.
#' @keywords internal
mb_flag_users_impl <- function(data, code_col, min_prescriptions, window_days,
                          id_col, date_col, dedupe_same_day, keep_all) {

  for (nm in c(id_col, code_col, date_col)) {
    if (!nm %in% names(data)) {
      stop("Column '", nm, "' not found. Present: ",
           paste(names(data), collapse = ", "), call. = FALSE)
    }
  }

  # as.data.frame() first: on a data.table (fread() output, common on DST)
  # data[, cols] evaluates `cols` as an expression and returns the names
  # themselves, not the columns.
  dispensings <- data.table::as.data.table(
    as.data.frame(data)[, c(id_col, code_col, date_col), drop = FALSE])
  data.table::setnames(dispensings, c(id_col, code_col, date_col),
                       c("id", "code", "date"))

  dispensings$code <- toupper(trimws(as.character(dispensings$code)))
  dispensings$date <- mb_as_date(dispensings$date, date_col)

  # A row with no date cannot take part in a window, and a row with no id cannot
  # be attributed to anyone. Dropping them here keeps them out of the counts.
  dispensings <- dispensings[!is.na(dispensings$id) &
                             !is.na(dispensings$date) &
                             nzchar(dispensings$code), ]

  # Sorted by code within a day, with or without de-duplication, because
  # whichever same-day row comes first is the one that gives onset_code.
  # Unsorted, that is whatever order the backend returned, so onset_code
  # could differ between two runs of the same query. The batch query breaks
  # ties the same way (date, then code). Before 2026-10-18 this sort ran only
  # with dedupe_same_day = TRUE, and with FALSE the two paths could report
  # different onset codes for one same-day tie (review code-09).
  data.table::setorderv(dispensings, c("id", "date", "code"))
  if (dedupe_same_day) {
    # De-duplication is per person-DATE, not per drug: two different
    # antihypertensives collected on one visit are one dispensing, which is what
    # stops a single pharmacy visit satisfying a two-prescription rule. Same as
    # the Stata (bys pid eksd: keep if _n == 1).
    dispensings <- unique(dispensings, by = c("id", "date"))
  }

  users <- mb_onset(dispensings,
                    min_prescriptions = min_prescriptions,
                    window_days       = window_days,
                    keep_all          = keep_all)

  data.table::setnames(users, "id", id_col)
  as.data.frame(users, stringsAsFactors = FALSE)
}


#' Onset date under the "n dispensings within a window" rule
#'
#' Onset is the date of the n-th dispensing in the first run of n that falls
#' inside `window_days`. With `n = 1` this is the first dispensing; with
#' `window_days = NA` the n dispensings may be any distance apart.
#'
#' This reproduces the Stata original, written differently.
#' `multsygdom_udtrak.do` lines 141-148 give every dispensing 365.25 days of
#' coverage (`expand 2` / `+365.25`) and require at least two coverages to
#' overlap (`k < -1`), four for pain (`k < -1 - 2*("l_pain")`). Two intervals of
#' equal length overlap exactly when their start dates are less than that length
#' apart, so "2 whose intervals overlap" and "2 within 365 days" are the same
#' rule.
#' @keywords internal
mb_onset <- function(dt, min_prescriptions, window_days, keep_all = FALSE) {

  n <- as.integer(min_prescriptions)
  if (is.na(n) || n < 1L) n <- 1L

  data.table::setorderv(dt, c("id", "date"))

  if (n > 1L) {
    # Sorted by (id, date), so the n-th dispensing of a run ending at row i has
    # its first at row i-n+1. Comparing the two dates is the whole rule.
    lag_date <- data.table::shift(dt$date, n - 1L, type = "lag")
    lag_id   <- data.table::shift(dt$id,   n - 1L, type = "lag")

    # Without the id check, the lag would reach back into the previous person's
    # rows and credit them to this one.
    same_person <- !is.na(lag_id) & lag_id == dt$id
    gap_days    <- as.numeric(dt$date - lag_date)

    qualifies <- same_person & !is.na(gap_days) &
                 (is.na(window_days) | gap_days <= as.numeric(window_days))
  } else {
    qualifies <- rep(TRUE, nrow(dt))
  }
  dt$mb_ok <- qualifies

  # Counted over every matching dispensing, not only the qualifying ones, so
  # n_records answers "how much of this drug did they collect" rather than
  # "how many rows passed the rule".
  counts <- dt[, list(n_records = .N,
                      first_date      = date[1L],
                      last_date       = date[.N]), by = "id"]

  qualifying <- dt[dt$mb_ok, ]
  if (nrow(qualifying)) {
    # Rows are already in date order, so the first qualifying row per person is
    # the earliest date the rule was met.
    onset <- qualifying[, list(onset_date = date[1L],
                               onset_code = code[1L]), by = "id"]
    users <- merge(counts, onset, by = "id", all.x = TRUE)
  } else {
    users <- counts
    users$onset_date <- as.Date(NA)
    users$onset_code <- NA_character_
  }

  if (!keep_all) users <- users[!is.na(users$onset_date), ]

  users[, c("id", "onset_date", "onset_code", "n_records",
            "first_date", "last_date")]
}
# 3. Extracting many conditions ----

#' Extract medication-based conditions from a dispensing register
#'
#' Runs one condition at a time and writes each result to its own `.rds` as soon
#' as it is done, so a run that is interrupted picks up where it stopped.
#'
#' @param lmdb The dispensing register. A lazy dbplyr table (DuckDB on DST),
#'   an Arrow dataset, or a plain data frame. Input from
#'   `duckplyr::read_parquet_duckdb()` is not supported. Needs a person id, a
#'   full ATC code and a date column.
#' @param conditions Conditions to extract. `NULL` = every ATC condition in
#'   `codes`. This only picks conditions out of `codes`; it does not change
#'   their definitions. Codes shared between conditions (the `overlap`
#'   column) are settled when `codes` is made; every bundled overlap row is
#'   an ICD-10 code, so see [mb_extract_diagnosis()] for what that means in
#'   practice.
#' @param codes A code list; see [mb_codelist()].
#' @param outdir Directory for one `.rds` per condition. `NULL` = return the
#'   results as a named list instead of writing anything. Use a separate
#'   `outdir` for the diagnosis half: both halves name their files
#'   `<condition>.rds`. A run stops with an error if `outdir` already holds
#'   diagnosis results. Sequential and batch medication output may share a
#'   folder.
#' @param resume Skip conditions whose `.rds` is already in `outdir`.
#' @param id_col,code_col,date_col Column names. `code_col` must hold the
#'   *full* ATC code, not a truncated level, in upper case and without spaces,
#'   as LMDB stores it: the first, pushed-down filter matches the column as it
#'   is. `date_col` should be a `Date`. A date-time column in a local data
#'   frame is converted to the date in its own time zone. A date-time column
#'   in a database or Arrow table stops the run, because its time zone cannot
#'   be known there and a wrong guess moves records by a day: convert it
#'   yourself first. On DuckDB use
#'   `dplyr::sql("CAST(CAST(eksd AS TIMESTAMP) AS DATE)")`, not `as.Date()`,
#'   which returns `NA` on every row for a column stored with a time zone
#'   (the run then stops, because every date is missing). On Arrow,
#'   `as.Date()` works but converts in UTC. Check a few rows either way.
#' @param prefilter_col Short ATC level column for the pushed-down first stage,
#'   or `NULL` to filter on `code_col` directly.
#' @param prefilter_len Characters held by `prefilter_col`. Check with
#'   [mb_inspect_code_lengths()] before trusting it.
#' @param from Inclusive lower date bound on `date_col`. **Required**: a
#'   `Date` such as `as.Date("1997-01-01")`, or a `"YYYY-MM-DD"` string. A bare
#'   year (`1997` or `"1997"`) is refused, because R would read the number
#'   1997 as a day count from 1970. Applied early, before the code filter and
#'   the prescription rule, so a dispensing outside the window cannot anchor a
#'   qualifying pair. For LMDB pass `from = as.Date("1997-01-01")`: until 1996
#'   children's prescriptions were often recorded under the mother's CPR
#'   number (see the README and the vignette section "Medication rules in
#'   brief").
#' @param to Inclusive upper date bound on `date_col`, in the same forms as
#'   `from`, or `NULL` (default) for no upper bound.
#' @param dedupe_same_day,keep_all_users Passed to [mb_flag_users()].
#' @param keep_events Also write `<condition>_all_events.rds`, the matched
#'   records before the prescription rule is applied - the equivalent of the
#'   `*_filtered.rds` files in `dgt_medication.R`. Large.
#' @param ids Restrict to these person ids before anything else runs, via a
#'   join rather than a literal list - see [mb_restrict_ids()]. `NULL`
#'   (default) keeps everyone. Use this when the run is for a defined study
#'   cohort rather than the whole register; it is a second, independent lever
#'   on memory use alongside `prefilter_col`.
#' @param verbose Print progress.
#' @return With `outdir`: a summary data frame, invisibly. Without: a named list
#'   of per-condition data frames, with the summary attached as an attribute.
#'   **Always check `summary$status`** - a batch that finished may still contain
#'   errors.
#'
#'   In the summary, `n_persons` counts the people who met the rule, and
#'   `n_persons_any` everyone with at least one matching dispensing, so the
#'   gap between them is what the rule excluded. `n_rows` is the sum of
#'   `n_records` over those `n_persons_any` people: matching dispensings with
#'   a person id and a date, after exclude codes, counted once per person and
#'   day when `dedupe_same_day = TRUE`. All four extractors count it this way,
#'   so their summaries can be compared.
#' @examples
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' codes <- mb_codelist(conditions = "diabetes")
#'
#' # One condition at a time; same result as mb_extract_medication_batch()
#' rx <- mb_extract_medication(lmdb, codes = codes, prefilter_col = NULL,
#'                             from = as.Date("1997-01-01"), verbose = FALSE)
#' rx$diabetes
#' @export
mb_extract_medication <- function(lmdb,
                               conditions       = NULL,
                               codes            = mb_codelist(),
                               outdir           = NULL,
                               resume           = TRUE,
                               id_col           = "pnr",
                               code_col         = "atc",
                               date_col         = "eksd",
                               prefilter_col    = "atc2",
                               prefilter_len    = 3L,
                               from             = NULL,
                               to               = NULL,
                               dedupe_same_day  = TRUE,
                               keep_all_users   = FALSE,
                               keep_events = FALSE,
                               ids              = NULL,
                               verbose          = TRUE) {

  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.", call. = FALSE)
  }
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.", call. = FALSE)
  }

  # A data frame is a finished code list (overlaps already settled by the
  # mb_codelist() call that made it), so it is not resolved a second time.
  codes_in <- codes
  codes <- mb_codelist(codes, vocab = "ATC",
                       resolve_overlaps = !is.data.frame(codes), validate = TRUE)

  if (is.null(conditions)) {
    conditions <- unique(codes$condition)
  } else {
    mb_stop_unknown_conditions(conditions, codes, codes_in, "ATC")
  }
  ## 3.1 Fail on setup mistakes before the loop ----
  # A wrong column name would fail identically for every condition. Catching it
  # here turns one warning per condition into one message naming the columns that do
  # exist. Only a message improvement: the run fails either way.
  #
  # Skipped when the backend will not report its columns, so a backend this does
  # not understand can never block a run that would have worked.
  available_cols <- mb_cols(lmdb)
  if (!is.null(available_cols)) {
    for (nm in c(id_col, code_col, date_col)) {
      if (!nm %in% available_cols) {
        stop("Column '", nm, "' is not in the data. Present: ",
             paste(utils::head(available_cols, 30), collapse = ", "),
             call. = FALSE)
      }
    }
  }

  from <- mb_require_lmdb_from(from)
  to   <- mb_as_bound(to, "to")
  mb_check_window(from, to)
  lmdb <- mb_prepare_date_col(lmdb, date_col)
  mb_check_ids(lmdb, id_col, ids)

  if (!is.null(outdir) && !dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }

  # A missing prefilter column is not an error: matching the full code column
  # directly gives the same answer, only slower.
  if (!is.null(prefilter_col) && !mb_has_col(lmdb, prefilter_col)) {
    if (verbose) {
      message("Column '", prefilter_col, "' not found - matching on '",
              code_col, "' directly.")
    }
    prefilter_col <- NULL
  }
  ## 3.2 One condition at a time ----
  run <- mb_run_conditions(
    conditions = conditions,
    outdir     = outdir,
    resume     = resume,
    verbose    = verbose,
    unit       = "dispensings",
    source     = "medication",
    worker     = function(condition) {
      mb_extract_one(
        lmdb = lmdb, condition = condition, codes = codes,
        id_col = id_col, code_col = code_col, date_col = date_col,
        prefilter_col = prefilter_col, prefilter_len = prefilter_len,
        from = from, to = to,
        dedupe_same_day = dedupe_same_day, keep_all_users = keep_all_users,
        keep_events = keep_events, ids = ids
      )
    }
  )

  mb_finish_run(run, outdir, verbose)
}


#' Extract one condition: two-stage filter, then the prescription rule
#' @keywords internal
mb_extract_one <- function(lmdb, condition, codes,
                           id_col, code_col, date_col,
                           prefilter_col, prefilter_len,
                           from, to,
                           dedupe_same_day, keep_all_users,
                           keep_events = FALSE, ids = NULL) {

  rules         <- codes[codes$condition == condition, , drop = FALSE]
  include_codes <- unique(rules$code[!rules$exclude])
  exclude_codes <- unique(rules$code[rules$exclude])

  if (!length(include_codes)) {
    stop("no include codes for condition '", condition, "'", call. = FALSE)
  }

  # Validated as constant within a condition by mb_validate_codelist(), so the
  # first value is the value.
  min_prescriptions <- unique(rules$min_prescriptions)[1]
  window_days       <- unique(rules$window_days)[1]
  ## 3.3 Stage 1: cheap filter, pushed down into the query ----
  # Only usable when every code is at least as long as the short column: a
  # 2-character code cannot be expressed as a set of 3-character prefixes.
  use_prefilter <- !is.null(prefilter_col) &&
                   all(nchar(include_codes) >= prefilter_len)

  query <- mb_restrict_ids(lmdb, id_col, ids)
  query <- mb_restrict_dates(query, date_col, from, to)

  if (use_prefilter) {
    stage1_pattern <- mb_pattern(substr(include_codes, 1L, prefilter_len))
    query <- dplyr::filter(query, grepl(!!stage1_pattern,
                                        .data[[prefilter_col]]))
  } else {
    stage1_pattern <- mb_pattern(include_codes)
    query <- dplyr::filter(query, grepl(!!stage1_pattern, .data[[code_col]]))
  }

  # Only three columns are collected. Everything else stays in the file.
  query <- dplyr::select(query, dplyr::all_of(c(id_col, code_col, date_col)))
  dispensings <- dplyr::collect(query)
  # A local data.table input stays a data.table through dplyr, and its `[`
  # reads the column-name vectors below as expressions, not as columns.
  if (inherits(dispensings, "data.table")) {
    dispensings <- as.data.frame(dispensings)
  }

  stage2_pattern <- mb_pattern(include_codes)

  if (!nrow(dispensings)) {
    return(mb_null_result(id_col, condition, length(include_codes),
                          stage2_pattern, min_prescriptions, window_days))
  }
  ## 3.4 Stage 2: the real codes, against the full ATC code ----
  full_codes <- toupper(trimws(as.character(dispensings[[code_col]])))
  dispensings <- dispensings[grepl(stage2_pattern, full_codes), , drop = FALSE]

  if (length(exclude_codes)) {
    full_codes <- toupper(trimws(as.character(dispensings[[code_col]])))
    dispensings <- dispensings[!grepl(mb_pattern(exclude_codes), full_codes), ,
                               drop = FALSE]
  }

  if (!nrow(dispensings)) {
    return(mb_null_result(id_col, condition, length(include_codes),
                          stage2_pattern, min_prescriptions, window_days))
  }
  ## 3.5 The prescription rule ----
  # keep_all = TRUE here, whatever the user asked for, so that everyone who
  # matched is still in the table when the summary counts are taken. The
  # people who did not meet the rule are dropped just below.
  users <- mb_flag_users_impl(dispensings,
                         code_col          = code_col,
                         min_prescriptions = min_prescriptions,
                         window_days       = window_days,
                         id_col            = id_col,
                         date_col          = date_col,
                         dedupe_same_day   = dedupe_same_day,
                         keep_all          = TRUE)

  # The summary counts, defined the same way in all four extractors so their
  # summaries can be compared: n_persons_any is everyone with a matching
  # record (with an id and a date), and n_rows is the sum of their n_records,
  # i.e. the records after same-day de-duplication when that is on.
  n_persons_any <- nrow(users)
  n_rows        <- sum(users$n_records)

  if (!keep_all_users) {
    users <- users[!is.na(users$onset_date), , drop = FALSE]
  }

  # rep(), not a plain scalar: when people matched the codes but nobody met
  # the rule, users has 0 rows, and assigning one value to a 0-row data frame
  # is an error ("replacement has 1 row, data has 0"). That used to fail the
  # whole condition on a small cohort or a narrow from/to window.
  users$condition <- rep(condition, nrow(users))
  users$source    <- rep("medication", nrow(users))
  users <- users[, c(id_col, "condition", "source", "onset_date", "onset_code",
                     "n_records", "first_date", "last_date")]
  rownames(users) <- NULL

  list(data              = users,
       extra             = list("_all_events" =
                                 if (keep_events) dispensings else NULL),
       n_codes           = length(include_codes),
       pattern           = stage2_pattern,
       n_rows            = n_rows,
       # The gap between n_persons_any and n_persons is what the rule excluded.
       n_persons_any     = n_persons_any,
       n_persons         = sum(!is.na(users$onset_date)),
       min_prescriptions = min_prescriptions,
       window_days       = window_days)
}
# 4. Small helpers ----

#' Anchored alternation, e.g. c("N02A","N02BE") -> "^(N02A|N02BE)"
#'
#' Anchored because an unanchored pattern also matches in the middle of a code.
#' One alternation rather than a loop because it is a single pass in the
#' database engine.
#' @keywords internal
mb_pattern <- function(codes) {
  codes <- unique(codes[!is.na(codes) & nzchar(codes)])
  paste0("^(", paste(codes, collapse = "|"), ")")
}


#' Restrict a query to a set of person ids, before anything else runs
#'
#' semi_join() rather than filter(id_col %in% ids): a large `ids` vector
#' passed as a literal IN-list can translate badly or not at all on some lazy
#' backends, where a JOIN against a copied-in table is the documented,
#' reliable way to filter by a large local vector. copy = TRUE lets this work
#' whether `query` is local or remote - dplyr copies `ids` across only when it
#' needs to, and does nothing extra for a plain data frame.
#'
#' Filtering by a known cohort BEFORE the code filter, rather than after, is
#' the pattern used by other DST projects reading the same registers: it is a
#' second, independent lever on the RAM problem, unrelated to whether a rule's
#' window function pushes down.
#' @keywords internal
mb_restrict_ids <- function(query, id_col, ids) {
  if (is.null(ids)) return(query)
  id_tbl <- data.frame(unique(ids), stringsAsFactors = FALSE)
  names(id_tbl) <- id_col
  dplyr::semi_join(query, id_tbl, by = id_col, copy = TRUE)
}


#' Check `ids` once, before any condition runs
#'
#' An empty `ids` keeps no one, and the run used to finish "done" with 0
#' persons and no word. An id type that differs from the register's
#' (numeric pnr, text ids) made every condition fail separately with dplyr's
#' join error. Both are caught here, once. A lazy table's column type is read
#' from a zero-row query; if the backend cannot answer, the type check is
#' skipped rather than blocking the run.
#' @param x The register, local or lazy.
#' @param id_col Person id column name.
#' @param ids What the caller passed as `ids`.
#' @keywords internal
mb_check_ids <- function(x, id_col, ids) {
  if (is.null(ids)) return(invisible(NULL))
  if (!length(ids)) {
    stop("`ids` is empty, so no one would be extracted and every condition ",
         "would report 0 persons. Fix: pass the cohort's ids, or ids = NULL ",
         "to keep everyone.", call. = FALSE)
  }
  is_local <- is.data.frame(x) && !inherits(x, "tbl_lazy")
  col <- if (is_local) x[[id_col]] else tryCatch(
    dplyr::collect(utils::head(dplyr::select(x, dplyr::all_of(id_col)),
                               0L))[[id_col]],
    error = function(e) NULL)
  if (is.null(col)) return(invisible(NULL))
  kind <- function(v) if (is.numeric(v)) "numeric" else
    if (is.character(v) || is.factor(v)) "text" else class(v)[1]
  # Only the one mismatch dplyr refuses is stopped here. Other types (an
  # integer64 id from a database, say) are left to the join itself.
  known <- c("numeric", "text")
  if (kind(col) %in% known && kind(ids) %in% known &&
      !identical(kind(col), kind(ids))) {
    stop("`ids` is ", kind(ids), " but column '", id_col, "' is ", kind(col),
         ", so the two cannot be matched. Fix: convert `ids` to the ",
         "column's type, e.g. ids = as.", if (kind(col) == "numeric")
           "numeric" else "character", "(ids).", call. = FALSE)
  }
  invisible(NULL)
}


#' Restrict a query to an inclusive date window on date_col
#'
#' Applied early - before the code filter and before any window-function
#' prescription rule - so a dispensing outside the window cannot act as the
#' earlier half of a qualifying pair whose later half falls inside it (the
#' "bipolar anomaly" seen on DST in 2026). Inclusive: date >= from and
#' date <= to when each bound is non-NULL. NULL means no bound (entire
#' register).
#'
#' `date_col` must already hold dates, not date-times: comparing a date-time
#' with a Date compares seconds with days. The extractors make sure of that
#' with [mb_prepare_date_col()] before any query is built.
#' @keywords internal
mb_restrict_dates <- function(query, date_col, from = NULL, to = NULL) {
  if (!is.null(from)) {
    query <- dplyr::filter(query, .data[[date_col]] >= !!from)
  }
  if (!is.null(to)) {
    query <- dplyr::filter(query, .data[[date_col]] <= !!to)
  }
  query
}


#' Coerce a from/to argument to a length-1 Date, or leave NULL alone
#'
#' Accepts only a Date, a date-time, or a "YYYY-MM-DD" string. A number is
#' refused rather than converted: as.Date(1997) is 1975-06-21 (1997 days after
#' 1970-01-01), so a user writing from = 1997 out of habit from the old
#' year >= 1997 filter would silently get a 1975 bound and lose the mother-CPR
#' protection that `from` exists to give.
#' @keywords internal
mb_as_bound <- function(x, label = "date") {
  if (is.null(x)) return(NULL)

  example <- paste0(label, " = as.Date(\"1997-01-01\")")
  if (length(x) != 1L) {
    stop("`", label, "` must be a single date, e.g. ", example,
         ", or NULL.", call. = FALSE)
  }

  if (inherits(x, "Date")) {
    out <- x
  } else if (inherits(x, "POSIXt")) {
    out <- mb_posix_to_date(x)
  } else if (is.numeric(x)) {
    stop("`", label, "` must be a date, e.g. ", example, ", not the number ",
         x, ".\nR reads a number as days since 1970-01-01, so ", x,
         " would mean ", format(as.Date(x, origin = "1970-01-01")),
         " and silently move the window.", call. = FALSE)
  } else if (is.character(x) && grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", x)) {
    # With an explicit format, as.Date() returns NA for an impossible date
    # such as "1997-02-30", which the is.na() check below reports. The
    # tryCatch is defensive only, in case a platform or locale throws
    # instead; the user then sees the same message.
    out <- tryCatch(as.Date(x, format = "%Y-%m-%d"),
                    error = function(e) as.Date(NA))
  } else {
    stop("`", label, "` = ", deparse(x), " is not a date. Write the full ",
         "date, e.g. ", example, ".", call. = FALSE)
  }

  if (is.na(out)) {
    stop("`", label, "` = ", deparse(x), " is not a valid date. Write the ",
         "full date, e.g. ", example, ".", call. = FALSE)
  }
  out
}


#' Stop when `from` is later than `to`
#'
#' A reversed window selects no records, and the run would finish as "done"
#' with 0 persons: an empty result that reads as a finding. Both bounds must
#' already have been through [mb_as_bound()].
#' @keywords internal
mb_check_window <- function(from, to) {
  if (!is.null(from) && !is.null(to) && from > to) {
    stop("`from` (", format(from), ") is later than `to` (", format(to),
         "), so no record can fall inside the window. Swap them.",
         call. = FALSE)
  }
  invisible(NULL)
}


#' The calendar date of a date-time, in the date-time's own time zone
#'
#' as.Date() on a date-time defaults to UTC, so a Copenhagen midnight
#' (2015-06-01 00:00 CEST) becomes 2015-05-31: every onset would move back a
#' day. Using the time zone stored on the value gives the date the user sees
#' when printing it. A value with no stored time zone is shown in the
#' session's local time, and "" asks as.Date() for exactly that.
#' @keywords internal
mb_posix_to_date <- function(x) {
  tz <- attr(x, "tzone")
  if (is.null(tz) || !length(tz)) tz <- ""
  as.Date(x, tz = tz[1L])
}


#' Make sure the date column holds dates before any query is built
#'
#' A local data frame: a date-time column is converted to dates with
#' [mb_posix_to_date()]. Without this, from/to compare seconds with days, so
#' `to` drops every row and `from` keeps every row. A text column is read with
#' [mb_parse_date_text()], which accepts only YYYY-MM-DD and stops on
#' anything else rather than guessing the format.
#'
#' A database or Arrow table: a date-time column stops the run with a message
#' naming the fix. Converting it here would have to guess a time zone. On
#' Arrow, `as.Date()` converts in UTC, which moves a Copenhagen midnight to
#' the previous day. On DuckDB without the ICU extension (likely on an
#' offline server), `as.Date()` on a TIMESTAMP WITH TIME ZONE is translated to
#' `TRY_CAST(... AS DATE)`, which cannot convert that type and returns NA for
#' every row, with no error. The user, who knows where the column came from,
#' is the one who can convert it safely. DST registers store these columns as
#' dates, so this only arises with a hand-built table.
#'
#' The type of a lazy column is read from a zero-row query, which the
#' database answers without reading the data. If even that fails, the check
#' is skipped rather than blocking a backend this does not understand.
#'
#' A lazy table whose date column is missing on every row also stops. A
#' failed date conversion (the TRY_CAST above) gives exactly that, and the
#' date window would then drop every row, so the run would finish as "done"
#' with 0 persons. The check asks for one row with a date (LIMIT 1), which
#' costs almost nothing.
#' @keywords internal
mb_prepare_date_col <- function(x, date_col) {
  is_local <- is.data.frame(x) && !inherits(x, "tbl_lazy")

  if (is_local) {
    if (inherits(x[[date_col]], "POSIXt")) {
      x[[date_col]] <- mb_posix_to_date(x[[date_col]])
    } else if (is.character(x[[date_col]]) || is.factor(x[[date_col]])) {
      # Left as text, the date window compares it with as.Date()'s guessed
      # formats: '01/02/2010' became the year 1, every row fell before
      # `from`, and the run finished "done" with 0 persons (review code-07).
      x[[date_col]] <- mb_parse_date_text(x[[date_col]], date_col)
    }
    return(x)
  }

  probe <- tryCatch(
    dplyr::collect(utils::head(
      dplyr::select(x, dplyr::all_of(date_col)), 0L)),
    error = function(e) NULL)

  if (!is.null(probe) && inherits(probe[[date_col]], "POSIXt")) {
    stop("Column '", date_col, "' holds date-times, not dates.\n",
         "On a database or Arrow table the package cannot tell which time ",
         "zone they are in, and converting in the wrong one moves records ",
         "to the day before or after.\n",
         "Fix: convert the column to dates yourself, then check a few rows ",
         "against the source. On DuckDB:\n",
         "  x <- dplyr::mutate(x, ", date_col, " = dplyr::sql(\"CAST(CAST(",
         date_col, " AS TIMESTAMP) AS DATE)\"))\n",
         "Not as.Date() on DuckDB: for a column stored with a time zone it ",
         "returns NA on every row, with no error. On an Arrow dataset:\n",
         "  x <- dplyr::mutate(x, ", date_col, " = as.Date(", date_col, "))",
         call. = FALSE)
  }

  # One row with a date, and one row at all. NULL when the backend cannot
  # answer, and then the check is skipped, as above.
  one_row <- function(q) {
    tryCatch(nrow(dplyr::collect(utils::head(
      dplyr::select(q, dplyr::all_of(date_col)), 1L))),
      error = function(e) NULL)
  }
  n_dated <- one_row(dplyr::filter(x, !is.na(.data[[date_col]])))
  if (identical(n_dated, 0L) && identical(one_row(x), 1L)) {
    stop("Every value of column '", date_col, "' is missing.\n",
         "A failed date conversion gives exactly this: on DuckDB, as.Date() ",
         "on a date-time stored with a time zone returns NA for every row, ",
         "with no error. Every record would then be dropped and the run ",
         "would report 0 persons.\n",
         "Fix: convert with CAST instead and check a few rows, e.g.\n",
         "  x <- dplyr::mutate(x, ", date_col, " = dplyr::sql(\"CAST(CAST(",
         date_col, " AS TIMESTAMP) AS DATE)\"))",
         call. = FALSE)
  }
  x
}


#' Coerce a dispensing date, refusing rather than guessing
#'
#' A column that parses to all-NA would otherwise produce zero qualifying users
#' and look like a real, empty finding. A date-time is converted in its own
#' time zone, not UTC; see [mb_posix_to_date()].
#' @keywords internal
mb_as_date <- function(v, label = "date") {
  if (inherits(v, "Date")) return(v)
  if (inherits(v, "POSIXt")) return(mb_posix_to_date(v))
  if (is.character(v) || is.factor(v)) return(mb_parse_date_text(v, label))
  out <- suppressWarnings(as.Date(v))
  if (all(is.na(out)) && length(v)) {
    stop("Could not read column '", label, "' as a Date. Convert it before ",
         "extracting.", call. = FALSE)
  }
  out
}


#' Stop when an extractor is asked for a condition it cannot extract
#'
#' The extractor has already kept only its own vocabulary's rows, so a
#' condition defined by the other register alone (cancer has no ATC rows) used
#' to be reported as "Not in the code list", although it is there. The full
#' list is read again, on this error path only, to tell the two apart.
#' @param conditions The keys asked for.
#' @param codes The code list after the vocabulary filter.
#' @param codes_in What the caller passed as `codes`.
#' @param vocab `"ATC"` or `"ICD10"`.
#' @keywords internal
mb_stop_unknown_conditions <- function(conditions, codes, codes_in, vocab) {
  unknown <- setdiff(conditions, unique(codes$condition))
  if (!length(unknown)) return(invisible(NULL))
  all_keys <- tryCatch(
    suppressWarnings(unique(as.character(mb_codelist_raw(codes_in)$condition))),
    error = function(e) character(0))
  other_vocab <- intersect(unknown, all_keys)
  not_there <- setdiff(unknown, all_keys)
  other_fn <- if (vocab == "ATC") "mb_extract_diagnosis()" else
    "mb_extract_medication()"
  stop(
    if (length(other_vocab)) paste0(
      "No ", if (vocab == "ATC") "ATC" else "ICD-10", " rows for: ",
      paste(other_vocab, collapse = ", "), ". ",
      if (length(other_vocab) == 1L) "It is" else "They are",
      " in the code list, but defined by the other register only. Fix: ",
      "extract ", if (length(other_vocab) == 1L) "it" else "them", " with ",
      other_fn, ", or leave ",
      if (length(other_vocab) == 1L) "it" else "them", " out of `conditions`.",
      if (length(not_there)) "\n"),
    if (length(not_there)) paste0(
      "Not in the code list: ", paste(not_there, collapse = ", "), "."),
    "\nAvailable here: ", paste(sort(unique(codes$condition)), collapse = ", "),
    call. = FALSE)
}


#' Read text dates written YYYY-MM-DD, refusing anything else
#'
#' as.Date() on text tries "%Y-%m-%d" and then "%Y/%m/%d" and keeps the first
#' that fits, so a day-first Danish date such as '01/02/2010' is read as
#' 0001-02-20, with no warning. A compact '20100101' fails deep inside a
#' query with R's own charToDate() error. Both are refused here, by column
#' name and with examples, instead of guessed. Blank and NA stay NA.
#' @param x A character or factor vector.
#' @param label The column or argument name, for the message.
#' @keywords internal
mb_parse_date_text <- function(x, label = "date") {
  txt <- trimws(as.character(x))
  blank <- is.na(txt) | !nzchar(txt)
  iso <- !blank & grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", txt)
  out <- as.Date(rep(NA_character_, length(txt)))
  # An explicit format: an impossible date such as 2010-02-30 becomes NA
  # and is reported below, not rolled over or guessed.
  out[iso] <- as.Date(txt[iso], format = "%Y-%m-%d")
  bad <- !blank & is.na(out)
  if (any(bad)) {
    examples <- utils::head(unique(txt[bad]), 3L)
    stop("'", label, "' holds text that is not a date written YYYY-MM-DD: ",
         sum(bad), " value(s), e.g. ",
         paste0("'", examples, "'", collapse = ", "), ".\n",
         "R would guess the format, and it reads a day-first date such as ",
         "01/02/2010 as the year 1, so those rows would silently fall ",
         "outside the date window.\n",
         "Fix: convert the column yourself with the format it is written in, ",
         "e.g. x$", label, " <- as.Date(x$", label, ", format = \"%d/%m/%Y\") ",
         "or format = \"%Y%m%d\", and check a few rows.", call. = FALSE)
  }
  out
}


#' Column names of a data frame or lazy table, or NULL if they cannot be read
#'
#' NULL means "unknown", not "none" - callers must not treat it as an empty set,
#' or an unfamiliar backend would look like a table with no columns.
#' @keywords internal
mb_cols <- function(x) {
  nms <- try(colnames(x), silent = TRUE)
  if (inherits(nms, "try-error") || is.null(nms)) {
    nms <- try(names(x), silent = TRUE)
  }
  if (inherits(nms, "try-error") || is.null(nms) || !length(nms)) return(NULL)
  as.character(nms)
}


#' @keywords internal
mb_has_col <- function(x, col) {
  if (is.null(col)) return(FALSE)
  nms <- mb_cols(x)
  !is.null(nms) && col %in% nms
}


#' The empty result, shaped exactly like a real one
#'
#' Returned when a condition matches nothing, so downstream rbind() and column
#' selection behave the same whether or not anyone had the condition. Columns
#' match the non-empty onset schema (including `source`), same as
#' [mb_null_result_batch()].
#' @keywords internal
mb_null_result <- function(id_col, condition, n_codes, pattern,
                           min_prescriptions, window_days) {
  out <- data.frame(
    id         = character(0),
    condition  = character(0),
    source     = character(0),
    onset_date = as.Date(character(0)),
    onset_code = character(0),
    n_records  = integer(0),
    first_date = as.Date(character(0)),
    last_date  = as.Date(character(0)),
    stringsAsFactors = FALSE
  )
  names(out)[1] <- id_col

  list(data = out, extra = list(), n_codes = n_codes, pattern = pattern,
       n_rows = 0L, n_persons_any = 0L, n_persons = 0L,
       min_prescriptions = min_prescriptions, window_days = window_days)
}


#' Require a non-NULL `from` Date for LMDB medication extracts
#'
#' Soft NULL-with-message was removed (Sara 2026-09-28): callers must pass
#' an explicit study start. `to` stays optional via [mb_as_bound()].
#' @keywords internal
mb_require_lmdb_from <- function(from) {
  from <- mb_as_bound(from, "from")
  if (is.null(from)) {
    stop("`from` is required for LMDB medication extracts (a Date). ",
         "Pass from = as.Date(\"1997-01-01\") to avoid the pre-1997 ",
         "mother-CPR artifact, or another study start date. ",
         "`to` remains optional (NULL = no upper bound). ",
         "See ?mb_extract_medication and the vignette section ",
         "\"Medication rules in brief\" (vignette(\"regmorbidity\")).",
         call. = FALSE)
  }
  from
}


#' One row of the run summary
#'
#' Records the rule that was applied and the pattern that was used, not just the
#' counts, so a result can be audited months later without rerunning it.
#' @keywords internal
mb_summary_row <- function(condition, status, file = NA_character_,
                           seconds = NA_real_, n_codes = NA_integer_,
                           pattern = NA_character_, n_rows = NA_integer_,
                           n_persons_any = NA_integer_, n_persons = NA_integer_,
                           min_prescriptions = NA_integer_,
                           window_days = NA_integer_, message = NA_character_) {
  data.frame(
    condition         = condition,
    status            = status,
    n_codes           = n_codes,
    pattern           = pattern,
    n_rows            = n_rows,
    n_persons_any     = n_persons_any,
    n_persons         = n_persons,
    min_prescriptions = min_prescriptions,
    window_days       = window_days,
    seconds           = round(seconds, 1),
    file              = file,
    message           = message,
    stringsAsFactors  = FALSE
  )
}
