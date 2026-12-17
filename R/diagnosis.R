# .............................................................................
# diagnosis.R - deriving conditions from hospital diagnoses
#
# PURPOSE
#   The ICD-10 counterpart to extract.R. One row per person per condition, with
#   the date of the first qualifying diagnosis.
#
# INPUT   lpr   - diagnosis records, lazy or in memory
#         codes - a code list from mb_codelist(), ICD10 rows
# OUTPUT  one .rds per condition in `outdir`, plus a summary data frame
#
# WHY THIS IS SIMPLER THAN THE MEDICATION SIDE
#   No two-stage filter: there is no atc2 equivalent for diagnoses, so the codes
#   go straight at the diagnosis column. No prescription rule either - one
#   recorded diagnosis is the condition. What replaces those in Prior is the
#   recovery window (Ever / last two years / last five years), which this
#   package does not implement; see ASSUMPTIONS_AND_LIMITATIONS section 7.
#
# THE LEADING D
#   Danish register ICD-10 codes carry a leading D: DE10, DI50, DD86. Published
#   code lists do not: E10, I50, D86. A code list may use either form; both are
#   normalised to the WHO form before matching - see mb_normalize_icd10(),
#   which is the one piece of real subtlety in this file.
#
#   The REGISTER column is held to a stricter standard: upper case, no dots,
#   no spaces, as LPR stores it. The first filter runs in the database on the
#   raw column ("^D?(E10|...)"), so a lower-case or dotted register code is
#   dropped there, before mb_normalize_icd10() ever sees it. This is
#   documented in @param code_col rather than worked around, because a
#   tolerant pattern would not translate reliably into every backend's SQL.
#
# WHAT AN ONSET DATE MEANS
#   The first ICD-10 record in the from/to window, not the first diagnosis in
#   a person's life. See the "Onset date" section of ?mb_extract_diagnosis.
#
# NOT RUN ON REAL DATA
#   Like mb_extract_diagnosis_batch(), this file has only been tested on
#   synthetic data. Neither diagnosis extractor has run on DST.
#
# CONTENTS
#   1. Normalising ICD-10 codes
#   2. Extracting many conditions
#        2.1 Filter to the condition
#        2.2 First diagnosis per person
# .............................................................................


# 1. Normalising ICD-10 codes ----

#' Strip the Danish D prefix, leaving a WHO ICD-10 code
#'
#' Danish register codes prepend D to the WHO code, so I50 is stored as DI50 and
#' D86 as DD86. A code list may be written either way - Jie's script uses DE10,
#' Prior's Web Table 1 uses E10 - so both sides are normalised before matching
#' rather than requiring the user to know which convention a file follows.
#'
#' The discrimination is exact, not a guess. A WHO code is a letter followed by
#' digits, so a Danish code is D followed by a LETTER. `DD86` is the Danish form
#' of `D86`; `D86` is already WHO form because its second character is a digit.
#' Matching on `^D[A-Z]` therefore never strips a D that belongs to the code.
#'
#' @param x Character vector of ICD-10 codes, in either convention.
#' @return The same codes in WHO form, upper-cased and stripped of whitespace.
#' @keywords internal
mb_normalize_icd10 <- function(x) {
  x <- toupper(gsub("[[:space:].]", "", as.character(x)))
  danish <- grepl("^D[A-Z]", x)
  x[danish] <- substring(x[danish], 2L)
  x
}


# 2. Extracting many conditions ----

#' Extract diagnosis-based conditions from a hospital register
#'
#' Runs one condition at a time and writes each result to its own `.rds`, so an
#' interrupted run resumes where it stopped. Same contract as
#' [mb_extract_medication()], so the two halves can be combined with
#' [mb_merge_conditions()].
#'
#' **Tested on synthetic data only.** Neither this function nor
#' [mb_extract_diagnosis_batch()] has been run on real register data. On the
#' medication side, only the batched design was checked on DST, on
#' 2026-09-26, by a prototype script (the first 3000 matching people per
#' condition); the package's medication functions have not yet run on DST
#' either.
#'
#' @section Onset date:
#' The onset date is the date of the person's first matching ICD-10 record
#' inside the `from`/`to` window, read from `date_col`. It is not the date
#' the disease began, and not necessarily the first diagnosis in the
#' person's life:
#' * LPR used ICD-8 until the end of 1993 and ICD-10 from 1994. ICD-8 codes
#'   never match an ICD-10 code list, so a person diagnosed before 1994 gets
#'   the date of their first ICD-10 record instead. Onsets are therefore
#'   left-truncated at 1994.
#' * Outpatient and emergency contacts, and psychiatric records, are in LPR
#'   only from 1995, so conditions mainly diagnosed there are left-truncated
#'   at 1995.
#' * In LPR2 (until 2019), `D_INDDTO` on an outpatient course is the date the
#'   course STARTED. A diagnosis recorded on a long course gets the course
#'   start as its date, which can be years before the diagnosis was made.
#'
#' So read every onset as "first ICD-10 record in the window". A `from` of
#' 1995-01-01 or later puts all conditions on the same footing: from then on
#' ICD-10, outpatient, emergency and psychiatric records are all present.
#'
#' @param lpr The diagnosis register. A lazy dbplyr table (DuckDB on DST),
#'   an Arrow dataset, or a plain data frame. Input from
#'   `duckplyr::read_parquet_duckdb()` is not supported.
#' @param conditions Conditions to extract. `NULL` = every ICD-10 condition in
#'   `codes`. This only picks conditions out of `codes`; it does not change
#'   their definitions. Codes shared between conditions (the `overlap` column)
#'   were already settled when `codes` was made, against every condition in
#'   it. So with the default `codes = mb_codelist()`, which loads liver,
#'   `conditions = "alcohol"` extracts alcohol WITHOUT K70, because K70 went
#'   to liver. To count K70 as alcohol, pass
#'   `codes = mb_codelist(conditions = "alcohol")`. This is deliberate: a
#'   project that extracts its conditions in several calls gets the same
#'   definitions as one that extracts them all at once, so nothing is counted
#'   twice. See the vignette section "Codes shared between conditions
#'   (overlap)".
#' @param codes A code list; see [mb_codelist()].
#' @param outdir Directory for one `.rds` per condition. `NULL` = return the
#'   results as a named list instead of writing anything. Use a separate
#'   `outdir` for the medication half: both halves name their files
#'   `<condition>.rds`. A run stops with an error if `outdir` already holds
#'   medication results.
#' @param resume Skip conditions whose `.rds` is already in `outdir`.
#' @param id_col,code_col,date_col Column names. `code_col` and `date_col`
#'   default to `C_DIAG`/`D_INDDTO`, the LPR2 names used in `streamlineMM.R`
#'   and DST's own field names, kept as-is. `id_col` defaults to lowercase
#'   `pnr`, matching this package's own convention rather than the uppercase
#'   `PNR` that Jie Zhang's `streamlineMM.R` renames it to. The register
#'   codes in `code_col` must be in upper case without dots or spaces, as LPR
#'   stores them (`DE119`, with or without the leading D): the first,
#'   pushed-down filter matches the column as it is, so `de11.9` would be
#'   dropped. The code list itself may be written either way. `date_col`
#'   should be a `Date`; see [mb_extract_medication()] for date-time columns.
#' @param from,to Inclusive date window on `date_col`: a `Date` such as
#'   `as.Date("1994-01-01")`, a `"YYYY-MM-DD"` string, or `NULL`. A bare year
#'   is refused. Defaults (`NULL`, `NULL`) keep the entire register. Applied
#'   early, before the code filter. Same contract as
#'   [mb_extract_medication()]. See the section "Onset date" for why `from`
#'   matters even though it is optional here.
#' @param diag_types Diagnosis types to keep, e.g. `c("A", "B")` for action
#'   and secondary diagnoses. `NULL` (default) keeps every type. Applied in the
#'   register query, before the first diagnosis is found: the onset is then the
#'   first diagnosis OF THESE TYPES. Filtering the output afterwards cannot do
#'   this, because the output only keeps each person's first diagnosis of any
#'   type. Rows with a missing type are dropped when this is set.
#' @param diagtype_col Column holding the diagnosis type. Only read when
#'   `diag_types` is set. Defaults to `C_DIAGTYPE`, the LPR2 name; LPR3 calls
#'   it `diag_kode_type`, so rename it to the same name when combining the two.
#' @param dedupe_same_day Count several diagnosis records on one date as one.
#'   On by default so `n_records` means the same thing on both halves - days
#'   with a record - rather than rows, which would make the two counts
#'   incomparable. One contact coding both I500 and I509 is one day either way.
#' @param keep_events Also write `<condition>_all_events.rds`, the matched
#'   diagnoses before the first-per-person step. Large.
#' @param ids Restrict to these person ids before anything else runs, via a
#'   join rather than a literal list - see [mb_restrict_ids()]. `NULL`
#'   (default) keeps everyone.
#' @param verbose Print progress.
#' @return With `outdir`: a summary data frame, invisibly. Without: a named list
#'   of per-condition data frames, with the summary attached as an attribute.
#'   **Always check `summary$status`.** The summary counts are defined as in
#'   [mb_extract_medication()]: `n_rows` is the sum of `n_records` over every
#'   person with a matching record, so with `dedupe_same_day = TRUE` it counts
#'   person-days, not register rows. For diagnoses `n_persons_any` and
#'   `n_persons` are equal, since one record is enough.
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
#' # Onset = first diagnosis of any type
#' dx <- mb_extract_diagnosis(lpr, codes = codes, verbose = FALSE)
#' dx$diabetes
#'
#' # Action diagnoses only: the onset moves to the first A diagnosis
#' dx_a <- mb_extract_diagnosis(lpr, codes = codes, diag_types = "A",
#'                              verbose = FALSE)
#' dx_a$diabetes
#' @export
mb_extract_diagnosis <- function(lpr,
                              conditions   = NULL,
                              codes        = mb_codelist(),
                              outdir       = NULL,
                              resume       = TRUE,
                              id_col       = "pnr",
                              code_col     = "C_DIAG",
                              date_col     = "D_INDDTO",
                              from         = NULL,
                              to           = NULL,
                              diag_types   = NULL,
                              diagtype_col = "C_DIAGTYPE",
                              dedupe_same_day = TRUE,
                              keep_events = FALSE,
                              ids          = NULL,
                              verbose      = TRUE) {

  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.", call. = FALSE)
  }
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.", call. = FALSE)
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

  run <- mb_run_conditions(
    conditions = conditions,
    outdir     = outdir,
    resume     = resume,
    verbose    = verbose,
    unit       = "diagnoses",
    source     = "diagnosis",
    worker     = function(condition) {
      mb_diagnose_one(
        lpr = lpr, condition = condition, codes = codes,
        id_col = id_col, code_col = code_col, date_col = date_col,
        from = from, to = to,
        diag_types = diag_types, diagtype_col = diagtype_col,
        dedupe_same_day = dedupe_same_day, keep_events = keep_events,
        ids = ids
      )
    }
  )

  mb_finish_run(run, outdir, verbose)
}


#' Check the input to both diagnosis extractors, once, before any query runs
#'
#' Shared by [mb_extract_diagnosis()] and [mb_extract_diagnosis_batch()] so
#' the two cannot drift apart on what they accept. Setup mistakes fail
#' identically for every condition, so they are caught here rather than once
#' per condition.
#'
#' @return A list: the ICD-10 part of `codes`, and the conditions to extract.
#' @keywords internal
mb_check_diagnosis_input <- function(lpr, conditions, codes, id_col, code_col,
                                     date_col, diag_types, diagtype_col) {

  # A data frame is a finished code list (overlaps already settled by the
  # mb_codelist() call that made it), so it is not resolved a second time.
  codes_in <- codes
  codes <- mb_codelist(codes, vocab = "ICD10",
                       resolve_overlaps = !is.data.frame(codes), validate = TRUE)

  if (is.null(conditions)) {
    conditions <- unique(codes$condition)
  } else {
    mb_stop_unknown_conditions(conditions, codes, codes_in, "ICD10")
  }

  if (!is.null(diag_types) &&
      (!is.character(diag_types) || !length(diag_types) ||
       anyNA(diag_types))) {
    stop("`diag_types` must be NULL or a character vector such as ",
         "c(\"A\", \"B\").", call. = FALSE)
  }

  # The type column is only required when it is actually used.
  required_cols <- c(id_col, code_col, date_col,
                     if (!is.null(diag_types)) diagtype_col)
  available_cols <- mb_cols(lpr)
  if (!is.null(available_cols)) {
    for (nm in required_cols) {
      if (!nm %in% available_cols) {
        stop("Column '", nm, "' is not in the data. Present: ",
             paste(utils::head(available_cols, 30), collapse = ", "),
             call. = FALSE)
      }
    }
  }

  list(codes = codes, conditions = conditions)
}


#' Extract one diagnosis-based condition
#' @keywords internal
mb_diagnose_one <- function(lpr, condition, codes,
                            id_col, code_col, date_col,
                            from, to, diag_types = NULL,
                            diagtype_col = "C_DIAGTYPE",
                            dedupe_same_day = TRUE,
                            keep_events = FALSE, ids = NULL) {

  rules         <- codes[codes$condition == condition, , drop = FALSE]
  include_codes <- mb_normalize_icd10(unique(rules$code[!rules$exclude]))
  exclude_codes <- mb_normalize_icd10(unique(rules$code[rules$exclude]))

  if (!length(include_codes)) {
    stop("no include codes for condition '", condition, "'", call. = FALSE)
  }
  pattern <- mb_pattern(include_codes)

  ## 2.1 Filter to the condition ----
  # The pushed-down filter has to run on the raw column, which still carries the
  # Danish D. Matching "D?" plus the WHO pattern lets the database do the work
  # without a normalising pass over the whole register first.
  query <- mb_restrict_ids(lpr, id_col, ids)
  query <- mb_restrict_dates(query, date_col, from, to)
  # Before the first-diagnosis step, not after: see @param diag_types.
  if (!is.null(diag_types)) {
    query <- dplyr::filter(query, .data[[diagtype_col]] %in% !!diag_types)
  }
  raw_pattern <- paste0("^D?(", substring(pattern, 3L))
  query <- dplyr::filter(query, grepl(!!raw_pattern, .data[[code_col]]))
  query <- dplyr::select(query, dplyr::all_of(c(id_col, code_col, date_col)))

  records <- dplyr::collect(query)
  # A local data.table input stays a data.table through dplyr, and its `[`
  # reads the column-name vectors below as expressions, not as columns.
  if (inherits(records, "data.table")) records <- as.data.frame(records)

  if (!nrow(records)) {
    return(mb_null_diagnosis(id_col, condition, length(include_codes), pattern))
  }

  # Exact match, now that both sides are in WHO form. The pushed-down filter
  # above is deliberately loose - this is where the definition is applied.
  normalized <- mb_normalize_icd10(records[[code_col]])
  records <- records[grepl(pattern, normalized), , drop = FALSE]

  if (length(exclude_codes) && nrow(records)) {
    normalized <- mb_normalize_icd10(records[[code_col]])
    records <- records[!grepl(mb_pattern(exclude_codes), normalized), ,
                       drop = FALSE]
  }

  if (!nrow(records)) {
    return(mb_null_diagnosis(id_col, condition, length(include_codes), pattern))
  }

  ## 2.2 First diagnosis per person ----
  dt <- data.table::as.data.table(records[, c(id_col, code_col, date_col)])
  data.table::setnames(dt, c(id_col, code_col, date_col),
                       c("id", "code", "date"))
  dt$code <- mb_normalize_icd10(dt$code)
  dt$date <- mb_as_date(dt$date, date_col)
  dt <- dt[!is.na(dt$id) & !is.na(dt$date) & nzchar(dt$code), ]

  if (!nrow(dt)) {
    return(mb_null_diagnosis(id_col, condition, length(include_codes), pattern))
  }

  # Sorted before de-duplicating so which code is reported as onset_code is
  # deterministic, rather than whatever order the backend returned.
  data.table::setorderv(dt, c("id", "date", "code"))
  if (dedupe_same_day) dt <- unique(dt, by = c("id", "date"))

  people <- dt[, list(onset_date = date[1L],
                      onset_code = code[1L],
                      n_records  = .N,
                      first_date = date[1L],
                      last_date  = date[.N]), by = "id"]

  data.table::setnames(people, "id", id_col)
  people <- as.data.frame(people, stringsAsFactors = FALSE)
  people$condition <- condition
  people$source    <- "diagnosis"
  people <- people[, c(id_col, "condition", "source", "onset_date",
                       "onset_code", "n_records", "first_date", "last_date")]

  list(data          = people,
       extra         = list("_all_events" = if (keep_events) records else NULL),
       n_codes       = length(include_codes),
       pattern       = pattern,
       # The sum of n_records, the same definition as on the medication side:
       # records with an id and a date, after same-day de-duplication when on.
       n_rows        = sum(people$n_records),
       n_persons_any = nrow(people),
       n_persons     = nrow(people))
}


#' @keywords internal
mb_null_diagnosis <- function(id_col, condition, n_codes, pattern) {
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
       n_rows = 0L, n_persons_any = 0L, n_persons = 0L)
}
