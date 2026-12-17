# .............................................................................
# inspect.R - checks to run BEFORE an extraction
#
# PURPOSE
#   Both functions here exist to separate a real zero from a broken query. That
#   distinction is invisible in the output of an extraction: a condition that
#   nobody has and a condition whose codes match nothing both come back as an
#   empty file, with no error and no warning.
#
# INPUT   the register, and (for mb_check_codes) a code list
# OUTPUT  printed diagnostics and a small data frame; nothing is written
#
# WHEN TO RUN THEM
#   mb_check_codes()           optional preflight before a long extract; ATC
#                              codes against LMDB, or ICD-10 codes against LPR
#                              with vocab = "ICD10"
#   mb_inspect_code_lengths()  advanced: before sequential extract / prefilter
#                              debugging (column string lengths in the register)
#
# CONTENTS
#   1. Constants
#   2. Column string lengths in the register
#   3. Code list against the register
# .............................................................................
# 1. Constants ----

# Enough rows to see every code length that occurs, small enough to collect from
# a lazy table in seconds. This is a sample, not a census - it can miss a rare
# malformed value.
MB_INSPECT_SAMPLE_ROWS <- 1e5

# Columns shorter than this cannot hold a full ATC code, so matching a real code
# against them is guaranteed to fail.
MB_SHORT_COLUMN_NCHAR <- 3L
# 2. Column string lengths in the register ----

#' Report string lengths of code columns in the register
#'
#' Reports how long the values in code columns of the *register* (a sample) actually
#' are - e.g. whether `atc2` is 3 characters. Use this before sequential
#' medication extract / prefilter debugging, when you need to confirm that a
#' short column really holds the length your `prefilter_len` assumes.
#'
#' This is **not** for reviewing the code list. For "does each list code match
#' any register rows?", use [mb_check_codes()].
#'
#' The failure this catches is silent. `atc2` holds 3 characters, so
#' `grepl("N02A", atc2)` matches nothing, raises no error, and returns an empty
#' result that reads as a finding.
#'
#' @param lmdb The dispensing register (lazy table or data frame). Also works
#'   on an LPR table if you pass diagnosis code columns via `cols`.
#' @param cols Columns to inspect. Defaults to the full ATC column and the short
#'   level column.
#' @param n_sample Rows to pull for the check (sample, not census).
#' @return A data frame of column, code length and frequency, invisibly. Also
#'   printed, with example values.
#' @examples
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' # How long the codes in the register are. Codes cut short would make the
#' # full-code patterns in the lists match nothing.
#' mb_inspect_code_lengths(lmdb, cols = "atc")
#' @export
mb_inspect_code_lengths <- function(lmdb,
                                    cols = c("atc", "atc2"),
                                    n_sample = MB_INSPECT_SAMPLE_ROWS) {

  cols <- cols[vapply(cols, function(cc) mb_has_col(lmdb, cc), logical(1))]
  if (!length(cols)) {
    stop("None of those columns are in the data. Available: ",
         paste(utils::head(mb_cols(lmdb), 40), collapse = ", "), call. = FALSE)
  }

  sampled <- dplyr::collect(
    utils::head(dplyr::select(lmdb, dplyr::all_of(cols)), n_sample))

  per_column <- list()

  for (cc in cols) {
    values <- toupper(trimws(as.character(sampled[[cc]])))
    values <- values[!is.na(values) & nzchar(values)]
    lengths_seen <- table(nchar(values))

    cat("\n", cc, " - ", format(length(values), big.mark = ","),
        " non-missing values in the sample\n", sep = "")

    if (!length(lengths_seen)) {
      cat("  (all missing)\n")
      next
    }

    # Examples matter more than counts here: they show whether a level is stored
    # cumulatively ("C09") or in isolation ("09C"), which no count would reveal.
    for (k in names(lengths_seen)) {
      examples <- utils::head(unique(values[nchar(values) == as.integer(k)]), 4)
      cat("  ", k, " chars: ",
          format(as.integer(lengths_seen[[k]]), big.mark = ","),
          "  e.g. ", paste(examples, collapse = ", "), "\n", sep = "")
    }

    per_column[[cc]] <- data.frame(column = cc,
                                   nchar  = as.integer(names(lengths_seen)),
                                   n      = as.integer(lengths_seen),
                                   stringsAsFactors = FALSE)
  }

  out <- do.call(rbind, per_column)
  rownames(out) <- NULL

  if (any(out$nchar <= MB_SHORT_COLUMN_NCHAR)) {
    cat("\nMatch codes longer than", MB_SHORT_COLUMN_NCHAR, "characters against",
        "a column that holds\nfull-length codes. On a short column they match",
        "nothing, and you get an\nempty result rather than an error.\n")
  }

  invisible(out)
}
# 3. Code list against the register ----

#' Count register matches for each code in your code list
#'
#' **What:** for each code in your code list, count how many register rows match
#' (prefix match, the same way the extractors match).
#'
#' **When:** optional preflight before a long DST extract - catch typos / dead
#' codes that would otherwise give silent zeros (a typo, a code retired before
#' the study period, a drug never marketed in Denmark, a diagnosis code that
#' does not exist in the Danish classification, or a whole chapter missing
#' from the extract). Works on the dispensing register (ATC codes) and on the
#' hospital register (ICD-10 codes); the ICD-10 lists are the half that has
#' not yet been run on real register data, so they are the ones most worth
#' checking.
#'
#' **Input:** register + code list. **Output:** one row per list code with the
#' match count (`n_records` / `found`).
#'
#' Not the same as [mb_inspect_code_lengths()], which reports string lengths of
#' code *columns in the register*, not whether list codes hit anything.
#'
#' @param lmdb The register: the dispensing register for `vocab = "ATC"`, or
#'   the hospital register (LPR) for `vocab = "ICD10"`.
#' @param codes A code list.
#' @param code_col Full code column name in the register: `"atc"` (the
#'   default) for LMDB, or the diagnosis column, e.g. `"C_DIAG"`, for LPR.
#' @param conditions Conditions to check. `NULL` = all.
#' @param vocab Which half of the code list to check: `"ATC"` (default) or
#'   `"ICD10"`. For ICD-10 both sides are compared in WHO form, so the
#'   register's `DE119` matches a list code `E11`, the same way
#'   [mb_extract_diagnosis()] matches. Register codes are counted as stored,
#'   as the extractors read them: a lower-case code is not counted, and a
#'   message says how many rows would match only after cleaning. If the register column clearly holds
#'   the other kind of code (Danish `D`-prefixed diagnoses when `vocab =
#'   "ATC"`, or ATC codes when `vocab = "ICD10"`), the function stops and says
#'   which `vocab` to use, rather than reporting every code as missing.
#' @return A data frame with one row per list code: `condition`, `vocab_id`,
#'   `code`, `exclude`, `n_records` (register rows the code matches) and
#'   `found`. For `vocab = "ATC"` the count is also returned as
#'   `n_dispensings`, the name used before ICD-10 support was added.
#' @examples
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' # How many register rows each code in the list matches. A code that matches
#' # nothing is a typo or a code not in use, not a finding.
#' mb_check_codes(lmdb, codes = mb_codelist(conditions = "diabetes"))
#'
#' # The same for diagnoses, on a made-up LPR table with Danish D-prefixed codes
#' lpr <- data.frame(
#'   pnr      = c("a", "b"),
#'   C_DIAG   = c("DE119", "DI500"),
#'   D_INDDTO = as.Date(c("2012-03-01", "2014-06-01"))
#' )
#' mb_check_codes(lpr, codes = mb_codelist(conditions = c("diabetes",
#'                                                        "heart_failure")),
#'                code_col = "C_DIAG", vocab = "ICD10")
#' @export
mb_check_codes <- function(lmdb, codes = mb_codelist(), code_col = "atc",
                           conditions = NULL, vocab = c("ATC", "ICD10")) {

  vocab <- match.arg(vocab)
  if (!mb_has_col(lmdb, code_col)) {
    stop("Column '", code_col, "' is not in the register. Available: ",
         paste(utils::head(mb_cols(lmdb), 40), collapse = ", "),
         ". Fix: pass the code column with code_col =.", call. = FALSE)
  }

  # A data frame is a finished code list (overlaps already settled by the
  # mb_codelist() call that made it), so it is not resolved a second time.
  codes <- mb_codelist_for_qa(codes, resolve_overlaps = !is.data.frame(codes),
                              validate = FALSE)
  if (!is.null(conditions)) {
    # An unknown key used to fall through to "no ATC codes ... use vocab =
    # ICD10", which sends the user after the wrong problem (review code-12).
    unknown <- setdiff(conditions, unique(codes$condition))
    if (length(unknown)) {
      stop("Not in the code list: ", paste(unknown, collapse = ", "),
           ". Check the spelling. Available: ",
           paste(sort(unique(codes$condition)), collapse = ", "),
           call. = FALSE)
    }
    codes <- codes[codes$condition %in% conditions, , drop = FALSE]
  }
  codes <- codes[codes$vocab_id == vocab, , drop = FALSE]
  if (!nrow(codes)) {
    other <- setdiff(c("ATC", "ICD10"), vocab)
    stop("There are no ", vocab, " codes to check",
         if (!is.null(conditions))
           paste0(" for ", paste(conditions, collapse = ", ")),
         ". Fix: for ", if (other == "ICD10") "diagnosis" else "medication",
         " codes use vocab = \"", other, "\" with the matching register and ",
         "code_col.", call. = FALSE)
  }

  # Counting distinct codes first turns a scan of the whole register into a join
  # against a few thousand rows, which is what makes this cheap enough to run
  # every time a code list changes.
  present <- dplyr::collect(dplyr::count(lmdb, .data[[code_col]], name = "n"))
  names(present)[names(present) == code_col] <- "code_full"
  stored <- as.character(present$code_full)
  cleaned <- toupper(trimws(stored))

  mb_check_vocab_matches_column(cleaned, vocab, code_col)

  # Counted the way the extractors match: their first, pushed-down filter
  # reads the column AS STORED, so a lower-case "de119" never reaches them.
  # Before 2026-10-18 the codes were upper-cased here first, and such a
  # code was reported as found although the extract would drop it.
  # ICD-10 is then compared in WHO form on both sides, as
  # mb_extract_diagnosis() does: without it a register holding DE119 never
  # matches a list saying E11.
  list_codes <- codes$code
  if (vocab == "ICD10") list_codes <- mb_normalize_icd10(list_codes)
  matches_code <- function(i, values) {
    pattern <- mb_pattern(list_codes[i])
    if (vocab == "ICD10") {
      grepl(paste0("^D?(", substring(pattern, 3L)), values) &
        grepl(pattern, mb_normalize_icd10(values))
    } else {
      grepl(pattern, values)
    }
  }

  codes$n_records <- vapply(seq_len(nrow(codes)), function(i) {
    sum(present$n[matches_code(i, stored)])
  }, numeric(1))
  # The same count on cleaned codes, only to say how many rows are lost to
  # case or stray spaces.
  n_if_cleaned <- vapply(seq_len(nrow(codes)), function(i) {
    sum(present$n[matches_code(i, cleaned)])
  }, numeric(1))
  n_lost <- sum(n_if_cleaned - codes$n_records)
  if (n_lost > 0) {
    message(format(n_lost, big.mark = ","), " register row(s) match a list ",
            "code only after upper-casing or trimming the register codes. ",
            "The extractors match '", code_col, "' as stored, so they would ",
            "drop these rows. Fix: clean the column first, e.g. ",
            "dplyr::mutate(x, ", code_col, " = toupper(trimws(", code_col,
            "))).")
  }

  codes$found <- codes$n_records > 0

  n_missing <- sum(!codes$found)
  if (n_missing) {
    message(n_missing, " code(s) match nothing in the register: ",
            paste(codes$code[!codes$found], collapse = ", "))
  } else {
    message("All ", nrow(codes), " codes match at least one register row.")
  }

  out <- codes[, c("condition", "vocab_id", "code", "exclude", "n_records",
                   "found")]
  # Kept for scripts written when this function checked ATC codes only.
  if (vocab == "ATC") out$n_dispensings <- out$n_records
  rownames(out) <- NULL
  out
}


#' Stop when the register column holds the other kind of code
#'
#' Checking ATC codes against a diagnosis column (or the reverse) reports
#' every code as "matches nothing", which reads as a broken code list rather
#' than a wrong argument. The two kinds are easy to tell apart in Danish
#' registers: an LPR diagnosis starts with D and then a letter (DE119), while
#' no ATC code has a letter in second place, and a full ATC code has a letter
#' in fourth place (A10BA02). Codes that fit neither shape are not counted.
#'
#' @param values Distinct register codes, upper case.
#' @param vocab The vocabulary the caller asked for.
#' @param code_col Column name, for the message.
#' @keywords internal
mb_check_vocab_matches_column <- function(values, vocab, code_col) {
  values <- values[!is.na(values) & nzchar(values)]
  if (!length(values)) return(invisible(NULL))
  n_danish_icd <- sum(grepl("^D[A-Z][0-9]", values))
  n_atc        <- sum(grepl("^[A-Z][0-9]{2}[A-Z]", values))

  examples <- paste(utils::head(values, 3), collapse = ", ")
  if (vocab == "ATC" && n_danish_icd > n_atc) {
    stop("Column '", code_col, "' looks like diagnosis codes (", examples,
         "), but vocab = \"ATC\". Every ATC code would match nothing. ",
         "Fix: mb_check_codes(lpr, codes, code_col = \"", code_col,
         "\", vocab = \"ICD10\").", call. = FALSE)
  }
  if (vocab == "ICD10" && n_atc > n_danish_icd) {
    stop("Column '", code_col, "' looks like ATC codes (", examples,
         "), but vocab = \"ICD10\". Every diagnosis code would match nothing. ",
         "Fix: mb_check_codes(lmdb, codes, code_col = \"", code_col,
         "\", vocab = \"ATC\").", call. = FALSE)
  }
  invisible(NULL)
}
