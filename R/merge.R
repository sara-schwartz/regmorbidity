# .............................................................................
# merge.R - combining the diagnosis and medication halves of a condition
#
# PURPOSE
#   Most conditions are defined as "diagnosis AND/OR prescription". Once both
#   halves have been extracted, they have to be reduced to one date per person.
#
# INPUT   two per-condition tables, from mb_extract_diagnosis() and
#         mb_extract_medication()
# OUTPUT  one row per person with the combined onset date and where it came from
#
# THE TWO RULES
#   OR   the condition starts at whichever came first. Prior uses this for every
#        condition except one.
#   AND  both are required, and the condition starts at the later of the two -
#        the point at which both criteria are finally met. Prior uses this only
#        for epilepsy: "Diagnosis AND prescription of anti-epileptics".
#
#   This follows merge_condition() in Jie Zhang's streamlineMM.R, which is the
#   reference implementation.
#
# WHAT THIS DOES NOT DO
#   Prior's exclusion rules - dyslipidaemia only if not IHD, hypertension only
#   if not IHD or heart failure, distress only if no other mental disorder -
#   reference OTHER conditions and so cannot be applied here, one condition at a
#   time. They need a pass over the assembled table: optional stage-2
#   mb_apply_exclusions() in R/exclusions.R, driven by the rule table
#   inst/extdata/exclusion_rules.csv (Sara 2026-10-07; EXCLUSION_SCHEMA.md).
#
# CONTENTS
#   1. Merging one condition
#   2. Merging everything on disk
# .............................................................................


# 1. Merging one condition ----

#' Combine the diagnosis and medication halves of one condition
#'
#' @param diagnosis Output of [mb_extract_diagnosis()] for one condition, or `NULL`
#'   if the condition has no diagnosis half.
#' @param medication Output of [mb_extract_medication()] for one condition, or
#'   `NULL` if the condition is diagnosis-only.
#' @param logic `"OR"` (either half is enough, earliest date wins) or `"AND"`
#'   (both required, later date wins).
#' @param id_col Person id column name.
#' @param condition Condition name for the output. Taken from the inputs when
#'   not given.
#' @return One row per person: id, `condition`, `source`, `onset_date`,
#'   `icd_date`, `rx_date`, `n_icd`, `n_rx`. `source` is `"diagnosis"`,
#'   `"medication"` or `"both"`. People who do not meet the rule are dropped.
#'
#'   `n_icd` and `n_rx` count matching records over the whole period, not within
#'   the window - they answer "how much of this did they have", not "how many
#'   met the rule". With de-duplication on, both count days rather than rows.
#' @examples
#' # A tiny made-up diagnosis register (LPR-style column names)
#' lpr <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   C_DIAG     = c("DE110", "DE109", "DI500"),
#'   D_INDDTO   = as.Date(c("2010-05-01", "2012-03-01", "2015-01-01")),
#'   C_DIAGTYPE = c("B", "A", "A")
#' )
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' codes <- mb_codelist(conditions = "diabetes")
#' dx <- mb_extract_diagnosis(lpr, codes = codes, verbose = FALSE)
#' rx <- mb_extract_medication_batch(lmdb, codes = codes,
#'                                   from = as.Date("1997-01-01"),
#'                                   verbose = FALSE)
#'
#' # OR: a diagnosis or a medication is enough, the earliest date wins
#' mb_merge_conditions(dx$diabetes, rx$diabetes, logic = "OR")
#' @export
mb_merge_conditions <- function(diagnosis, medication, logic = "OR",
                                id_col = "pnr", condition = NULL) {

  logic <- toupper(logic)
  if (!logic %in% c("OR", "AND")) {
    stop("`logic` must be \"OR\" or \"AND\", not \"", logic, "\".", call. = FALSE)
  }

  if (is.null(diagnosis) && is.null(medication)) {
    stop("Both halves are NULL - nothing to merge.", call. = FALSE)
  }
  if (is.null(condition)) {
    condition <- unique(c(diagnosis$condition, medication$condition))[1]
  }

  # AND with a missing half can never be satisfied. Returning an empty table
  # rather than erroring keeps a batch running, but it is worth saying out loud
  # because it almost always means a half failed to extract.
  if (logic == "AND" && (is.null(diagnosis) || is.null(medication) ||
                         !nrow(as.data.frame(diagnosis)) ||
                         !nrow(as.data.frame(medication)))) {
    warning("Condition '", condition, "' uses AND but one half is empty - ",
            "no one can meet it.", call. = FALSE)
    return(mb_empty_merge(id_col))
  }

  icd <- mb_half(diagnosis,  id_col, "icd_date")
  rx  <- mb_half(medication, id_col, "rx_date")

  ids <- union(icd[[id_col]], rx[[id_col]])
  if (!length(ids)) return(mb_empty_merge(id_col))

  icd_i <- match(ids, icd[[id_col]])
  rx_i  <- match(ids, rx[[id_col]])
  icd_date <- icd$icd_date[icd_i]
  rx_date  <- rx$rx_date[rx_i]
  n_icd    <- icd$n[icd_i]
  n_rx     <- rx$n[rx_i]

  onset <- if (logic == "OR") {
    # pmin drops NA only when told to; with both missing it must stay missing.
    suppressWarnings(pmin(icd_date, rx_date, na.rm = TRUE))
  } else {
    ifelse(!is.na(icd_date) & !is.na(rx_date),
           pmax(icd_date, rx_date), NA)
  }
  onset <- as.Date(onset, origin = "1970-01-01")

  source <- ifelse(!is.na(icd_date) & !is.na(rx_date), "both",
            ifelse(!is.na(icd_date), "diagnosis", "medication"))

  out <- data.frame(ids, condition, source, onset, icd_date, rx_date,
                    n_icd, n_rx, stringsAsFactors = FALSE)
  names(out) <- c(id_col, "condition", "source", "onset_date",
                  "icd_date", "rx_date", "n_icd", "n_rx")

  out <- out[!is.na(out$onset_date), , drop = FALSE]
  rownames(out) <- NULL
  out
}


#' One half, reduced to id + date, tolerating NULL
#' @keywords internal
mb_half <- function(x, id_col, date_name) {
  empty <- data.frame(character(0), as.Date(character(0)), integer(0),
                      stringsAsFactors = FALSE)
  names(empty) <- c(id_col, date_name, "n")
  if (is.null(x)) return(empty)

  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!nrow(x)) return(empty)
  half <- if (date_name == "icd_date") "diagnosis" else "medication"
  for (nm in c(id_col, "onset_date")) {
    if (!nm %in% names(x)) {
      stop("Column '", nm, "' not found in the ", half, " half. Present: ",
           paste(names(x), collapse = ", "), ".",
           if (nm == id_col) paste0(" If the person id has another name, ",
                                    "pass it as id_col = \"...\"."),
           call. = FALSE)
    }
  }

  out <- x[, c(id_col, "onset_date")]
  names(out)[2] <- date_name
  out$n <- if ("n_records" %in% names(x)) x$n_records else NA_integer_
  out
}


#' Conditions that should have a file in `dir` but do not
#'
#' A condition "should" have a diagnosis file when the code list has at least
#' one ICD-10 include row for it, and a medication file when it has an ATC
#' include row. Exclude rows alone do not count: an extractor cannot run on
#' them. Returns nothing when `dir` is NULL (the user chose to merge one half)
#' or when `codes` does not have the columns to answer the question.
#' @keywords internal
mb_missing_half <- function(codes, conditions, vocab, dir, have) {
  if (is.null(dir) || !is.data.frame(codes) ||
      !all(c("condition", "vocab_id", "code") %in% names(codes))) {
    return(character(0))
  }
  rows <- codes[codes$vocab_id == vocab, , drop = FALSE]
  if ("exclude" %in% names(rows)) {
    rows <- rows[is.na(rows$exclude) | !rows$exclude, , drop = FALSE]
  }
  should_have <- intersect(conditions, unique(rows$condition))
  setdiff(should_have, have)
}


#' Make the `codes` argument a plain data frame code list
#'
#' The extractors accept anything [mb_codelist()] accepts. The merge and the
#' exclusion stage used to need a ready data frame: a folder path made
#' [mb_merge_all()] fall back to OR for every condition (epilepsy counted on
#' one half) with the missing-half check silently off, and made
#' [mb_apply_exclusions()] stop with "$ operator is invalid for atomic
#' vectors" (review code-03, 2026-10-18). A data.table gave every condition
#' the logic of the whole list (code-02).
#'
#' A path or file is read with every key in it, subgroups included, because
#' these functions look up rules for whichever conditions were extracted,
#' and a group's subgroups may be among them.
#' @param codes What the caller passed.
#' @return A data frame, or NULL when `codes` is NULL.
#' @keywords internal
mb_codes_as_df <- function(codes) {
  if (is.null(codes)) return(NULL)
  if (is.data.frame(codes)) return(as.data.frame(codes, stringsAsFactors = FALSE))
  mb_codelist_raw(codes)
}


#' @keywords internal
mb_empty_merge <- function(id_col) {
  out <- data.frame(character(0), character(0), character(0),
                    as.Date(character(0)), as.Date(character(0)),
                    as.Date(character(0)), integer(0), integer(0),
                    stringsAsFactors = FALSE)
  names(out) <- c(id_col, "condition", "source", "onset_date",
                  "icd_date", "rx_date", "n_icd", "n_rx")
  out
}


#' Which rule applies to a condition
#'
#' Read from an optional `logic` column in the code list, defaulting to `"OR"`.
#' Keeping it in the code list means the one condition that behaves differently
#' says so in its own file, rather than in a special case in the code.
#'
#' @param codes A code list.
#' @param condition Condition name.
#' @return `"OR"` or `"AND"`.
#' @keywords internal
mb_condition_logic <- function(codes, condition) {
  # A plain data frame: inside a data.table, `condition` in the row filter
  # is the COLUMN, so every row matched and the whole list's logic
  # (epilepsy's AND) was given to every condition (review code-02,
  # 2026-10-18). A folder path is read here too.
  codes <- mb_codes_as_df(codes)
  rows <- codes[as.character(codes$condition) %in% condition, , drop = FALSE]
  if (!nrow(rows)) {
    stop("Condition '", condition, "' is not in the code list.", call. = FALSE)
  }
  if (!"logic" %in% names(rows)) return("OR")

  logic <- toupper(unique(rows$logic[!is.na(rows$logic) & nzchar(rows$logic)]))
  if (!length(logic)) return("OR")
  if (length(logic) > 1L) {
    stop("Condition '", condition, "' has conflicting logic: ",
         paste(logic, collapse = ", "), call. = FALSE)
  }
  logic
}


# 2. Merging everything on disk ----

#' Merge every condition from the two extraction directories
#'
#' @param diagnosis_dir,medication_dir The `outdir`s used for
#'   [mb_extract_diagnosis()] and [mb_extract_medication()]. Either may be
#'   `NULL`, to merge one half only. They must be two different folders: the
#'   same folder twice is an error, and so is a file whose `source` column
#'   says it belongs to the other half (swapped folders).
#' @param codes A code list: anything [mb_codelist()] accepts (a data frame,
#'   a folder of CSVs or one CSV), as for the extractors. Used for the
#'   per-condition `logic` column, and to check that each condition's halves
#'   are all there: a condition with
#'   ICD-10 codes in `codes` but no file in `diagnosis_dir`, or with ATC codes
#'   but no file in `medication_dir`, gives a warning naming it. Such a
#'   condition is merged from the half that is there, which undercounts it.
#'   The usual cause is a failed extract (`status == "error"` in its summary).
#' @param conditions Conditions to merge. `NULL` = every condition present in
#'   either directory.
#' @param id_col Person id column name.
#' @param verbose Print one line per condition.
#' @return One long data frame, one row per person-condition. `NULL`, with
#'   a warning, when nobody met any condition.
#' @examples
#' # A tiny made-up diagnosis register (LPR-style column names)
#' lpr <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   C_DIAG     = c("DE110", "DE109", "DI500"),
#'   D_INDDTO   = as.Date(c("2010-05-01", "2012-03-01", "2015-01-01")),
#'   C_DIAGTYPE = c("B", "A", "A")
#' )
#' # A tiny made-up dispensing register (LMDB-style column names)
#' lmdb <- data.frame(
#'   pnr  = c("a", "a", "c", "c"),
#'   atc  = c("A10BA02", "A10BA02", "C10AA01", "C10AA01"),
#'   eksd = as.Date(c("2011-01-10", "2011-04-02", "2013-02-01", "2013-05-01"))
#' )
#' codes <- mb_codelist(conditions = c("diabetes", "heart_failure"))
#' dx_dir <- file.path(tempdir(), "example_dx")
#' rx_dir <- file.path(tempdir(), "example_rx")
#'
#' mb_extract_diagnosis(lpr, codes = codes, outdir = dx_dir, verbose = FALSE)
#' mb_extract_medication_batch(lmdb, codes = codes, outdir = rx_dir,
#'                             from = as.Date("1997-01-01"), verbose = FALSE)
#'
#' # One row per person-condition. Pass the same codes you extracted with:
#' # they say which conditions need both halves (AND).
#' long <- mb_merge_all(dx_dir, rx_dir, codes = codes, verbose = FALSE)
#' long
#' @export
mb_merge_all <- function(diagnosis_dir = NULL, medication_dir = NULL,
                         codes = mb_codelist(), conditions = NULL,
                         id_col = "pnr", verbose = TRUE) {

  if (is.null(diagnosis_dir) && is.null(medication_dir)) {
    stop("Give at least one of diagnosis_dir and medication_dir.", call. = FALSE)
  }
  codes <- mb_codes_as_df(codes)
  # The same folder twice reads every file as both halves: each row becomes
  # source "both" with icd_date == rx_date, which satisfies an AND condition
  # on one half and gives the exclusion stage a route that does not exist.
  if (!is.null(diagnosis_dir) && !is.null(medication_dir) &&
      identical(normalizePath(diagnosis_dir, mustWork = FALSE),
                normalizePath(medication_dir, mustWork = FALSE))) {
    stop("diagnosis_dir and medication_dir are the same folder ('",
         diagnosis_dir, "'). Each half must have its own outdir; to merge ",
         "one half only, pass NULL for the other.", call. = FALSE)
  }

  present <- function(dir) {
    if (is.null(dir) || !dir.exists(dir)) return(character(0))
    tools::file_path_sans_ext(mb_condition_files(dir, full.names = FALSE))
  }

  dx_have <- present(diagnosis_dir)
  rx_have <- present(medication_dir)

  if (is.null(conditions)) conditions <- sort(union(dx_have, rx_have))
  if (!length(conditions)) {
    stop("No extracted conditions found in either directory.", call. = FALSE)
  }

  # An extractor that fails on one condition writes no file for it and only
  # warns. Merged from the other half alone under OR, the condition is then
  # undercounted, with later onsets, and nothing in the result says so. The
  # code list says which halves each condition should have, so check that
  # here, once, by name.
  missing_dx <- mb_missing_half(codes, conditions, "ICD10",
                                diagnosis_dir, dx_have)
  missing_rx <- mb_missing_half(codes, conditions, "ATC",
                                medication_dir, rx_have)
  if (length(missing_dx) || length(missing_rx)) {
    warning(
      "Some conditions are missing one half and are merged from the other ",
      "half alone, which undercounts them and can move their onsets later:\n",
      if (length(missing_dx)) paste0(
        "  ICD-10 codes in `codes` but no file in diagnosis_dir: ",
        paste(missing_dx, collapse = ", "), "\n"),
      if (length(missing_rx)) paste0(
        "  ATC codes in `codes` but no file in medication_dir: ",
        paste(missing_rx, collapse = ", "), "\n"),
      "The usual cause is a failed extract. Fix: check that extractor's ",
      "summary for status \"error\" and run it again with the same outdir ",
      "(resume = TRUE redoes only what is missing). To merge one half on ",
      "purpose, pass NULL for the other directory.",
      call. = FALSE
    )
  }

  # Every extractor writes a `source` column ("diagnosis" or "medication").
  # A file whose source is the other half means the two folders were
  # swapped or mixed up, and the merge would label diagnoses as medication
  # (and the reverse). Stop rather than mislabel every row.
  read_one <- function(dir, condition, have, expected) {
    if (!condition %in% have) return(NULL)
    f <- file.path(dir, paste0(condition, ".rds"))
    x <- readRDS(f)
    found <- if (is.data.frame(x) && "source" %in% names(x)) {
      unique(x$source[!is.na(x$source)])
    } else {
      character(0)
    }
    wrong <- setdiff(found, expected)
    if (length(wrong)) {
      stop("'", f, "' holds ", wrong[1], " results (source = \"", wrong[1],
           "\"), but it was read as the ", expected, " half.\n",
           "Check that diagnosis_dir and medication_dir are not swapped, and ",
           "that each half was extracted into its own outdir.",
           call. = FALSE)
    }
    x
  }

  # The merge rule (OR / AND) is read from the code list. A condition with
  # results on disk but missing from `codes` used to fall back to OR in
  # silence - which counts epilepsy (AND) on one half alone. Still OR, so a
  # long run is not lost, but collected and reported once at the end.
  no_rule <- character(0)

  parts <- lapply(conditions, function(condition) {
    dx <- read_one(diagnosis_dir,  condition, dx_have, "diagnosis")
    rx <- read_one(medication_dir, condition, rx_have, "medication")
    if (is.null(dx) && is.null(rx)) return(NULL)

    logic <- tryCatch(mb_condition_logic(codes, condition),
                      error = function(e) {
                        no_rule <<- c(no_rule, condition)
                        "OR"
                      })

    merged <- mb_merge_conditions(dx, rx, logic = logic, id_col = id_col,
                                  condition = condition)
    if (verbose) {
      message(sprintf("  %-22s %-4s %s persons", condition, logic,
                      format(nrow(merged), big.mark = ",")))
    }
    if (!nrow(merged)) NULL else merged
  })

  if (length(no_rule)) {
    warning(
      "Merged with OR because these conditions are not in `codes`: ",
      paste(no_rule, collapse = ", "), ".\n",
      "OR means a diagnosis or a prescription is enough. A condition that ",
      "should need both (AND, e.g. epilepsy) is then overcounted.\n",
      "Fix: pass the same code list you extracted with, ",
      "e.g. mb_merge_all(..., codes = codes).",
      call. = FALSE
    )
  }

  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) {
    warning("No one met any condition.", call. = FALSE)
    return(NULL)
  }

  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}
