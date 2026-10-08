# .............................................................................
# exclusions.R - schema-driven cross-condition exclusion rules (optional stage 2)
#
# PURPOSE
#   After every condition has its own onset row, some person-condition rows
#   (or some medication routes) must be dropped when another condition or a
#   person attribute makes the evidence ambiguous. Rules live in
#   inst/extdata/exclusion_rules.csv. This file reads that CSV and applies it.
#
# INPUT   long (pnr, condition, onset_date, ...) or wide (one date column per
#         condition), from mb_merge_all() / mb_load_conditions() / mb_to_wide().
#         Optional: dispensings (for drop_rx_codes), person (sex/age), and
#         excluder_onsets (ICD-only excluders such as E84 or stroke/TIA codes).
# OUTPUT  the same shape, with excluded person-condition rows (long) or dates
#         set to NA (wide). Medication-route rules may rewrite icd_date /
#         rx_date / source / onset_date when those columns are present.
#
# WHAT THIS IS NOT
#   Not baked into mb_extract_*(). Not a substitute for Prior's time-varying
#   spells. Ambiguous-drug rules need dispensing-level data; without it they
#   are skipped with a message (they do NOT drop whole conditions).
#
# CONTENTS
#   1. Public entry points
#   2. Rule loading and selection
#   3. Apply helpers
#   4. Long / wide converters
# .............................................................................


# 1. Public entry points ----

#' Load the bundled exclusion rules
#'
#' Reads `inst/extdata/exclusion_rules.csv` (or a path you pass) and returns it
#' as a data frame, one row per rule. [mb_apply_exclusions()] calls this by
#' default. The `rationale` and `sources` columns say why each rule exists.
#' `vignette("regmorbidity")`, section *Optional: cross-condition exclusion
#' rules*, explains the kinds of rule and the `status` values.
#'
#' @param path Optional path to an exclusion-rules CSV. `NULL` = the file
#'   bundled with the package.
#' @return A data frame with the schema columns (`rule_id`, `kind`, `target`,
#'   `action`, `target_atc`, `excluder_condition`, `excluder_icd`,
#'   `excluder_window_days`, `person_rule`, `timing`, `status`, `strength`,
#'   `sources`, `rationale`).
#' @examples
#' # The package ships the rule table; you do not write it yourself.
#' rules <- mb_exclusion_rules()
#'
#' # Which rules run when you call mb_apply_exclusions() with no status=:
#' rules[rules$status == "default", c("rule_id", "kind", "target", "action")]
#'
#' # How many rules there are per status
#' table(rules$status)
#' @export
mb_exclusion_rules <- function(path = NULL) {
  if (is.null(path)) {
    path <- system.file("extdata", "exclusion_rules.csv",
                        package = "regmorbidity")
    if (!nzchar(path) || !file.exists(path)) {
      # Source-tree fallback when the package is not installed yet.
      alt <- file.path("inst", "extdata", "exclusion_rules.csv")
      if (file.exists(alt)) path <- alt
      else {
        stop("Bundled exclusion_rules.csv not found. Pass path= explicitly.",
             call. = FALSE)
      }
    }
  }
  if (!file.exists(path)) {
    stop("exclusion rules file not found: ", path, call. = FALSE)
  }
  rules <- utils::read.csv(path, stringsAsFactors = FALSE,
                           check.names = FALSE, na.strings = c("", "NA"))
  required <- c("rule_id", "kind", "target", "action", "status", "timing")
  missing <- setdiff(required, names(rules))
  if (length(missing)) {
    stop("exclusion_rules.csv is missing column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  # Normalise blanks to NA for optional fields.
  for (nm in c("target_atc", "excluder_condition", "excluder_icd",
               "person_rule", "excluder_window_days")) {
    if (!nm %in% names(rules)) rules[[nm]] <- NA
  }
  rules$rule_id <- as.character(rules$rule_id)
  rules$kind <- as.character(rules$kind)
  rules$target <- as.character(rules$target)
  rules$action <- as.character(rules$action)
  rules$status <- as.character(rules$status)
  rules$timing <- as.character(rules$timing)
  rules$excluder_window_days <- suppressWarnings(
    as.integer(rules$excluder_window_days))
  rules
}


#' Apply schema exclusion rules (optional stage 2)
#'
#' Runs after extraction and merge. Reads rules from
#' [mb_exclusion_rules()] (the bundled `exclusion_rules.csv`) and applies those
#' whose `status` you ask for. Default is `status = "default"`. Pass
#' `status = "prior2016"` to reproduce Prior's whole-condition lipid drop (H03)
#' instead of the medication-only defaults. `dormant` rules are never applied
#' unless you name that status explicitly.
#'
#' **Timing comes from each rule row** (`onset_order` or `as_of`). There is no
#' package-wide `ever_ever` default. An `as_of` rule with no `as_of` date is
#' skipped with a message (it does not fall back to ever-ever).
#'
#' **Actions**
#' \describe{
#'   \item{`drop_condition`}{Remove the target person-row (both routes) when
#'     the excluder is present under the rule's timing. Used for hierarchy
#'     (H01, H03) and for person rule P01 (prostate in women).}
#'   \item{`drop_rx_codes`}{Ignore matching ATC dispensings on or after the
#'     excluder onset, re-apply the target's min_prescriptions / window_days,
#'     keep the diagnosis route, recompute onset. **Requires** `dispensings`
#'     and route columns (`icd_date`, `rx_date`) on `long`. Without them the
#'     rule is skipped with a message; the whole condition is never wiped.}
#'   \item{`keep_rx_codes`}{P02 would lift the C02CA exclude for women. The
#'     hypertension CSV already has C02CA as `exclude=TRUE` for everyone, so
#'     P02 is a no-op with a message.}
#' }
#'
#' **Evaluation order**: person (P), then ambiguous drug (E), then hierarchy
#' (H). Excluders are taken as already derived; they are not reduced by other
#' rules first.
#'
#' **Statuses** in the bundled table: `default` (P01-P03, E01-E03, E10-E15,
#' H01), `prior2016` (H03), `sensitivity` (E16), `option` (P04, not
#' implemented; skipped with a message) and `dormant` (H02).
#'
#' A rule whose input is missing (no `dispensings`, no `person`, no
#' `excluder_onsets` for an ICD-only excluder, no `as_of` for an `as_of`
#' rule) is skipped with a message. A missing input never drops a whole
#' condition.
#'
#' @param long_or_wide Long result (`condition` + `onset_date` columns; ideally
#'   also `icd_date`, `rx_date`, `source` from [mb_merge_conditions()]) or a
#'   wide result (one date column per condition).
#' @param dispensings Optional dispensing-level data frame for `drop_rx_codes`
#'   (columns `pnr` / `id_col`, an ATC column, a date column). If omitted,
#'   every `drop_rx_codes` rule is skipped with a message.
#' @param person Optional person table with `id_col` and at least `sex` (for
#'   P01 / P03). May also carry `birthdate` or `age_at_dispensing` for P03.
#'   Recognised `sex` codes (case and surrounding spaces ignored):
#'   female = `2` (DST BEF `KOEN`, integer, numeric or `"2"`), `"F"`,
#'   `"female"`, `"K"`, `"kvinde"`, `"W"`, `"woman"`; male = `1` (BEF
#'   `KOEN`), `"M"`, `"male"`, `"mand"`, `"man"`. So a BEF `KOEN` column can
#'   be passed as `sex` directly, without recoding. Any other non-missing
#'   value gives a warning naming the column and example values (it would
#'   otherwise silently match no one). `NA` or blank is treated as unknown,
#'   never as female; the number of such persons is reported in the
#'   messages unless `quiet = TRUE`.
#' @param excluder_onsets Optional data frame with columns `id_col`,
#'   `code_or_condition`, `onset_date`. Use for ICD-only excluders that are not
#'   already condition keys in `long` (E02 stroke/TIA codes, H01 `E84` when
#'   `cystic_fibrosis` is not in `long`).
#' @param rules Rule table. Default [mb_exclusion_rules()].
#' @param status Character vector of rule statuses to apply. Default
#'   `"default"`. Use `"prior2016"` for Prior replication. `"dormant"` is off
#'   unless named here.
#' @param as_of Optional index date. Required for rules whose `timing` is
#'   `"as_of"`; those rules are skipped if this is `NULL`.
#' @param codes Code list used to re-apply min_prescriptions / window_days and
#'   to filter target ATC codes for `drop_rx_codes`. Default [mb_codelist()].
#' @param id_col Person id column name.
#' @param atc_col,date_col Column names in `dispensings`.
#' @param quiet Suppress informational messages about skipped rules.
#' @return The same shape as `long_or_wide`. Long: excluded person-condition
#'   rows are dropped (and medication-route fields may be rewritten). Wide:
#'   excluded cells are set to `NA`.
#'
#' @seealso [mb_exclusion_rules()], [mb_merge_all()], [mb_to_wide()], and
#'   `vignette("regmorbidity")` (section *Optional: cross-condition exclusion
#'   rules*) for what each rule needs and more examples.
#' @examples
#' # `long` is what mb_merge_all() returns; here it is typed in by hand.
#' # Person a has dyslipidemia (2010) and later IHD (2012); b has
#' # dyslipidemia only. All onsets come from diagnoses.
#' long <- data.frame(
#'   pnr        = c("a", "a", "b"),
#'   condition  = c("dyslipidemia", "ihd", "dyslipidemia"),
#'   onset_date = as.Date(c("2010-01-01", "2012-01-01", "2011-01-01")),
#'   icd_date   = as.Date(c("2010-01-01", "2012-01-01", "2011-01-01")),
#'   rx_date    = as.Date(c(NA, NA, NA)),
#'   source     = c("diagnosis", "diagnosis", "diagnosis"),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Default rules. E01 (statins after IHD) needs your dispensing rows; none
#' # are passed, so it is skipped and every row stays.
#' out <- mb_apply_exclusions(long, quiet = TRUE)
#' nrow(out) == 3
#'
#' # Prior replication: H03 drops the whole dyslipidemia row when both it and
#' # IHD started on or before as_of.
#' prior <- mb_apply_exclusions(long, status = "prior2016",
#'                              as_of = as.Date("2015-01-01"), quiet = TRUE)
#' !("dyslipidemia" %in% prior$condition[prior$pnr == "a"])
#'
#' # Person rule P01 (prostate in women) needs YOUR person table with sex.
#' long_p <- data.frame(pnr = c("m", "w"), condition = "prostate",
#'                      onset_date = as.Date("2012-01-01"))
#' person <- data.frame(pnr = c("m", "w"), sex = c("M", "F"))
#' mb_apply_exclusions(long_p, person = person, quiet = TRUE)  # w removed
#'
#' # DST BEF KOEN coding works as it is: 1 = male, 2 = female.
#' person_bef <- data.frame(pnr = c("m", "w"), sex = c(1L, 2L))
#' mb_apply_exclusions(long_p, person = person_bef, quiet = TRUE)  # w removed
#' @export
mb_apply_exclusions <- function(long_or_wide,
                                dispensings = NULL,
                                person = NULL,
                                excluder_onsets = NULL,
                                rules = NULL,
                                status = "default",
                                as_of = NULL,
                                codes = NULL,
                                id_col = "pnr",
                                atc_col = "atc",
                                date_col = "eksd",
                                quiet = FALSE) {

  stopifnot(is.data.frame(long_or_wide))
  if (!id_col %in% names(long_or_wide)) {
    stop("Column '", id_col, "' not found.", call. = FALSE)
  }

  if (!is.null(as_of)) {
    as_of <- as.Date(as_of)
    if (length(as_of) != 1L || is.na(as_of)) {
      stop("'as_of' must be a single Date (or NULL).", call. = FALSE)
    }
  }

  if (is.null(rules)) rules <- mb_exclusion_rules()
  rules <- mb_exclusion_select(rules, status = status)

  is_long <- all(c("condition", "onset_date") %in% names(long_or_wide))
  long <- if (is_long) {
    mb_exclusions_prepare_long(long_or_wide, id_col)
  } else {
    mb_exclusions_wide_to_long(long_or_wide, id_col)
  }

  if (is.null(codes)) {
    codes <- tryCatch(mb_codelist(), error = function(e) NULL)
  }

  # Evaluation order: person, ambiguous_drug, hierarchy (schema 2.5).
  kind_order <- c("person", "ambiguous_drug", "hierarchy")
  rules$._ord <- match(rules$kind, kind_order, nomatch = 99L)
  rules <- rules[order(rules$._ord, rules$rule_id), , drop = FALSE]
  rules$._ord <- NULL

  msgs <- character(0)

  # Check the person table's sex codes ONCE per call, so an unrecognised
  # coding gives one clear warning here instead of the person rules quietly
  # matching nobody. warning() is used (not a message) so quiet = TRUE does
  # not hide it.
  if (is.data.frame(person) && "sex" %in% names(person)) {
    sex_check <- mb_exclusion_parse_sex(person$sex)
    if (length(sex_check$unknown)) {
      warning(
        "mb_apply_exclusions: column 'sex' in `person` has ",
        sex_check$n_unknown, " value(s) that are not a recognised sex code, ",
        "e.g. ", paste0("'", utils::head(sex_check$unknown, 5), "'",
                        collapse = ", "),
        ". Recognised: 1 / 2 (DST BEF KOEN: 1 = male, 2 = female), ",
        "M / F, male / female, mand / kvinde, K, W, woman, man. ",
        "Those persons are treated as not female, so person rules ",
        "(P01, P03) do not apply to them.",
        call. = FALSE
      )
    }
    if (sex_check$n_na > 0L) {
      msgs <- c(msgs, paste0("person table: ", sex_check$n_na,
                             " person(s) with missing sex - treated as ",
                             "unknown (not female) by person rules."))
    }
  }

  for (i in seq_len(nrow(rules))) {
    rule <- as.list(rules[i, , drop = FALSE])
    res <- mb_exclusion_apply_rule(
      long = long,
      rule = rule,
      dispensings = dispensings,
      person = person,
      excluder_onsets = excluder_onsets,
      as_of = as_of,
      codes = codes,
      id_col = id_col,
      atc_col = atc_col,
      date_col = date_col
    )
    long <- res$long
    msgs <- c(msgs, res$messages)
  }

  if (!quiet) {
    for (m in msgs) message("mb_apply_exclusions: ", m)
  }

  if (is_long) {
    # Prefer the working long (may have rewritten route columns). Fall back to
    # filtering the caller's rows when route columns were absent.
    if (all(c("icd_date", "rx_date") %in% names(long_or_wide)) ||
        !"source" %in% names(long_or_wide)) {
      # Carry forward any extra columns from the caller for surviving keys.
      key_new <- paste(long[[id_col]], long$condition, sep = "\r")
      key_old <- paste(long_or_wide[[id_col]], long_or_wide$condition, sep = "\r")
      out <- long_or_wide[key_old %in% key_new, , drop = FALSE]
      # Overlay rewritten onset / route fields when present on both.
      if (nrow(out) && nrow(long)) {
        idx <- match(paste(out[[id_col]], out$condition, sep = "\r"), key_new)
        for (nm in intersect(c("onset_date", "icd_date", "rx_date", "source"),
                             names(out))) {
          if (nm %in% names(long)) out[[nm]] <- long[[nm]][idx]
        }
      }
      rownames(out) <- NULL
      out
    } else {
      rownames(long) <- NULL
      long
    }
  } else {
    mb_exclusions_long_to_wide(long, long_or_wide, id_col)
  }
}


# 2. Rule loading and selection ----

#' Filter rule table by status
#' @keywords internal
mb_exclusion_select <- function(rules, status = "default") {
  status <- as.character(status)
  if (!length(status) || any(!nzchar(status) | is.na(status))) {
    stop("`status` must be a non-empty character vector.", call. = FALSE)
  }
  # dormant stays off unless the caller names it.
  keep <- rules$status %in% status
  rules[keep, , drop = FALSE]
}


#' Split a semicolon- or space-separated cell into tokens
#' @keywords internal
mb_exclusion_tokens <- function(x, split = "[;[:space:]]+") {
  if (is.null(x) || length(x) == 0L || is.na(x) || !nzchar(as.character(x))) {
    return(character(0))
  }
  toks <- unlist(strsplit(as.character(x), split, perl = TRUE),
                 use.names = FALSE)
  toks <- trimws(toks)
  toks[nzchar(toks)]
}


# 3. Apply helpers ----

#' Apply one rule row; return updated long and messages
#' @keywords internal
mb_exclusion_apply_rule <- function(long, rule, dispensings, person,
                                    excluder_onsets, as_of, codes,
                                    id_col, atc_col, date_col) {
  messages <- character(0)
  rid <- rule$rule_id
  present <- unique(as.character(long$condition))

  if (!rule$target %in% present) {
    messages <- c(messages,
                  paste0("rule ", rid, ": target '", rule$target,
                         "' not in data - skipped."))
    return(list(long = long, messages = messages))
  }

  # P02: C02CA is already exclude=TRUE for everyone on hypertension.csv.
  if (identical(rule$action, "keep_rx_codes")) {
    messages <- c(messages,
                  paste0("rule ", rid, " (keep_rx_codes): no-op. C02CA is ",
                         "already exclude=TRUE on hypertension.csv for ",
                         "everyone (Sara lock); P02 is moot."))
    return(list(long = long, messages = messages))
  }

  if (identical(rule$action, "drop_rx_codes")) {
    return(mb_exclusion_drop_rx(
      long = long, rule = rule, dispensings = dispensings,
      person = person, excluder_onsets = excluder_onsets,
      as_of = as_of, codes = codes, id_col = id_col,
      atc_col = atc_col, date_col = date_col, messages = messages
    ))
  }

  if (identical(rule$action, "drop_condition")) {
    return(mb_exclusion_drop_condition(
      long = long, rule = rule, person = person,
      excluder_onsets = excluder_onsets, as_of = as_of,
      id_col = id_col, messages = messages
    ))
  }

  messages <- c(messages,
                paste0("rule ", rid, ": unknown action '", rule$action,
                       "' - skipped."))
  list(long = long, messages = messages)
}


#' drop_condition: remove target person-rows when excluder / person rule hits
#' @keywords internal
mb_exclusion_drop_condition <- function(long, rule, person, excluder_onsets,
                                        as_of, id_col, messages) {
  rid <- rule$rule_id
  targets <- long[long$condition == rule$target, , drop = FALSE]
  if (!nrow(targets)) {
    return(list(long = long, messages = messages))
  }

  # Person rule P01: sex == female (and similar simple forms).
  if (!is.na(rule$person_rule) && nzchar(as.character(rule$person_rule))) {
    hit_ids <- mb_exclusion_person_ids(
      person = person, person_rule = rule$person_rule,
      id_col = id_col, rule_id = rid
    )
    if (identical(hit_ids, "MISSING_INPUT")) {
      messages <- c(messages,
                    paste0("rule ", rid, ": person table with sex (and age ",
                           "when needed) is required - skipped."))
      return(list(long = long, messages = messages))
    }
    drop_ids <- intersect(unique(targets[[id_col]]), hit_ids)
    if (length(drop_ids)) {
      long <- long[!(long$condition == rule$target &
                       long[[id_col]] %in% drop_ids), , drop = FALSE]
      messages <- c(messages,
                    paste0("rule ", rid, ": dropped ", length(drop_ids),
                           " person-row(s) of '", rule$target,
                           "' (person rule)."))
    }
    return(list(long = long, messages = messages))
  }

  # Timing gate for as_of rules.
  timing <- as.character(rule$timing)
  if (identical(timing, "as_of") && is.null(as_of)) {
    messages <- c(messages,
                  paste0("rule ", rid, ": timing is as_of but as_of is NULL ",
                         "- skipped (no ever_ever fallback)."))
    return(list(long = long, messages = messages))
  }

  excl <- mb_exclusion_excluder_onsets(
    long = long, rule = rule, excluder_onsets = excluder_onsets,
    id_col = id_col
  )
  if (identical(excl$status, "missing")) {
    messages <- c(messages, paste0("rule ", rid, ": ", excl$message))
    return(list(long = long, messages = messages))
  }
  if (!nrow(excl$onsets)) {
    messages <- c(messages,
                  paste0("rule ", rid, ": no matching excluder onsets in ",
                         "data - rule not applied."))
    return(list(long = long, messages = messages))
  }

  drop_ids <- mb_exclusion_timing_hits(
    target_ids = targets[[id_col]],
    target_onset = targets$onset_date,
    excl = excl$onsets,
    timing = timing,
    as_of = as_of,
    id_col = id_col
  )

  if (length(drop_ids)) {
    long <- long[!(long$condition == rule$target &
                     long[[id_col]] %in% drop_ids), , drop = FALSE]
    messages <- c(messages,
                  paste0("rule ", rid, ": dropped ", length(drop_ids),
                         " person-row(s) of '", rule$target, "' (",
                         timing, ")."))
  }
  list(long = long, messages = messages)
}


#' drop_rx_codes: ignore ambiguous ATC dispensings; keep diagnosis route
#' @keywords internal
mb_exclusion_drop_rx <- function(long, rule, dispensings, person,
                                 excluder_onsets, as_of, codes,
                                 id_col, atc_col, date_col, messages) {
  rid <- rule$rule_id

  if (is.null(dispensings)) {
    messages <- c(messages,
                  paste0("rule ", rid, " (drop_rx_codes): dispensings not ",
                         "supplied - skipped (diagnosis route left intact; ",
                         "whole condition is not dropped)."))
    return(list(long = long, messages = messages))
  }
  if (!is.data.frame(dispensings)) {
    stop("`dispensings` must be a data frame or NULL.", call. = FALSE)
  }
  for (nm in c(id_col, atc_col, date_col)) {
    if (!nm %in% names(dispensings)) {
      stop("dispensings is missing column '", nm, "'.", call. = FALSE)
    }
  }
  if (!all(c("icd_date", "rx_date") %in% names(long))) {
    messages <- c(messages,
                  paste0("rule ", rid, " (drop_rx_codes): long table needs ",
                         "icd_date and rx_date (from mb_merge_conditions) so ",
                         "the diagnosis route can be kept - skipped."))
    return(list(long = long, messages = messages))
  }
  if (is.null(codes)) {
    messages <- c(messages,
                  paste0("rule ", rid, " (drop_rx_codes): no code list ",
                         "available to re-apply min_prescriptions - skipped."))
    return(list(long = long, messages = messages))
  }

  timing <- as.character(rule$timing)
  if (identical(timing, "as_of") && is.null(as_of)) {
    messages <- c(messages,
                  paste0("rule ", rid, ": timing is as_of but as_of is NULL ",
                         "- skipped (no ever_ever fallback)."))
    return(list(long = long, messages = messages))
  }

  # Person-gated drop_rx (P03 metformin; P04 pregnancy option).
  person_ids <- NULL
  if (!is.na(rule$person_rule) && nzchar(as.character(rule$person_rule))) {
    pr <- as.character(rule$person_rule)
    # P04 needs pregnancy windows; skip unless caller already filtered.
    if (grepl("pregnancy|DO00|DZ37", pr, ignore.case = TRUE)) {
      messages <- c(messages,
                    paste0("rule ", rid, " (P04 pregnancy window): needs a ",
                           "pregnancy-window helper not yet wired - skipped. ",
                           "Status is option, so off unless you implement it."))
      return(list(long = long, messages = messages))
    }
    person_ids <- mb_exclusion_person_ids(
      person = person, person_rule = pr, id_col = id_col, rule_id = rid,
      dispensings = dispensings, date_col = date_col
    )
    if (identical(person_ids, "MISSING_INPUT")) {
      messages <- c(messages,
                    paste0("rule ", rid, ": person table with sex (and ",
                           "birthdate or age_at_dispensing) is required - ",
                           "skipped."))
      return(list(long = long, messages = messages))
    }
  }

  excl <- mb_exclusion_excluder_onsets(
    long = long, rule = rule, excluder_onsets = excluder_onsets,
    id_col = id_col
  )
  # Person-only drop_rx (P03) has no excluder condition.
  has_excluder <- length(mb_exclusion_tokens(rule$excluder_condition)) > 0L ||
    length(mb_exclusion_tokens(rule$excluder_icd, split = "[[:space:]]+")) > 0L

  if (has_excluder) {
    if (identical(excl$status, "missing")) {
      messages <- c(messages, paste0("rule ", rid, ": ", excl$message))
      return(list(long = long, messages = messages))
    }
    if (!nrow(excl$onsets)) {
      messages <- c(messages,
                    paste0("rule ", rid, ": no matching excluder onsets - ",
                           "rule not applied."))
      return(list(long = long, messages = messages))
    }
  }

  target_codes <- codes[codes$condition == rule$target &
                          toupper(codes$vocab_id) == "ATC", , drop = FALSE]
  if (!nrow(target_codes)) {
    messages <- c(messages,
                  paste0("rule ", rid, ": no ATC rows for '", rule$target,
                         "' in the code list - skipped."))
    return(list(long = long, messages = messages))
  }
  excl_flag <- !is.na(target_codes$exclude) & as.logical(target_codes$exclude)
  include_pats <- mb_exclusion_atc_patterns(target_codes$code[!excl_flag])
  exclude_pats <- mb_exclusion_atc_patterns(target_codes$code[excl_flag])

  min_rx <- unique(target_codes$min_prescriptions[
    !is.na(target_codes$min_prescriptions)])
  win <- unique(target_codes$window_days[!is.na(target_codes$window_days)])
  min_prescriptions <- if (length(min_rx)) as.integer(min_rx[1]) else 2L
  window_days <- if (length(win)) as.integer(win[1]) else NA_integer_

  atc_filter <- mb_exclusion_tokens(rule$target_atc, split = "[[:space:]]+")
  if (!length(atc_filter) || identical(toupper(atc_filter), "ALL")) {
    atc_filter <- NULL
  }

  # Persons to reconsider: those with the target AND (excluder hit or person hit).
  targets <- long[long$condition == rule$target, , drop = FALSE]
  cand_ids <- unique(as.character(targets[[id_col]]))
  if (!is.null(person_ids)) {
    cand_ids <- intersect(cand_ids, person_ids)
  }
  if (has_excluder) {
    # onset_order: excluder onset on or before target onset (for presence).
    # For drop_rx the schema uses excluder onset vs each dispensing date.
    # Candidate persons are those who have an excluder onset at all (and meet
    # as_of if needed).
    excl_ids <- unique(as.character(excl$onsets[[id_col]]))
    if (identical(timing, "as_of")) {
      excl_ok <- excl$onsets$onset_date <= as_of
      excl_ids <- unique(as.character(excl$onsets[[id_col]][excl_ok]))
      cand_ids <- cand_ids[
        cand_ids %in% targets[[id_col]][targets$onset_date <= as_of]
      ]
    }
    cand_ids <- intersect(cand_ids, excl_ids)
  }
  if (!length(cand_ids)) {
    return(list(long = long, messages = messages))
  }

  # Build per-person earliest excluder onset.
  excl_map <- NULL
  if (has_excluder) {
    eo <- excl$onsets
    eo <- eo[order(eo[[id_col]], eo$onset_date), , drop = FALSE]
    eo <- eo[!duplicated(eo[[id_col]]), , drop = FALSE]
    excl_map <- stats::setNames(eo$onset_date, as.character(eo[[id_col]]))
  }

  disp <- dispensings
  disp[[id_col]] <- as.character(disp[[id_col]])
  disp <- disp[disp[[id_col]] %in% cand_ids, , drop = FALSE]
  disp[[atc_col]] <- toupper(trimws(as.character(disp[[atc_col]])))
  disp[[date_col]] <- as.Date(disp[[date_col]])
  disp <- disp[!is.na(disp[[date_col]]) & nzchar(disp[[atc_col]]), , drop = FALSE]

  # Keep dispensings that match the target's include patterns and not excludes.
  keep_disp <- mb_exclusion_match_atc(disp[[atc_col]], include_pats) &
    !mb_exclusion_match_atc(disp[[atc_col]], exclude_pats)
  disp <- disp[keep_disp, , drop = FALSE]

  n_changed <- 0L
  drop_keys <- character(0)

  for (pid in cand_ids) {
    d_one <- disp[disp[[id_col]] == pid, , drop = FALSE]
    # Drop ATC dispensings on/after excluder onset (and within window if set).
    if (!is.null(excl_map) && pid %in% names(excl_map)) {
      e_onset <- excl_map[[pid]]
      after <- d_one[[date_col]] >= e_onset
      if (!is.na(rule$excluder_window_days) &&
          length(rule$excluder_window_days) &&
          !is.na(as.integer(rule$excluder_window_days))) {
        w <- as.integer(rule$excluder_window_days)
        after <- after & d_one[[date_col]] <= (e_onset + w)
      }
      # Only ignore dispensings whose ATC is in target_atc (or ALL).
      if (is.null(atc_filter)) {
        ignore <- after
      } else {
        ignore <- after & mb_exclusion_match_atc(d_one[[atc_col]], atc_filter)
      }
      # Person rule P03: ignore matching ATC for the person regardless of
      # excluder (metformin in young women). When there is no excluder, ignore
      # all matching target_atc rows.
      d_one <- d_one[!ignore, , drop = FALSE]
    } else if (!has_excluder && !is.null(atc_filter)) {
      # Person-only: drop the named ATC codes for this person entirely.
      d_one <- d_one[!mb_exclusion_match_atc(d_one[[atc_col]], atc_filter),
                     , drop = FALSE]
    } else if (!has_excluder) {
      d_one <- d_one[0, , drop = FALSE]
    }

    new_rx <- mb_exclusion_recompute_rx(
      d_one, id_col = id_col, atc_col = atc_col, date_col = date_col,
      min_prescriptions = min_prescriptions, window_days = window_days
    )

    row_i <- which(long[[id_col]] == pid & long$condition == rule$target)
    if (!length(row_i)) next
    icd <- long$icd_date[row_i[1]]
    old_rx <- long$rx_date[row_i[1]]

    if (is.na(new_rx) && is.na(icd)) {
      drop_keys <- c(drop_keys, paste(pid, rule$target, sep = "\r"))
      n_changed <- n_changed + 1L
      next
    }
    if (is.na(new_rx)) {
      long$rx_date[row_i] <- as.Date(NA)
      long$onset_date[row_i] <- icd
      if ("source" %in% names(long)) long$source[row_i] <- "diagnosis"
      if (!is.na(old_rx)) n_changed <- n_changed + 1L
    } else {
      long$rx_date[row_i] <- new_rx
      if (is.na(icd)) {
        long$onset_date[row_i] <- new_rx
        if ("source" %in% names(long)) long$source[row_i] <- "medication"
      } else {
        long$onset_date[row_i] <- min(icd, new_rx)
        # Both routes remain, whichever came first.
        if ("source" %in% names(long)) long$source[row_i] <- "both"
      }
      if (is.na(old_rx) || old_rx != new_rx) n_changed <- n_changed + 1L
    }
  }

  if (length(drop_keys)) {
    key <- paste(long[[id_col]], long$condition, sep = "\r")
    long <- long[!key %in% unique(drop_keys), , drop = FALSE]
  }
  # n_changed already counts the dropped rows (once each), so it is the
  # number to report. Adding drop_keys again double-counted them.
  if (n_changed) {
    messages <- c(messages,
                  paste0("rule ", rid, ": updated medication route for ",
                         n_changed, " person-row(s) of '", rule$target,
                         "' (", length(unique(drop_keys)), " removed)."))
  }
  list(long = long, messages = messages)
}


#' Resolve excluder onsets from long and/or excluder_onsets
#' @keywords internal
mb_exclusion_excluder_onsets <- function(long, rule, excluder_onsets, id_col) {
  conds <- mb_exclusion_tokens(rule$excluder_condition)
  icds <- mb_exclusion_tokens(rule$excluder_icd, split = "[[:space:]]+")
  # Normalise ICD dots away for matching.
  icds_norm <- gsub("\\.", "", toupper(icds))

  parts <- list()

  if (length(conds)) {
    # Prefer condition keys present in long. H01 also accepts cystic_fibrosis
    # when the CSV only lists E84.
    use <- conds
    if (identical(rule$rule_id, "H01") &&
        "cystic_fibrosis" %in% unique(long$condition) &&
        !"cystic_fibrosis" %in% use) {
      use <- c(use, "cystic_fibrosis")
    }
    hit <- long[long$condition %in% use,
                c(id_col, "condition", "onset_date"), drop = FALSE]
    if (nrow(hit)) {
      names(hit)[names(hit) == "condition"] <- "code_or_condition"
      parts[[length(parts) + 1L]] <- hit
    }
  }

  needed_from_extra <- character(0)
  if (length(icds_norm)) {
    if (is.null(excluder_onsets)) {
      # H01: cystic_fibrosis condition may already cover E84.
      if (identical(rule$rule_id, "H01") && length(parts)) {
        # ok
      } else if (length(conds) && length(parts)) {
        # condition excluders found; ICD limb optional
      } else if (length(conds) && !length(parts)) {
        needed_from_extra <- icds_norm
      } else {
        needed_from_extra <- icds_norm
      }
    } else {
      eo <- excluder_onsets
      if (!all(c(id_col, "code_or_condition", "onset_date") %in% names(eo))) {
        return(list(status = "missing",
                    message = paste0("excluder_onsets must have columns ",
                                     id_col, ", code_or_condition, onset_date."),
                    onsets = data.frame()))
      }
      eo$code_norm <- gsub("\\.", "", toupper(as.character(eo$code_or_condition)))
      # Prefix match: I63 matches I63, I630, etc.
      keep <- rep(FALSE, nrow(eo))
      for (p in icds_norm) {
        keep <- keep | startsWith(eo$code_norm, p)
      }
      # Also allow condition-name tokens in excluder_onsets.
      keep <- keep | eo$code_norm %in% toupper(conds)
      hit <- eo[keep, c(id_col, "code_or_condition", "onset_date"), drop = FALSE]
      if (nrow(hit)) parts[[length(parts) + 1L]] <- hit
    }
  }

  # H01 special: if E84 listed and cystic_fibrosis in long, that is enough.
  if (identical(rule$rule_id, "H01") && "E84" %in% icds_norm) {
    if ("cystic_fibrosis" %in% unique(long$condition)) {
      hit <- long[long$condition == "cystic_fibrosis",
                  c(id_col, "condition", "onset_date"), drop = FALSE]
      names(hit)[2] <- "code_or_condition"
      parts[[length(parts) + 1L]] <- hit
    }
  }

  if (!length(parts)) {
    if (length(needed_from_extra) || (length(icds_norm) && is.null(excluder_onsets)
                                      && !length(conds))) {
      return(list(
        status = "missing",
        message = paste0(
          "ICD-only excluder (", paste(icds, collapse = " "),
          ") needs excluder_onsets (pnr, code_or_condition, onset_date) ",
          "or a matching condition key in long - skipped."
        ),
        onsets = data.frame()
      ))
    }
    empty <- data.frame(
      id = character(0),
      code_or_condition = character(0),
      onset_date = as.Date(character(0)),
      stringsAsFactors = FALSE
    )
    names(empty)[1] <- id_col
    return(list(status = "ok", message = NULL, onsets = empty))
  }

  onsets <- do.call(rbind, parts)
  onsets[[id_col]] <- as.character(onsets[[id_col]])
  onsets$onset_date <- as.Date(onsets$onset_date)
  onsets <- onsets[!is.na(onsets$onset_date), , drop = FALSE]
  list(status = "ok", message = NULL, onsets = onsets)
}


#' Which target persons fail the timing check against excluder onsets
#' @keywords internal
mb_exclusion_timing_hits <- function(target_ids, target_onset, excl,
                                     timing, as_of, id_col) {
  target_ids <- as.character(target_ids)
  target_onset <- as.Date(target_onset)
  excl <- excl[order(excl[[id_col]], excl$onset_date), , drop = FALSE]
  excl <- excl[!duplicated(excl[[id_col]]), , drop = FALSE]
  idx <- match(target_ids, excl[[id_col]])
  hit <- !is.na(idx)
  if (!any(hit)) return(character(0))

  t_onset <- target_onset[hit]
  e_onset <- excl$onset_date[idx[hit]]
  pids <- target_ids[hit]

  drop <- switch(
    timing,
    onset_order = !is.na(e_onset) & !is.na(t_onset) & e_onset <= t_onset,
    as_of = !is.na(e_onset) & !is.na(t_onset) &
      e_onset <= as_of & t_onset <= as_of,
    # ever_ever only if a rule row still asked for it (none in the default CSV).
    ever_ever = rep(TRUE, sum(hit)),
    rep(FALSE, sum(hit))
  )
  unique(pids[drop])
}


#' Parse simple person_rule strings; return matching person ids
#'
#' Returns character ids, or the sentinel "MISSING_INPUT" when required
#' columns are absent.
#' @keywords internal
mb_exclusion_person_ids <- function(person, person_rule, id_col, rule_id,
                                    dispensings = NULL, date_col = "eksd") {
  if (is.null(person) || !is.data.frame(person) || !id_col %in% names(person)) {
    return("MISSING_INPUT")
  }
  pr <- tolower(gsub("\\s+", " ", trimws(person_rule)))
  sex <- person$sex
  if (is.null(sex)) return("MISSING_INPUT")
  # TRUE only for a recognised female code (BEF KOEN 2, F, K, ...). NA,
  # blank and unrecognised values are FALSE here; the unrecognised ones were
  # already warned about once in mb_apply_exclusions().
  female <- mb_exclusion_parse_sex(sex)$female

  if (identical(pr, "sex == female") || identical(pr, "sex==female")) {
    return(as.character(person[[id_col]][female]))
  }

  # P03: sex == female AND age_at_dispensing < 40
  if (grepl("sex == female", pr, fixed = TRUE) &&
      grepl("age_at_dispensing\\s*<\\s*40", pr)) {
    if ("age_at_dispensing" %in% names(person)) {
      age <- suppressWarnings(as.numeric(person$age_at_dispensing))
      return(as.character(person[[id_col]][female & !is.na(age) & age < 40]))
    }
    if ("birthdate" %in% names(person) && !is.null(dispensings)) {
      # Approximate: age at first dispensing in the extract.
      b <- as.Date(person$birthdate)
      names(b) <- as.character(person[[id_col]])
      d <- dispensings
      d[[id_col]] <- as.character(d[[id_col]])
      d[[date_col]] <- as.Date(d[[date_col]])
      first <- tapply(d[[date_col]], d[[id_col]], function(x) min(x, na.rm = TRUE))
      ids <- intersect(names(b)[female], names(first))
      age <- as.numeric(as.Date(first[ids]) - b[ids]) / 365.25
      return(ids[!is.na(age) & age < 40])
    }
    return("MISSING_INPUT")
  }

  # Unrecognised person_rule.
  return("MISSING_INPUT")
}


#' Classify sex codes as female / male / missing / unrecognised
#'
#' Accepts the DST BEF `KOEN` coding (1 = male, 2 = female, as integer,
#' numeric or character) and the letter / word codes used before
#' (F, female, K, kvinde, W, woman; M, male, mand, man), case-insensitive.
#'
#' @param sex Vector of sex codes (any atomic type, or a factor).
#' @return A list: `female` (logical, TRUE only for a recognised female
#'   code), `male` (logical), `n_na` (count of NA or blank values),
#'   `n_unknown` (count of non-missing values that are not recognised) and
#'   `unknown` (the distinct unrecognised values, as typed).
#' @keywords internal
mb_exclusion_parse_sex <- function(sex) {
  # as.character() turns 2L, 2 and 2.0 alike into "2"; a factor gives its
  # label. trimws() + tolower() make " F " and "f" the same code.
  raw <- as.character(sex)
  sex_chr <- tolower(trimws(raw))

  female_codes <- c("2", "f", "female", "k", "kvinde", "w", "woman")
  male_codes   <- c("1", "m", "male", "mand", "man")

  missing <- is.na(sex_chr) | !nzchar(sex_chr)
  female  <- !missing & sex_chr %in% female_codes
  male    <- !missing & sex_chr %in% male_codes
  unknown <- !missing & !female & !male

  list(
    female    = female,
    male      = male,
    n_na      = sum(missing),
    n_unknown = sum(unknown),
    unknown   = unique(raw[unknown])
  )
}


#' ATC codes/prefixes as uppercase character vector
#' @keywords internal
mb_exclusion_atc_patterns <- function(codes) {
  codes <- toupper(trimws(as.character(codes)))
  codes[nzchar(codes) & !is.na(codes)]
}


#' Prefix-match ATC codes against a set of patterns
#' @keywords internal
mb_exclusion_match_atc <- function(atc, patterns) {
  if (!length(patterns)) return(rep(FALSE, length(atc)))
  atc <- toupper(as.character(atc))
  out <- rep(FALSE, length(atc))
  for (p in patterns) {
    out <- out | startsWith(atc, p)
  }
  out
}


#' Recompute medication onset from remaining dispensings
#' @keywords internal
mb_exclusion_recompute_rx <- function(d_one, id_col, atc_col, date_col,
                                      min_prescriptions, window_days) {
  if (!nrow(d_one)) return(as.Date(NA))
  flagged <- mb_flag_users_impl(
    data = d_one,
    code_col = atc_col,
    min_prescriptions = min_prescriptions,
    window_days = window_days,
    id_col = id_col,
    date_col = date_col,
    dedupe_same_day = TRUE,
    keep_all = FALSE
  )
  if (!nrow(flagged)) return(as.Date(NA))
  as.Date(flagged$onset_date[1])
}


# 4. Long / wide converters ----

#' Prepare a long table for exclusion work
#' @keywords internal
mb_exclusions_prepare_long <- function(df, id_col) {
  out <- df
  out[[id_col]] <- as.character(out[[id_col]])
  out$condition <- as.character(out$condition)
  out$onset_date <- as.Date(out$onset_date)
  if ("icd_date" %in% names(out)) out$icd_date <- as.Date(out$icd_date)
  if ("rx_date" %in% names(out)) out$rx_date <- as.Date(out$rx_date)
  if (anyNA(out$condition) || any(!nzchar(out$condition))) {
    stop("Long input has missing `condition` values.", call. = FALSE)
  }
  out
}


#' @keywords internal
mb_exclusions_as_long <- function(df, id_col) {
  # Kept for any older internal callers / tests that used the old name.
  mb_exclusions_prepare_long(df, id_col)
}


#' @keywords internal
mb_exclusions_wide_to_long <- function(wide, id_col) {
  cond_cols <- setdiff(names(wide), c(id_col, "n_conditions", "multimorbid"))
  if (!length(cond_cols)) {
    stop("Wide input has no condition columns.", call. = FALSE)
  }
  parts <- lapply(cond_cols, function(cond) {
    dates <- as.Date(wide[[cond]])
    keep <- !is.na(dates)
    if (!any(keep)) {
      return(data.frame(
        character(0), character(0), as.Date(character(0)),
        stringsAsFactors = FALSE
      ))
    }
    data.frame(
      as.character(wide[[id_col]][keep]),
      cond,
      dates[keep],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, parts)
  if (is.null(out) || !nrow(out)) {
    out <- data.frame(
      character(0), character(0), as.Date(character(0)),
      stringsAsFactors = FALSE
    )
  }
  names(out) <- c(id_col, "condition", "onset_date")
  rownames(out) <- NULL
  out
}


#' Rebuild wide from filtered long, preserving id order and non-condition cols
#' @keywords internal
mb_exclusions_long_to_wide <- function(long, wide_template, id_col) {
  cond_cols <- setdiff(names(wide_template),
                       c(id_col, "n_conditions", "multimorbid"))
  out <- wide_template
  for (cond in cond_cols) {
    out[[cond]] <- as.Date(NA)
  }
  if (nrow(long)) {
    for (i in seq_len(nrow(long))) {
      id <- long[[id_col]][i]
      cond <- long$condition[i]
      if (!cond %in% cond_cols) next
      row <- match(id, out[[id_col]])
      if (!is.na(row)) out[[cond]][row] <- long$onset_date[i]
    }
  }
  # Drop derived count columns; caller can recompute after exclusions.
  out$n_conditions <- NULL
  out$multimorbid <- NULL
  out
}
