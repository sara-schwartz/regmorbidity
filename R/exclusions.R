# .............................................................................
# exclusions.R - schema-driven cross-condition exclusion rules (optional stage 2)
#
# PURPOSE
#   After every condition has its own onset row, some person-condition rows
#   (or some medication routes) must be dropped when another condition or a
#   person attribute makes the evidence ambiguous. Rules live in
#   inst/extdata/exclusion_rules.csv. This file reads that CSV, checks it, and
#   applies it.
#
# INPUT   long (pnr, condition, onset_date, ...) or wide (one Date column per
#         condition), from mb_merge_all() / mb_load_conditions() / mb_to_wide().
#         Optional: dispensings (for drop_rx_codes), diagnoses (for
#         drop_dx_codes), person (sex, birthdate), and excluder_onsets
#         (ICD-only excluders such as E84 or stroke codes).
# OUTPUT  the same shape, with excluded person-condition rows (long) or dates
#         set to NA (wide). Route rules may rewrite rx_date / icd_date /
#         source / onset_date when those columns are present.
#
# WHAT THIS IS NOT
#   Not baked into mb_extract_*(). Not a substitute for Prior's time-varying
#   spells. Route rules need record-level data (dispensings or diagnoses);
#   without it they are skipped with a message (they do NOT drop whole
#   conditions). Has not been run on DST register data.
#
# CONTENTS
#   1. Public entry points
#   2. Rule table: vocabulary, validation, selection
#   3. Whole-condition rules (drop_condition)
#   4. Medication-route rules (drop_rx_codes)
#   4b. Diagnosis-route age rules (drop_dx_codes)
#   5. Excluders, persons and small helpers
#   6. Long / wide converters
# .............................................................................


# 1. Public entry points ----

#' Load the bundled exclusion rules
#'
#' Reads `inst/extdata/exclusion_rules.csv` (or a path you pass), checks it,
#' and returns it as a data frame, one row per rule. [mb_apply_exclusions()]
#' calls this by default. The `rationale` and `sources` columns say why each
#' rule exists. `vignette("regmorbidity")`, section *Optional: cross-condition
#' exclusion rules*, explains the kinds of rule and the `status` values.
#'
#' The table is checked when it is read, so a typo stops with an error that
#' names the rule instead of making the rule silently do nothing. Allowed
#' values: `kind` is `person`, `ambiguous_drug` or `hierarchy`; `action` is
#' `drop_condition`, `drop_rx_codes`, `drop_dx_codes` or `keep_rx_codes` (an
#' ambiguous-drug rule must use `drop_rx_codes`, a hierarchy rule
#' `drop_condition`, and `drop_dx_codes` is only for a person rule with an
#' age on the diagnosis date); `timing` is `onset_order` or `as_of` (it may
#' be blank only for a person rule with no excluder); `status` is `default`,
#' `option`, `sensitivity`, `prior2016`, `dormant` or `rejected`. `rule_id`
#' must be unique. Every rule needs an excluder (`excluder_condition` or
#' `excluder_icd`) or a `person_rule`.
#'
#' A `person_rule` is one or two clauses joined by `AND`: `sex == female` or
#' `sex == male`, and `age_at_dispensing < N` (for `drop_rx_codes`),
#' `age_at_diagnosis < N` (for `drop_dx_codes`) or `age_at_last_record < N`
#' (for `drop_condition`: the condition is removed when every one of its
#' diagnoses and dispensings is dated before the Nth birthday; P12). Any
#' other whole-condition person rule can only use sex. A clause on the wrong
#' action is
#' an error; text the engine cannot read at all is allowed in a table of
#' your own, and the rule is skipped with a message when selected. (The
#' bundled pregnancy rule P04 was of this kind; it was removed on
#' 2026-11-21 because it never acted.)
#'
#' `target` and `excluder_condition` may list several condition keys
#' separated by `;`. A rule with several targets is applied to each target
#' key that is present (P03 targets both `diabetes` and `diabetes_type2`, so
#' it still runs when the type 2 subgroup is loaded instead of the group).
#' The optional column `replaces` names rules that this rule replaces: when
#' both are selected, the replaced rule is not applied (H03 replaces E01).
#'
#' @param path Optional path to an exclusion-rules CSV. `NULL` = the file
#'   bundled with the package.
#' @return A data frame with the schema columns (`rule_id`, `kind`, `target`,
#'   `action`, `target_atc`, `excluder_condition`, `excluder_icd`,
#'   `excluder_window_days`, `person_rule`, `timing`, `status`, `replaces`,
#'   `strength`, `sources`, `rationale`).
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
  mb_exclusion_validate_rules(rules, label = basename(path))
}


#' Apply schema exclusion rules (optional stage 2)
#'
#' Runs after extraction and merge. Reads rules from
#' [mb_exclusion_rules()] (the bundled `exclusion_rules.csv`) and applies those
#' whose `status` you ask for. Default is `status = "default"`.
#'
#' **Timing comes from each rule row** (`onset_order` or `as_of`). A rule
#' never falls back to "at any time": a condition that started before its
#' excluder is never removed because of it. An `as_of` rule with no `as_of` date is skipped with
#' a message.
#'
#' **Actions**
#' \describe{
#'   \item{`drop_condition`}{Remove the target person-row (both routes) when
#'     the excluder is present under the rule's timing. Used for hierarchy
#'     rules (H01, H03-H06), for the sex rules P01 (prostate in women)
#'     and P05 (endometriosis in men), and for P12: asthma is removed when
#'     every asthma diagnosis and every R03 dispensing counted for asthma is
#'     dated before the 6th birthday (RUKS 2024). A child with any such
#'     record on or after it keeps asthma with the onset as extracted, which
#'     can be before 6. P12 **requires** `diagnoses`, `dispensings`,
#'     `person` with `birthdate`, and the route columns; the supplied
#'     records must reproduce the extraction, as for the route rules below.}
#'   \item{`drop_rx_codes`}{Ignore some of the target's dispensings, re-apply
#'     the target's min_prescriptions / window_days to what is left, keep the
#'     diagnosis route, and recompute onset (under the condition's `logic`:
#'     for an AND condition both routes stay required, so losing the
#'     medication route removes the row). An excluder rule ignores the
#'     rule's ATC codes dispensed on or after the excluder's onset. A person
#'     rule ignores them for the persons it names: P03 ignores metformin
#'     (A10BA02) dispensed to a woman before her 40th birthday, judged at
#'     each dispensing from `birthdate`; P07 ignores copd dispensings before
#'     the 30th birthday. **Requires**
#'     `dispensings` and the route columns `icd_date` and `rx_date` on
#'     `long`. Without them the rule is skipped with a message; the whole
#'     condition is never wiped.}
#'   \item{`drop_dx_codes`}{The same for the diagnosis route: ignore the
#'     target's diagnoses dated before an age, take the first diagnosis
#'     that is left as the new `icd_date`, and recompute onset under the
#'     condition's `logic`. Only age rules use it: P06 (copd before 30), P10
#'     (dementia before 60) and P11 (osteoporosis before 50). **Requires** `diagnoses` (the LPR rows, see below),
#'     `person` with `birthdate`, and the route columns. A person whose first
#'     diagnosis was at or after the age is never touched. The same check as
#'     for dispensings applies: the supplied diagnoses must give back the
#'     `icd_date` in `long` and, when `long` has `n_icd`, their number;
#'     otherwise the person is left unchanged with a warning.}
#'   \item{`keep_rx_codes`}{Not implemented. The only such rule (P02) has
#'     status `rejected`.}
#' }
#'
#' **Drug rules on one target add up.** All selected `drop_rx_codes` rules on
#' the same target (for example E10 and E13 on hypertension) are applied
#' together: a dispensing is ignored if any of them ignores it, and the
#' medication route is recomputed once from what is left. The result does not
#' depend on the order of the rules.
#'
#' **A drug rule only moves the medication onset later, or removes it.** If
#' none of the ignored dispensings is on or before the person's current
#' `rx_date`, the route is left exactly as it is (so a statin route that
#' started before IHD is never touched by E01). A route that did not exist is
#' never created. Under OR logic the onset never moves earlier either; under
#' AND it is the later of the two routes, as in [mb_merge_conditions()].
#'
#' **The dispensings must match the extraction.** Before changing a
#' person's route, the function checks that the `dispensings` you supplied
#' reproduce what the extraction saw. Two checks:
#' * recomputed from all of them, the route must give back the `rx_date` in
#'   `long`;
#' * when `long` has the `n_rx` column from [mb_merge_all()], their number
#'   (per person-day when `dedupe_same_day = TRUE`) must equal `n_rx`.
#'
#' A person who fails either check is left unchanged, and a warning says how
#' many there are. The first check sees only dispensings up to `rx_date`. The
#' second is the one that catches dispensings missing or extra AFTER it
#' (another `to`, fewer codes, another `dedupe_same_day`), which would
#' otherwise give a wrong route, or remove a condition, with no warning.
#' Without `n_rx` (a hand-built `long`) only the first check runs, and you
#' must make sure yourself that `dispensings` holds all of the target's codes
#' for exactly the extraction's `from`-`to` window and that `dedupe_same_day`
#' is the value you extracted with. Pass the extraction's `from` and `to`:
#' dispensings outside them are then left out, so a recomputed onset cannot
#' fall outside the window (a windowed prevalence extract would otherwise
#' keep a person on the strength of dispensings after `to`).
#'
#' `n_rx`, `n_icd` and `n_records` in the returned rows are not recomputed:
#' they still count every matching record, including the ones a rule
#' ignored.
#'
#' **Evaluation order**: person rules that drop a whole condition (P01, P05),
#' then P12 (which reads the records as extracted), then all
#' medication-route rules (E rules, P03, P07), then the diagnosis-route age
#' rules (P06, P10, P11), then hierarchy (H) rules.
#' The two route stages work on different columns (`rx_date`, `icd_date`),
#' so their order does not change the result.
#' Excluders are always taken from the input as it came in, before any rule
#' ran: an excluder is never itself reduced by another rule first. An
#' excluder's onset is its `onset_date` in `long` (or in `excluder_onsets`).
#' When `long` comes from a windowed extract (`from`/`to` set to a
#' prevalence window), that is the first record inside the window, not the
#' date the excluder began, so an `onset_order` rule can then miss
#' dispensings that came after an excluder which began before the window.
#'
#' **Statuses** in the bundled table: `default` (P01, P03, E01-E03,
#' E10-E15, H01, and P06, P07 and P12, which act only on the opt-in `copd`
#' and `asthma` subgroups), `prior2016` (H03 only), `sensitivity` (E16, E17,
#' H04, P10, P11), `option` (E18, E19, H06, P05), `dormant` (H02) and
#' `rejected` (P02, H05, P08, P09: decided against and kept for the record;
#' they can never be applied). Asking for a status that does not exist is an error.
#'
#' `status = "prior2016"` selects H03 only: Prior's whole-condition lipid rule
#' (no dyslipidaemia, by either route, while IHD is present at `as_of`). It is
#' **not** a replication of Prior's algorithm. Prior's hypertension pieces are
#' close to E10-E12, which are `default` rules here, and are evaluated with
#' onset order rather than per spell; the distress composite is not in the
#' package. `status = c("default", "prior2016")` runs the defaults with H03 in
#' place of E01 (H03 replaces E01, so E01 is then not applied). H03 needs
#' `as_of`; without it H03 cannot run, so E01 is applied instead and a
#' warning says so.
#'
#' A rule whose input is missing (no `dispensings`, no `diagnoses`, no
#' `person`, no `excluder_onsets` for an ICD-only excluder, no `as_of` for
#' an `as_of` rule) is skipped with a message. A missing input never drops a
#' whole condition.
#'
#' @param long_or_wide Long result (`condition` + `onset_date` columns; ideally
#'   also `icd_date`, `rx_date`, `source` and `n_rx` from [mb_merge_all()] or
#'   [mb_merge_conditions()]) or a
#'   wide result from [mb_to_wide()]. In a wide table only the `Date` columns
#'   are read as conditions; every other column (sex, age, a cohort id) is
#'   passed through untouched. The derived `n_conditions` and `multimorbid`
#'   columns are dropped, because they would be stale: recount with
#'   [mb_count_conditions()]. A data.table is accepted and returned as one.
#'   Every row needs a person id: rows with a missing id are an error.
#' @param dispensings Optional dispensing-level data frame for `drop_rx_codes`
#'   (columns `pnr` / `id_col`, an ATC column, a date column). Collect every
#'   code of each target condition, for the same window (`from` and `to`) as
#'   your extraction. If omitted, every `drop_rx_codes` rule and P12 are
#'   skipped with a message.
#' @param person Optional person table with `id_col` and `sex` (for P01, P03
#'   and P05), and `birthdate` (for the age rules P03, P06, P07 and P10-P12,
#'   which take the age at each dispensing or diagnosis).
#'   An `age_at_dispensing` column is not used: it holds one age per person,
#'   not one per dispensing, and gives a warning.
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
#'   `code_or_condition`, `onset_date`: the first date of each excluder code
#'   (or condition key) per person. Needed for ICD-only excluders that are
#'   not condition keys in `long`: E02 (ischaemic stroke / TIA codes), E03
#'   (I70; I73.1, I73.8, I73.9; I74.3-I74.5), H01 (E84) when
#'   `cystic_fibrosis` is not in `long`,
#'   and the option rules E18 (haematological cancer, C81-C96) and H06
#'   (myelodysplastic syndrome, D46).
#'   ICD codes may be written as in LPR (`DI634`) or without the D and with
#'   or without a dot (`I634`, `I63.4`).
#' @param rules Rule table. Default [mb_exclusion_rules()]. A table you pass
#'   is checked the same way.
#' @param status Character vector of rule statuses to apply. Default
#'   `"default"`. `"prior2016"` adds H03 only (see above). `"dormant"` and
#'   `"option"` rules are off unless named here. `"rejected"` cannot be
#'   named.
#' @param as_of Optional index date: a `Date`, a date-time (taken in its own
#'   time zone) or a `"YYYY-MM-DD"` string. A number such as `2015` is an
#'   error, as for `from` and `to`. Required for rules whose `timing` is
#'   `"as_of"`; those rules are skipped if this is `NULL`.
#' @param codes Code list used to re-apply min_prescriptions / window_days and
#'   to filter target ATC codes for `drop_rx_codes`: anything [mb_codelist()]
#'   accepts (a data frame, a folder of CSVs or one CSV). A folder is read
#'   with every key in it, subgroups included. Default [mb_codelist()].
#'   Pass the code list you extracted with. The default has no subgroup
#'   rows, so when you extracted subgroups (P03 on `diabetes_type2`) pass
#'   `codes`: a drug-rule target that has medication routes in `long` but no
#'   ATC rows in `codes` is skipped with a warning.
#' @param id_col Person id column name.
#' @param atc_col,date_col Column names in `dispensings`.
#' @param from,to The date window of your extraction (inclusive), as a `Date`
#'   or `"YYYY-MM-DD"` string, or `NULL` for no bound. Dispensings outside it
#'   are left out before any route is recomputed. Pass the same values you
#'   extracted with; with `n_rx` in `long`, dispensings outside the
#'   extraction's window make the counts differ, and those persons are left
#'   unchanged with a warning.
#' @param dedupe_same_day Count several same-day dispensings as one when the
#'   medication route is recomputed. Use the value you extracted with
#'   (default `TRUE`, as in the extractors). A different value is caught by
#'   the `n_rx` check when `long` has `n_rx` and the person has same-day
#'   dispensings; without `n_rx` it is not reliably caught.
#' @param quiet Suppress informational messages about skipped rules. Warnings
#'   (unknown sex codes, unknown condition keys in the rules, dispensings or
#'   diagnoses that do not match the extraction) are never suppressed.
#' @param diagnoses Optional diagnosis-level data frame for the
#'   `drop_dx_codes` age rules (P06, P10, P11) and for P12: one row per LPR
#'   diagnosis, with the person id (`id_col`), the code (`dx_code_col`) and
#'   the date (`dx_date_col`). Collect every code of each target condition,
#'   with the same `from`, `to` and diagnosis types (`diag_types`) as your
#'   diagnosis extraction, and pass the same `dedupe_same_day`. Codes may be
#'   in LPR form (`DJ441`) or WHO form. If omitted, every `drop_dx_codes`
#'   rule and P12 are skipped with a message. Added 2026-10-18.
#' @param dx_code_col,dx_date_col Column names in `diagnoses`. The defaults
#'   are those of [mb_extract_diagnosis()] (`C_DIAG`, `D_INDDTO`).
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
#' # Prior's whole-condition lipid rule H03 drops the dyslipidemia row when
#' # both it and IHD started on or before as_of.
#' h03 <- mb_apply_exclusions(long, status = "prior2016",
#'                            as_of = as.Date("2015-01-01"), quiet = TRUE)
#' !("dyslipidemia" %in% h03$condition[h03$pnr == "a"])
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
                                from = NULL,
                                to = NULL,
                                dedupe_same_day = TRUE,
                                quiet = FALSE,
                                diagnoses = NULL,
                                dx_code_col = "C_DIAG",
                                dx_date_col = "D_INDDTO") {
  # diagnoses and its column names come last, after quiet, so that calls
  # written before they were added (2026-10-18) keep working by position.

  mb_check_table(long_or_wide, "long_or_wide")
  if (!id_col %in% names(long_or_wide)) {
    stop("Column '", id_col, "' not found in `long_or_wide`. Present: ",
         paste(names(long_or_wide), collapse = ", "), ". If the person id ",
         "has another name, pass it as id_col = \"...\".", call. = FALSE)
  }
  # A data.table indexes differently from a data frame (df[i, cols] means
  # something else), which used to fail deep inside with "subscript out of
  # bounds". Work on a plain data frame and give a data.table back at the end.
  was_data_table <- inherits(long_or_wide, "data.table")
  long_or_wide <- as.data.frame(long_or_wide)
  # A row without a person id cannot be matched to anyone's excluders or
  # dispensings, and NA ids would match each other as if they were one
  # person. Refuse rather than guess.
  n_na_id <- sum(is.na(long_or_wide[[id_col]]) |
                   !nzchar(trimws(as.character(long_or_wide[[id_col]]))))
  if (n_na_id > 0L) {
    stop(n_na_id, " row(s) have a missing '", id_col, "'. Rows without a ",
         "person id cannot be matched to excluders or dispensings. Remove ",
         "them first, e.g. x <- x[!is.na(x$", id_col, "), ].", call. = FALSE)
  }
  if (!is.logical(dedupe_same_day) || length(dedupe_same_day) != 1L ||
      is.na(dedupe_same_day)) {
    stop("`dedupe_same_day` must be TRUE or FALSE.", call. = FALSE)
  }
  # The extraction's date window. Dispensings outside it are left out before
  # any route is recomputed, so a recomputed onset cannot fall outside the
  # window the extraction used.
  from <- mb_as_bound(from, "from")
  to <- mb_as_bound(to, "to")
  mb_check_window(from, to)

  # Through mb_as_bound(), like from/to: as.Date(2015) is 1975-07-08, which
  # silently switched off every as_of rule, and as.Date() on a date-time
  # works in UTC, moving a Copenhagen midnight to the day before (review
  # code-05, 2026-10-18).
  as_of <- mb_as_bound(as_of, "as_of")

  # A table the caller passes gets the same checks as the bundled one, so a
  # missing column or a misspelt value stops here instead of deep inside.
  rules <- if (is.null(rules)) {
    mb_exclusion_rules()
  } else {
    mb_exclusion_validate_rules(rules, label = "`rules`")
  }
  sel <- mb_exclusion_select(rules, status = status, as_of = as_of)
  rules <- sel$rules
  msgs <- sel$messages
  for (w in sel$warnings) warning(w, call. = FALSE)

  # Inputs are checked once, up front, so a wrong column name is an error
  # with a clear message, not a rule that quietly matches nothing.
  dispensings <- mb_exclusion_check_dispensings(dispensings, id_col,
                                                atc_col, date_col)
  if (!is.null(dispensings)) {
    in_window <- rep(TRUE, nrow(dispensings))
    if (!is.null(from)) in_window <- dispensings[[date_col]] >= from
    if (!is.null(to)) in_window <- in_window & dispensings[[date_col]] <= to
    dispensings <- dispensings[in_window, , drop = FALSE]
  }
  # The same window for diagnoses, so a rebuilt diagnosis onset cannot fall
  # outside it either.
  diagnoses <- mb_exclusion_check_diagnoses(diagnoses, id_col, dx_code_col,
                                            dx_date_col)
  if (!is.null(diagnoses)) {
    in_window <- rep(TRUE, nrow(diagnoses))
    if (!is.null(from)) in_window <- diagnoses[[dx_date_col]] >= from
    if (!is.null(to)) in_window <- in_window & diagnoses[[dx_date_col]] <= to
    diagnoses <- diagnoses[in_window, , drop = FALSE]
  }
  excluder_onsets <- mb_exclusion_check_excluder_onsets(excluder_onsets,
                                                        id_col)
  person <- mb_exclusion_check_person(person, id_col)

  is_long <- all(c("condition", "onset_date") %in% names(long_or_wide))
  long <- if (is_long) {
    mb_exclusions_prepare_long(long_or_wide, id_col)
  } else {
    mb_exclusions_wide_to_long(long_or_wide, id_col)
  }

  # A folder path or a data.table becomes a plain data frame, as in
  # mb_merge_all(); see mb_codes_as_df().
  codes <- mb_codes_as_df(codes)
  if (is.null(codes)) {
    # mb_codelist() reports "Code list OK: ..." as a message; quiet = TRUE
    # promises no informational output, so that one is muffled too.
    load_codes <- function() tryCatch(mb_codelist(), error = function(e) NULL)
    codes <- if (quiet) suppressMessages(load_codes()) else load_codes()
  }

  # A condition key in a rule that the package has never heard of is almost
  # certainly a typo, and such a rule can never fire. Say so out loud.
  mb_exclusion_warn_unknown_keys(rules, codes, long)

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
        "Those persons are treated as neither female nor male, so the ",
        "rules that name a sex (P01, P03, P05) do not apply to them.",
        call. = FALSE
      )
    }
    if (sex_check$n_na > 0L) {
      msgs <- c(msgs, paste0("person table: ", sex_check$n_na,
                             " person(s) with missing sex - treated as ",
                             "unknown (neither female nor male) by person ",
                             "rules."))
    }
  }

  # One row per (rule, target key present in the data).
  expanded <- mb_exclusion_expand_targets(rules, unique(long$condition))
  rules <- expanded$rules
  msgs <- c(msgs, expanded$messages)

  # Excluders are read from the input as it came in, before any rule ran
  # (schema 2.5): an excluder is never reduced by another rule first, so
  # every rule stays independent and reportable on its own.
  excl_source <- long

  # Stage 1: person rules that drop a whole condition (P01, P05). Selected by
  # action, not by "not drop_rx_codes": the diagnosis-route person rules
  # (drop_dx_codes) have a stage of their own.
  # Stage 1b: person rules that drop a whole condition on the age at its
  # last record (P12). They read the record tables, so they get a stage of
  # their own, run before any route rule changes icd_date or rx_date.
  is_last_record <- vapply(rules$person_rule, function(p) {
    pr <- mb_exclusion_parse_person_rule(p)
    !is.null(pr) && identical(pr$age_event, "last_record")
  }, logical(1), USE.NAMES = FALSE)
  stage1 <- rules[rules$kind == "person" & !is_last_record &
                    rules$action %in% c("drop_condition", "keep_rx_codes"), ,
                  drop = FALSE]
  stage1b <- rules[is_last_record, , drop = FALSE]
  # Stage 2: every rule that drops dispensings (E rules, P03, P07),
  # grouped by target so that rules on one target add up instead of
  # overwriting.
  stage2 <- rules[rules$action == "drop_rx_codes", , drop = FALSE]
  # Stage 2b: every rule that drops diagnoses (P06, P10, P11), grouped
  # by target in the same way.
  stage2b <- rules[rules$action == "drop_dx_codes", , drop = FALSE]
  # Stage 3: hierarchy rules.
  stage3 <- rules[rules$kind == "hierarchy", , drop = FALSE]

  for (i in seq_len(nrow(stage1))) {
    res <- mb_exclusion_apply_condition_rule(
      long = long, excl_source = excl_source,
      rule = as.list(stage1[i, , drop = FALSE]), person = person,
      excluder_onsets = excluder_onsets, as_of = as_of, id_col = id_col,
      codes = codes)
    long <- res$long
    msgs <- c(msgs, res$messages)
  }

  for (i in seq_len(nrow(stage1b))) {
    res <- mb_exclusion_drop_last_record(
      long = long, rule = as.list(stage1b[i, , drop = FALSE]),
      diagnoses = diagnoses, dispensings = dispensings, person = person,
      codes = codes, id_col = id_col, atc_col = atc_col,
      date_col = date_col, dx_code_col = dx_code_col,
      dx_date_col = dx_date_col, dedupe_same_day = dedupe_same_day)
    long <- res$long
    msgs <- c(msgs, res$messages)
    for (w in res$warnings) warning(w, call. = FALSE)
  }

  for (target in unique(stage2$target)) {
    res <- mb_exclusion_drop_rx_target(
      long = long, excl_source = excl_source, target = target,
      rules_t = stage2[stage2$target == target, , drop = FALSE],
      dispensings = dispensings, person = person,
      excluder_onsets = excluder_onsets, as_of = as_of, codes = codes,
      id_col = id_col, atc_col = atc_col, date_col = date_col,
      dedupe_same_day = dedupe_same_day, from = from)
    long <- res$long
    msgs <- c(msgs, res$messages)
    for (w in res$warnings) warning(w, call. = FALSE)
  }

  for (target in unique(stage2b$target)) {
    res <- mb_exclusion_drop_dx_target(
      long = long, target = target,
      rules_t = stage2b[stage2b$target == target, , drop = FALSE],
      diagnoses = diagnoses, person = person, codes = codes,
      id_col = id_col, dx_code_col = dx_code_col, dx_date_col = dx_date_col,
      dedupe_same_day = dedupe_same_day)
    long <- res$long
    msgs <- c(msgs, res$messages)
    for (w in res$warnings) warning(w, call. = FALSE)
  }

  for (i in seq_len(nrow(stage3))) {
    res <- mb_exclusion_apply_condition_rule(
      long = long, excl_source = excl_source,
      rule = as.list(stage3[i, , drop = FALSE]), person = person,
      excluder_onsets = excluder_onsets, as_of = as_of, id_col = id_col,
      codes = codes)
    long <- res$long
    msgs <- c(msgs, res$messages)
  }

  if (!quiet) {
    for (m in msgs) message("mb_apply_exclusions: ", m)
  }

  out <- if (!is_long) {
    mb_exclusions_long_to_wide(long, long_or_wide, id_col)
  } else {
    mb_exclusions_restore_long(long, long_or_wide, id_col)
  }
  if (was_data_table) out <- data.table::as.data.table(out)
  out
}


#' Return the caller's long rows for the person-conditions that survived
#'
#' When the input carries the route columns (or no `source` at all), the
#' caller's own rows are returned, with every extra column they carry, and
#' the route fields the drug rules may have rewritten are laid over them.
#' @keywords internal
mb_exclusions_restore_long <- function(long, long_or_wide, id_col) {
  if (all(c("icd_date", "rx_date") %in% names(long_or_wide)) ||
      !"source" %in% names(long_or_wide)) {
    # One text key per person-condition. "\r" (carriage return) separates
    # the two parts because it cannot occur in a person id or a condition
    # key, so two different pairs can never paste to the same key.
    key_new <- paste(long[[id_col]], long$condition, sep = "\r")
    key_old <- paste(long_or_wide[[id_col]], long_or_wide$condition,
                     sep = "\r")
    out <- long_or_wide[key_old %in% key_new, , drop = FALSE]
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
}


# 2. Rule table: vocabulary, validation, selection ----

# The only values the engine understands. Anything else in the table is an
# error, because before 2026-10-18 a misspelt value made the rule silently do
# nothing.
MB_EXCLUSION_KINDS    <- c("person", "ambiguous_drug", "hierarchy")
# drop_dx_codes was added on 2026-10-18 for the age rules on diagnoses
# (research draft N02, N03, N22, N23).
MB_EXCLUSION_ACTIONS  <- c("drop_condition", "drop_rx_codes", "drop_dx_codes",
                           "keep_rx_codes")
MB_EXCLUSION_TIMINGS  <- c("onset_order", "as_of")
MB_EXCLUSION_STATUSES <- c("default", "option", "sensitivity", "prior2016",
                           "dormant", "rejected")


#' Check a rule table and fill optional columns
#'
#' Stops with one message that lists every problem found, naming the rule.
#' @param rules Data frame of rules.
#' @param label Where the table came from, for the error message.
#' @return The table with optional columns added and types normalised.
#' @keywords internal
mb_exclusion_validate_rules <- function(rules, label = "rules") {
  if (!is.data.frame(rules)) {
    stop(label, " must be a data frame of exclusion rules.", call. = FALSE)
  }
  required <- c("rule_id", "kind", "target", "action", "status", "timing")
  missing <- setdiff(required, names(rules))
  if (length(missing)) {
    stop(label, " is missing column(s): ", paste(missing, collapse = ", "),
         ". Required: ", paste(required, collapse = ", "), ".", call. = FALSE)
  }
  # Optional columns: blank when absent, so the engine can read them without
  # checking first.
  for (nm in c("target_atc", "excluder_condition", "excluder_icd",
               "person_rule", "excluder_window_days", "replaces")) {
    if (!nm %in% names(rules)) rules[[nm]] <- NA
  }
  chr_cols <- c("rule_id", "kind", "target", "action", "status", "timing",
                "target_atc", "excluder_condition", "excluder_icd",
                "person_rule", "replaces")
  for (nm in chr_cols) {
    v <- trimws(as.character(rules[[nm]]))
    v[!is.na(v) & !nzchar(v)] <- NA
    rules[[nm]] <- v
  }

  problems <- character(0)
  rid <- ifelse(is.na(rules$rule_id), "<no rule_id>", rules$rule_id)
  # add() records one problem per kind of mistake, naming the rules. `<<-`
  # appends to `problems` above, so all problems are reported together at
  # the end instead of stopping at the first.
  add <- function(bad, what) {
    if (any(bad)) {
      problems <<- c(problems, paste0(what, ": ",
                                      paste(unique(rid[bad]), collapse = ", ")))
    }
  }

  add(is.na(rules$rule_id), "rule_id is blank")
  dup <- unique(rules$rule_id[duplicated(rules$rule_id) &
                                !is.na(rules$rule_id)])
  if (length(dup)) {
    problems <- c(problems, paste0("rule_id is not unique: ",
                                   paste(dup, collapse = ", ")))
  }
  add(is.na(rules$target), "target is blank")
  add(!rules$kind %in% MB_EXCLUSION_KINDS,
      paste0("kind must be one of ", paste(MB_EXCLUSION_KINDS, collapse = ", ")))
  add(!rules$action %in% MB_EXCLUSION_ACTIONS,
      paste0("action must be one of ",
             paste(MB_EXCLUSION_ACTIONS, collapse = ", ")))
  add(!rules$status %in% MB_EXCLUSION_STATUSES,
      paste0("status must be one of ",
             paste(MB_EXCLUSION_STATUSES, collapse = ", ")))
  add(rules$kind %in% "ambiguous_drug" & !rules$action %in% "drop_rx_codes",
      "an ambiguous_drug rule must have action drop_rx_codes")
  add(rules$kind %in% "hierarchy" & !rules$action %in% "drop_condition",
      "a hierarchy rule must have action drop_condition")

  has_excluder <- !is.na(rules$excluder_condition) | !is.na(rules$excluder_icd)
  has_person <- !is.na(rules$person_rule)
  add(!has_excluder & !has_person,
      "rule has neither an excluder (excluder_condition / excluder_icd) nor a person_rule")
  # Timing decides when an excluder counts, so a rule with an excluder needs
  # one. A person-only rule (P01, P03) has no excluder and no timing.
  add(has_excluder & !rules$timing %in% MB_EXCLUSION_TIMINGS,
      "timing must be onset_order or as_of (there is no ever_ever)")
  add(!is.na(rules$timing) & !rules$timing %in% MB_EXCLUSION_TIMINGS,
      "timing must be onset_order or as_of (there is no ever_ever)")

  # A person_rule the engine can read must fit the rule's action: an age on
  # the dispensing date only means something to a drug rule, an age on the
  # diagnosis date only to a diagnosis rule, and a whole condition has no
  # single date to take an age at. Text the engine cannot read at all (a
  # pregnancy window, say) is allowed: such a rule is skipped with a message.
  parsed <- lapply(rules$person_rule, function(p) {
    if (is.na(p)) NULL else mb_exclusion_parse_person_rule(p)
  })
  age_event <- vapply(parsed, function(p) {
    if (is.null(p)) NA_character_ else p$age_event
  }, character(1))
  add(age_event %in% "dispensing" & !rules$action %in% "drop_rx_codes",
      "age_at_dispensing in person_rule needs action drop_rx_codes")
  add(age_event %in% "diagnosis" & !rules$action %in% "drop_dx_codes",
      "age_at_diagnosis in person_rule needs action drop_dx_codes")
  # The age at the last record removes a whole condition (P12), so it fits
  # only a person rule that drops the condition and has no excluder.
  add(age_event %in% "last_record" &
        (!rules$action %in% "drop_condition" | !rules$kind %in% "person" |
           has_excluder),
      paste0("age_at_last_record in person_rule needs a person rule with ",
             "action drop_condition and no excluder"))
  # drop_dx_codes is built for age rules only (2026-10-18); an excluder-based
  # diagnosis rule would need its own timing logic, which no rule needs yet.
  add(rules$action %in% "drop_dx_codes" &
        (!rules$kind %in% "person" | has_excluder |
           !age_event %in% "diagnosis"),
      paste0("action drop_dx_codes is only for a person rule with ",
             "'age_at_diagnosis < N' and no excluder"))

  win_raw <- trimws(as.character(rules$excluder_window_days))
  win_raw[!is.na(win_raw) & !nzchar(win_raw)] <- NA
  win <- suppressWarnings(as.integer(win_raw))
  add(!is.na(win_raw) & (is.na(win) | win < 0L),
      "excluder_window_days must be a whole number of days >= 0, or blank")
  rules$excluder_window_days <- win

  if (length(problems)) {
    stop(label, " has invalid exclusion rule(s):\n  - ",
         paste(unique(problems), collapse = "\n  - "), call. = FALSE)
  }

  # A replaces= entry that names no rule is a typo, but the rule itself still
  # works, so this is a warning.
  rep_ids <- unlist(lapply(rules$replaces, mb_exclusion_tokens),
                    use.names = FALSE)
  unknown_rep <- setdiff(rep_ids, rules$rule_id)
  if (length(unknown_rep)) {
    warning(label, ": column 'replaces' names rule(s) not in the table: ",
            paste(unknown_rep, collapse = ", "), ".", call. = FALSE)
  }
  rules
}


#' Keep the rules whose status was asked for
#'
#' An unknown status is an error: before 2026-10-18 `status = "defualt"`
#' selected no rules and said nothing. `rejected` rules can never be applied.
#' When a selected rule `replaces` another selected rule, the replaced one is
#' dropped with a message, but only if the replacing rule can run. An `as_of`
#' rule cannot run without `as_of`; before 2026-10-18 H03 still removed E01
#' then, so `status = c("default", "prior2016")` without `as_of` applied
#' neither lipid rule. Now the replaced rule stays, with a warning.
#' @param as_of The `as_of` date passed to [mb_apply_exclusions()], or NULL.
#' @return list(rules, messages, warnings)
#' @keywords internal
mb_exclusion_select <- function(rules, status = "default", as_of = NULL) {
  status <- as.character(status)
  if (!length(status) || any(is.na(status) | !nzchar(status))) {
    stop("`status` must be a non-empty character vector.", call. = FALSE)
  }
  unknown <- setdiff(status, MB_EXCLUSION_STATUSES)
  if (length(unknown)) {
    stop("Unknown rule status: ", paste0("'", unknown, "'", collapse = ", "),
         ". Use one or more of: ",
         paste(setdiff(MB_EXCLUSION_STATUSES, "rejected"), collapse = ", "),
         ".", call. = FALSE)
  }
  if ("rejected" %in% status) {
    stop("status 'rejected' cannot be applied: those rules were decided ",
         "against and are kept in the table only so the decision is on ",
         "record (see their rationale).", call. = FALSE)
  }
  rules <- rules[rules$status %in% status, , drop = FALSE]

  # Collect every replaced rule first, then drop them in one step, so the
  # result does not depend on the order of the rows.
  messages <- character(0)
  warnings <- character(0)
  replaced_all <- character(0)
  for (i in seq_len(nrow(rules))) {
    replaced <- intersect(mb_exclusion_tokens(rules$replaces[i]),
                          rules$rule_id)
    if (!length(replaced)) next
    if (identical(rules$timing[i], "as_of") && is.null(as_of)) {
      warnings <- c(warnings, paste0(
        "mb_apply_exclusions: rule ", rules$rule_id[i], " replaces ",
        paste(replaced, collapse = ", "), ", but it needs `as_of` and none ",
        "was given, so it cannot run. ", paste(replaced, collapse = ", "),
        " is applied instead. Pass as_of = <date> to use ",
        rules$rule_id[i], "."))
      next
    }
    for (r in replaced) {
      messages <- c(messages, paste0("rule ", r, " not applied: ",
                                     rules$rule_id[i], " replaces it and ",
                                     "both were selected."))
    }
    replaced_all <- c(replaced_all, replaced)
  }
  rules <- rules[!rules$rule_id %in% replaced_all, , drop = FALSE]
  list(rules = rules, messages = messages, warnings = warnings)
}


#' One row per (rule, target key present in the data)
#'
#' A rule may name several targets (`diabetes; diabetes_type2`). It is applied
#' to each one that is in the data, and skipped with one message when none is.
#' @return list(rules, messages)
#' @keywords internal
mb_exclusion_expand_targets <- function(rules, present) {
  messages <- character(0)
  parts <- list()
  for (i in seq_len(nrow(rules))) {
    targets <- mb_exclusion_tokens(rules$target[i])
    here <- intersect(targets, present)
    rid <- rules$rule_id[i]
    if (!length(here)) {
      messages <- c(messages, if (length(targets) == 1L) {
        paste0("rule ", rid, ": target '", targets, "' not in data - skipped.")
      } else {
        paste0("rule ", rid, ": none of its targets (",
               paste(targets, collapse = ", "),
               ") is in the data - skipped.")
      })
      next
    }
    one <- rules[rep(i, length(here)), , drop = FALSE]
    one$target <- here
    parts[[length(parts) + 1L]] <- one
  }
  out <- if (length(parts)) do.call(rbind, parts) else rules[0, , drop = FALSE]
  rownames(out) <- NULL
  list(rules = out, messages = messages)
}


#' Warn about condition keys in the selected rules that exist nowhere
#'
#' Known keys are the bundled code-list files, the conditions in `codes`,
#' and the conditions in the data.
#' @keywords internal
mb_exclusion_warn_unknown_keys <- function(rules, codes, long) {
  if (!nrow(rules)) return(invisible(NULL))
  bundled <- tryCatch(
    sub("\\.csv$", "", list.files(mb_bundled_codelist_dir(),
                                  pattern = "\\.csv$")),
    error = function(e) character(0))
  known <- unique(c(bundled, as.character(codes$condition),
                    as.character(long$condition)))
  for (i in seq_len(nrow(rules))) {
    keys <- c(mb_exclusion_tokens(rules$target[i]),
              mb_exclusion_tokens(rules$excluder_condition[i]))
    unknown <- setdiff(keys, known)
    if (length(unknown)) {
      warning("mb_apply_exclusions: rule ", rules$rule_id[i], " names ",
              paste0("'", unknown, "'", collapse = ", "),
              ", which is not a condition key in the package, in `codes` ",
              "or in your data. Check the spelling in the rules table; as ",
              "written, that part of the rule can never match anyone.",
              call. = FALSE)
    }
  }
  invisible(NULL)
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


# 3. Whole-condition rules (drop_condition) ----

#' Apply one person or hierarchy rule that is not a drug rule
#' @return list(long, messages)
#' @keywords internal
mb_exclusion_apply_condition_rule <- function(long, excl_source, rule, person,
                                              excluder_onsets, as_of, id_col,
                                              codes = NULL) {
  rid <- rule$rule_id
  if (identical(rule$action, "keep_rx_codes")) {
    return(list(long = long, messages = paste0(
      "rule ", rid, ": action keep_rx_codes is not implemented - skipped.")))
  }
  mb_exclusion_drop_condition(long = long, excl_source = excl_source,
                              rule = rule, person = person,
                              excluder_onsets = excluder_onsets,
                              as_of = as_of, id_col = id_col, codes = codes)
}


#' drop_condition: remove target person-rows when excluder / person rule hits
#' @return list(long, messages)
#' @keywords internal
mb_exclusion_drop_condition <- function(long, excl_source, rule, person,
                                        excluder_onsets, as_of, id_col,
                                        codes = NULL) {
  rid <- rule$rule_id
  messages <- character(0)
  targets <- long[long$condition == rule$target, , drop = FALSE]
  if (!nrow(targets)) {
    return(list(long = long, messages = messages))
  }

  if (!is.na(rule$person_rule)) {
    pr <- mb_exclusion_parse_person_rule(rule$person_rule)
    if (is.null(pr) || !is.na(pr$age_below) || is.na(pr$sex)) {
      # An age rule needs a date to take the age at; a whole condition has no
      # single such date, so only a sex rule is allowed here.
      return(list(long = long, messages = paste0(
        "rule ", rid, ": person_rule '", rule$person_rule, "' cannot be ",
        "used to drop a whole condition (only 'sex == female' or 'sex == ",
        "male' can) - skipped.")))
    }
    if (is.null(person) || !"sex" %in% names(person)) {
      return(list(long = long, messages = paste0(
        "rule ", rid, ": needs `person` with a sex column - skipped.")))
    }
    hit_ids <- mb_exclusion_sex_ids(person, id_col, pr$sex)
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

  timing <- rule$timing
  if (identical(timing, "as_of") && is.null(as_of)) {
    return(list(long = long, messages = paste0(
      "rule ", rid, ": timing is as_of but as_of is NULL - skipped ",
      "(it never falls back to \"at any time\").")))
  }

  excl <- mb_exclusion_excluder_onsets(excl_source, rule, excluder_onsets,
                                       id_col)
  if (identical(excl$status, "missing")) {
    return(list(long = long, messages = paste0("rule ", rid, ": ",
                                               excl$message)))
  }
  if (!nrow(excl$onsets)) {
    return(list(long = long, messages = paste0(
      "rule ", rid, ": ", mb_exclusion_no_excluder(rule, excl_source,
                                                    excluder_onsets, codes))))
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


#' Which target persons fail the timing check against excluder onsets
#' @keywords internal
mb_exclusion_timing_hits <- function(target_ids, target_onset, excl,
                                     timing, as_of, id_col) {
  target_ids <- as.character(target_ids)
  target_onset <- as.Date(target_onset)
  first <- mb_exclusion_first_onset(excl, id_col)
  e_onset <- first$onset_date[match(target_ids, first[[id_col]])]
  hit <- !is.na(e_onset) & !is.na(target_onset)

  # onset_order: the excluder started on or before the target, so the target
  # was never independent evidence. as_of: both present on the index date.
  # The validator guarantees timing is one of the two.
  drop <- if (identical(timing, "as_of")) {
    hit & e_onset <= as_of & target_onset <= as_of
  } else {
    hit & e_onset <= target_onset
  }
  unique(target_ids[drop])
}


# 3b. Whole-condition age rule on the last record (age_at_last_record) ----

#' Drop a condition when every one of its records is before an age
#'
#' Added 2026-12-17 for P12, the RUKS 2024 asthma rule: children who were
#' under six at every hospital contact and every dispensing are left out.
#' A person keeps the condition, with the onset as extracted, if ANY of the
#' target's diagnoses or dispensings is dated on or after the birthday. Any
#' single dispensing counts, not only a qualifying run, because RUKS counts
#' contacts and dispensings, not routes. Unlike the route rules (P06-P11)
#' it never moves an onset, so the onset of a child who keeps asthma can be
#' before the age.
#'
#' A person can only have every record before the birthday if both routes
#' began before it, so only those persons are read. "Every record" can only
#' be judged from all of them, so the supplied rows must reproduce the
#' extraction, as for the route rules: the first diagnosis must equal
#' icd_date, the route rebuilt from the dispensings must equal rx_date, and
#' when `long` has n_icd / n_rx (from mb_merge_all()) the numbers must match.
#' A person who fails is left unchanged and counted in one warning: a
#' missing record must never remove a condition.
#' @return list(long, messages, warnings)
#' @keywords internal
mb_exclusion_drop_last_record <- function(long, rule, diagnoses, dispensings,
                                          person, codes, id_col, atc_col,
                                          date_col, dx_code_col, dx_date_col,
                                          dedupe_same_day) {
  rid <- rule$rule_id
  target <- rule$target
  done <- function(messages = character(0), warnings = character(0)) {
    list(long = long, messages = messages, warnings = warnings)
  }
  skip <- function(reason) done(messages = paste0("rule ", rid, ": ", reason))

  trow <- long[long$condition == target, , drop = FALSE]
  if (!nrow(trow)) return(done())
  pr <- mb_exclusion_parse_person_rule(rule$person_rule)
  needs_sex <- !is.na(pr$sex)
  if (is.null(person) || !"birthdate" %in% names(person) ||
      (needs_sex && !"sex" %in% names(person))) {
    return(skip(paste0("needs `person` with ", if (needs_sex) "sex and ",
                       "birthdate - skipped.")))
  }
  if (!all(c("icd_date", "rx_date") %in% names(long))) {
    return(skip(paste0("long table needs icd_date and rx_date (from ",
                       "mb_merge_conditions) - skipped.")))
  }
  if (is.null(codes)) {
    return(skip("no code list available to match the records - skipped."))
  }
  tc <- codes[codes$condition == target, , drop = FALSE]
  dx_codes <- tc[toupper(tc$vocab_id) == "ICD10", , drop = FALSE]
  rx_codes <- tc[toupper(tc$vocab_id) == "ATC", , drop = FALSE]
  if (!nrow(dx_codes) && !nrow(rx_codes)) {
    return(done(warnings = paste0(
      "mb_apply_exclusions: rule ", rid, ": no rows for '", target, "' in ",
      "the code list - skipped. Pass the code list you extracted with as ",
      "`codes` (for a subgroup such as asthma, e.g. codes = ",
      "mb_codelist(subgroups = \"asthma\")).")))
  }
  # Both tables are needed to know that no record came after the age.
  missing_in <- c(if (nrow(dx_codes) && is.null(diagnoses)) "diagnoses",
                  if (nrow(rx_codes) && is.null(dispensings)) "dispensings")
  if (length(missing_in)) {
    return(skip(paste0("needs ", paste(missing_in, collapse = " and "),
                       " to see every record of '", target, "' - skipped ",
                       "(nobody is removed).")))
  }

  t_id <- as.character(trow[[id_col]])
  pid <- as.character(person[[id_col]])
  named <- if (needs_sex) mb_exclusion_sex_ids(person, id_col, pr$sex) else pid
  # "Before age N" means dated before the Nth birthday, as for P03.
  cut_t <- mb_exclusion_birthday(person$birthdate[match(t_id, pid)],
                                 pr$age_below)
  could <- t_id %in% named & !is.na(cut_t) &
    (is.na(trow$icd_date) | trow$icd_date < cut_t) &
    (is.na(trow$rx_date) | trow$rx_date < cut_t)
  ids <- unique(t_id[could])
  if (!length(ids)) return(done())
  cut <- cut_t[match(ids, t_id)]
  old_icd <- trow$icd_date[match(ids, t_id)]
  old_rx <- trow$rx_date[match(ids, t_id)]

  # Per person: a record on or after the birthday, whether the supplied rows
  # reproduce the extraction, and why not.
  later <- rep(FALSE, length(ids))
  reproduced <- rep(TRUE, length(ids))
  n_count <- 0L
  same_date <- function(a, b) {
    (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
  }
  count_ok <- function(x, date_name, n_col) {
    if (!n_col %in% names(trow)) return(rep(TRUE, length(ids)))
    x <- x[, c(id_col, date_name), drop = FALSE]
    if (dedupe_same_day) x <- unique(x)
    n_new <- as.integer(table(factor(as.character(x[[id_col]]), levels = ids)))
    n_old <- trow[[n_col]][match(ids, t_id)]
    is.na(n_old) | n_old == n_new
  }

  if (nrow(dx_codes)) {
    d <- diagnoses[as.character(diagnoses[[id_col]]) %in% ids,
                   c(id_col, dx_code_col, dx_date_col), drop = FALSE]
    excl <- !is.na(dx_codes$exclude) & as.logical(dx_codes$exclude)
    code_norm <- mb_normalize_icd10(d[[dx_code_col]])
    inc_pats <- mb_normalize_icd10(dx_codes$code[!excl])
    exc_pats <- mb_normalize_icd10(dx_codes$code[excl])
    d <- d[mb_exclusion_match_atc(code_norm, inc_pats) &
             !mb_exclusion_match_atc(code_norm, exc_pats), , drop = FALSE]
    d_id <- as.character(d[[id_col]])
    later <- later | ids %in% d_id[d[[dx_date_col]] >= cut[match(d_id, ids)]]
    d <- d[order(d_id, d[[dx_date_col]], method = "radix"), , drop = FALSE]
    first <- d[!duplicated(as.character(d[[id_col]])), , drop = FALSE]
    full_icd <- first[[dx_date_col]][match(ids, as.character(first[[id_col]]))]
    ok_n <- count_ok(d, dx_date_col, "n_icd")
    n_count <- n_count + sum(!ok_n)
    reproduced <- reproduced & same_date(full_icd, old_icd) & ok_n
  }

  if (nrow(rx_codes)) {
    disp <- dispensings[as.character(dispensings[[id_col]]) %in% ids,
                        c(id_col, atc_col, date_col), drop = FALSE]
    excl <- !is.na(rx_codes$exclude) & as.logical(rx_codes$exclude)
    inc_pats <- mb_exclusion_atc_patterns(rx_codes$code[!excl])
    exc_pats <- mb_exclusion_atc_patterns(rx_codes$code[excl])
    disp <- disp[mb_exclusion_match_atc(disp[[atc_col]], inc_pats) &
                   !mb_exclusion_match_atc(disp[[atc_col]], exc_pats), ,
                 drop = FALSE]
    r_id <- as.character(disp[[id_col]])
    later <- later | ids %in% r_id[disp[[date_col]] >= cut[match(r_id, ids)]]
    # The prescription rule as the extraction applied it, read as in
    # mb_exclusion_drop_rx_target().
    min_rx <- unique(rx_codes$min_prescriptions[
      !is.na(rx_codes$min_prescriptions)])
    win <- unique(rx_codes$window_days[!is.na(rx_codes$window_days)])
    full_rx <- mb_exclusion_rx_onsets(
      disp, ids, id_col, atc_col, date_col,
      min_prescriptions = if (length(min_rx)) as.integer(min_rx[1]) else 2L,
      window_days = if (length(win)) as.integer(win[1]) else NA_integer_,
      dedupe_same_day = dedupe_same_day)
    ok_n <- count_ok(disp, date_col, "n_rx")
    n_count <- n_count + sum(!ok_n)
    reproduced <- reproduced & same_date(full_rx, old_rx) & ok_n
  }

  warnings <- character(0)
  if (any(!reproduced)) {
    warnings <- paste0(
      "mb_apply_exclusions: for ", sum(!reproduced), " person(s) with '",
      target, "' whose records all came before the age in rule ", rid,
      ", the diagnoses or dispensings you supplied do not reproduce the ",
      "extraction", if (n_count) paste0(" (", n_count, " count(s) differ ",
                                        "from n_icd or n_rx)"),
      ", so the rule was not applied to them and their rows are unchanged. ",
      "Pass every code of '", target, "' for the extraction's `from` and ",
      "`to`, with the `dedupe_same_day` you extracted with.")
  }
  drop_ids <- ids[reproduced & !later]
  if (!length(drop_ids)) return(done(warnings = warnings))
  long <- long[!(long$condition == target &
                   as.character(long[[id_col]]) %in% drop_ids), , drop = FALSE]
  done(messages = paste0("rule ", rid, ": dropped ", length(drop_ids),
                         " person-row(s) of '", target, "' (every record ",
                         "before age ", pr$age_below, ")."),
       warnings = warnings)
}


# 4. Medication-route rules (drop_rx_codes) ----

#' Apply every drop_rx_codes rule on one target together
#'
#' Builds the target's dispensings once, marks a dispensing as ignored when
#' ANY applicable rule ignores it, and recomputes the medication onset once
#' for the persons whose route can change. Rules therefore add up, and the
#' result does not depend on their order.
#'
#' A route can only move later or disappear, never earlier, and is left alone
#' when no ignored dispensing falls on or before its current rx_date (removing
#' dispensings after the onset cannot change the first qualifying run).
#'
#' Before a route is changed, the supplied dispensings must reproduce the
#' extraction: the route recomputed from all of them must give back rx_date,
#' and, when `long` has the `n_rx` column from mb_merge_all(), their number
#' must equal n_rx. The second check is what catches dispensings that are
#' missing or extra AFTER rx_date (a different `to`, fewer codes, another
#' dedupe_same_day): the first check alone cannot see them, and the
#' recomputed route would then be wrong.
#'
#' The condition's `logic` is respected. Under OR the onset is the earlier
#' of the two routes and the row survives on its diagnosis alone. Under AND
#' both routes are required, so the onset is the later of the two and a row
#' whose medication route is removed is removed with it.
#' @return list(long, messages, warnings)
#' @keywords internal
mb_exclusion_drop_rx_target <- function(long, excl_source, target, rules_t,
                                        dispensings, person, excluder_onsets,
                                        as_of, codes, id_col, atc_col,
                                        date_col, dedupe_same_day,
                                        from = NULL) {
  rids <- rules_t$rule_id
  skip_all <- function(reason, warn = FALSE) {
    text <- paste0("rule ", rids, " (drop_rx_codes): ", reason)
    list(long = long,
         warnings = if (warn) paste0("mb_apply_exclusions: ",
                                     paste(text, collapse = " ")) else
                                       character(0),
         messages = if (warn) character(0) else text)
  }

  if (is.null(dispensings)) {
    return(skip_all(paste0("dispensings not supplied - skipped (diagnosis ",
                           "route left intact; whole condition is not ",
                           "dropped).")))
  }
  if (!all(c("icd_date", "rx_date") %in% names(long))) {
    return(skip_all(paste0("long table needs icd_date and rx_date (from ",
                           "mb_merge_conditions) so the diagnosis route can ",
                           "be kept - skipped.")))
  }
  if (is.null(codes)) {
    return(skip_all("no code list available to re-apply min_prescriptions - skipped."))
  }
  target_codes <- codes[codes$condition == target &
                          toupper(codes$vocab_id) == "ATC", , drop = FALSE]
  trow <- long[long$condition == target, , drop = FALSE]
  if (!nrow(target_codes)) {
    # A medication route in the data but no ATC rows to rebuild it from
    # almost always means the wrong code list: diabetes_type2 was extracted
    # with mb_codelist(subgroups = ...) but `codes` was left at its default,
    # which has no subgroup rows. A default rule switched off that way is
    # worth a warning, not a message that quiet = TRUE hides.
    has_rx_route <- any(!is.na(trow$rx_date))
    return(skip_all(paste0(
      "no ATC rows for '", target, "' in the code list - skipped.",
      if (has_rx_route) paste0(
        " '", target, "' has medication routes in your data, so pass the ",
        "code list you extracted with as `codes` (for a subgroup such as ",
        "diabetes_type2, e.g. codes = mb_codelist(subgroups = ",
        "\"diabetes_type2\")).")),
      warn = has_rx_route))
  }
  logic <- tryCatch(mb_condition_logic(codes, target),
                    error = function(e) "OR")

  # The prescription rule of the target, as the extraction applied it.
  min_rx <- unique(target_codes$min_prescriptions[
    !is.na(target_codes$min_prescriptions)])
  win <- unique(target_codes$window_days[!is.na(target_codes$window_days)])
  min_prescriptions <- if (length(min_rx)) as.integer(min_rx[1]) else 2L
  window_days <- if (length(win)) as.integer(win[1]) else NA_integer_

  # The target's dispensings: persons who have the target, codes the target's
  # list includes and does not exclude. Built once for all rules.
  disp <- dispensings[dispensings[[id_col]] %in% trow[[id_col]],
                      c(id_col, atc_col, date_col), drop = FALSE]
  excl_flag <- !is.na(target_codes$exclude) & as.logical(target_codes$exclude)
  include_pats <- mb_exclusion_atc_patterns(target_codes$code[!excl_flag])
  exclude_pats <- mb_exclusion_atc_patterns(target_codes$code[excl_flag])
  disp <- disp[mb_exclusion_match_atc(disp[[atc_col]], include_pats) &
                 !mb_exclusion_match_atc(disp[[atc_col]], exclude_pats), ,
               drop = FALSE]
  rownames(disp) <- NULL

  messages <- character(0)
  ignore <- rep(FALSE, nrow(disp))
  ignored_by <- list()
  cand <- character(0)
  for (i in seq_len(nrow(rules_t))) {
    res <- mb_exclusion_rx_ignore(
      rule = as.list(rules_t[i, , drop = FALSE]), disp = disp, trow = trow,
      excl_source = excl_source, person = person,
      excluder_onsets = excluder_onsets, as_of = as_of, id_col = id_col,
      atc_col = atc_col, date_col = date_col, codes = codes, from = from)
    messages <- c(messages, res$message)
    if (!is.null(res$ignore)) {
      ignore <- ignore | res$ignore
      ignored_by[[rids[i]]] <- res$ignore
      cand <- union(cand, res$cand)
    }
  }

  # A person the rules could change, with a medication route, but with none
  # of the target's dispensings in `dispensings`, cannot be checked at all.
  # Such a row is left as it is and counted in the warning below, instead of
  # having its route silently kept or silently removed.
  with_rx <- trow[[id_col]][!is.na(trow$rx_date)]
  no_disp <- setdiff(intersect(cand, with_rx), disp[[id_col]])

  # Only a person with an ignored dispensing on or before the current rx_date
  # can change: dispensings after the onset are not part of the first
  # qualifying run. This also means a route that began before the excluder is
  # never touched, and a person with no medication route never gets one.
  ign <- disp[ignore, c(id_col, date_col), drop = FALSE]
  # method = "radix": the default sort of character ids follows the locale
  # and is many times slower on millions of rows; any fixed order will do.
  ign <- ign[order(ign[[id_col]], ign[[date_col]], method = "radix"), ,
             drop = FALSE]
  ign <- ign[!duplicated(ign[[id_col]]), , drop = FALSE]
  old_at_ign <- trow$rx_date[match(ign[[id_col]], trow[[id_col]])]
  recompute <- !is.na(old_at_ign) & ign[[date_col]] <= old_at_ign
  ids <- union(ign[[id_col]][recompute], no_disp)
  if (!length(ids)) {
    return(list(long = long, messages = messages, warnings = character(0)))
  }

  in_ids <- disp[[id_col]] %in% ids
  old_rx <- trow$rx_date[match(ids, trow[[id_col]])]
  # Recomputed from ALL supplied dispensings, this must give back rx_date.
  # If it does not, the dispensings do not match the extraction, and a
  # recomputed route could be wrong in either direction.
  full_rx <- mb_exclusion_rx_onsets(disp[in_ids, , drop = FALSE], ids,
                                    id_col, atc_col, date_col,
                                    min_prescriptions, window_days,
                                    dedupe_same_day)
  new_rx <- mb_exclusion_rx_onsets(disp[in_ids & !ignore, , drop = FALSE], ids,
                                   id_col, atc_col, date_col,
                                   min_prescriptions, window_days,
                                   dedupe_same_day)

  reproduced <- !is.na(full_rx) & full_rx == old_rx
  # The rx_date check only sees dispensings up to rx_date. n_rx (from
  # mb_merge_all()) counts all of the target's dispensings in the
  # extraction, so comparing it also catches dispensings missing or extra
  # after rx_date. A table without n_rx gets only the rx_date check.
  count_differs <- rep(FALSE, length(ids))
  if ("n_rx" %in% names(trow)) {
    old_n <- trow$n_rx[match(ids, trow[[id_col]])]
    supplied <- disp[in_ids, c(id_col, date_col), drop = FALSE]
    if (dedupe_same_day) supplied <- unique(supplied)
    new_n <- as.integer(table(factor(supplied[[id_col]], levels = ids)))
    count_differs <- !is.na(old_n) & old_n != new_n
    reproduced <- reproduced & !count_differs
  }

  warnings <- character(0)
  if (any(!reproduced)) {
    n_none <- sum(ids[!reproduced] %in% no_disp)
    n_count <- sum(count_differs)
    detail <- c(if (n_none) paste0(n_none, " with none of its dispensings"),
                if (n_count) paste0(n_count, " whose number of dispensings ",
                                    "differs from n_rx"))
    warnings <- paste0(
      "mb_apply_exclusions: for ", sum(!reproduced), " person(s) with '",
      target, "', the dispensings you supplied do not reproduce the ",
      "extraction",
      if (length(detail)) paste0(" (", paste(detail, collapse = "; "), ")"),
      ", so drug rule(s) ", paste(names(ignored_by), collapse = ", "),
      " were not applied to them and their rows are unchanged. This happens ",
      "when `dispensings` covers another period than the extraction (pass ",
      "the extraction's `from` and `to`), holds fewer codes, or when ",
      "`dedupe_same_day` differs from the one you extracted with.")
  }
  ids <- ids[reproduced]
  old_rx <- old_rx[reproduced]
  new_rx <- new_rx[reproduced]

  # Ignoring dispensings can only move the first qualifying run later or
  # remove it. The clamp states that invariant in code; with a reproduced
  # route it never changes anything.
  earlier <- !is.na(new_rx) & new_rx < old_rx
  new_rx[earlier] <- old_rx[earlier]

  changed <- is.na(new_rx) | new_rx != old_rx
  ids <- ids[changed]
  new_rx <- new_rx[changed]
  if (!length(ids)) {
    return(list(long = long, messages = messages, warnings = warnings))
  }

  rows <- which(long$condition == target & long[[id_col]] %in% ids)
  nr <- new_rx[match(long[[id_col]][rows], ids)]
  icd <- long$icd_date[rows]
  long$rx_date[rows] <- nr
  if (identical(logic, "AND")) {
    # Both routes required: the onset is when the later one is met, and
    # without a medication route the condition is not met at all.
    onset <- as.Date(ifelse(is.na(icd) | is.na(nr), NA,
                            pmax(icd, nr)), origin = "1970-01-01")
  } else {
    onset <- suppressWarnings(pmin(icd, nr, na.rm = TRUE))
  }
  long$onset_date[rows] <- onset
  if ("source" %in% names(long)) {
    long$source[rows] <- ifelse(is.na(nr), "diagnosis",
                                ifelse(is.na(icd), "medication", "both"))
  }
  gone <- rows[is.na(onset)]
  if (length(gone)) long <- long[-gone, , drop = FALSE]

  # Name only the rules that ignored a dispensing of someone who changed.
  used <- names(ignored_by)[vapply(ignored_by, function(x) {
    any(x & disp[[id_col]] %in% ids)
  }, logical(1))]
  messages <- c(messages, paste0(
    if (length(used) == 1L) "rule " else "rules ",
    paste(used, collapse = ", "), ": updated medication route for ",
    length(rows), " person-row(s) of '", target, "' (", length(gone),
    " removed)."))
  list(long = long, messages = messages, warnings = warnings)
}


#' Which of the target's dispensings one rule ignores
#'
#' @return list(ignore = logical vector over `disp` or NULL when the rule was
#'   skipped, cand = ids of persons the rule could change, message =
#'   character, possibly empty)
#' @keywords internal
mb_exclusion_rx_ignore <- function(rule, disp, trow, excl_source, person,
                                   excluder_onsets, as_of, id_col, atc_col,
                                   date_col, codes = NULL, from = NULL) {
  rid <- rule$rule_id
  skip <- function(reason) list(ignore = NULL, cand = NULL,
                                message = paste0("rule ", rid, ": ", reason))
  # cand: the persons this rule could change, used to spot persons whose
  # dispensings are missing altogether. NULL until a condition narrows it.
  cand <- NULL

  atc_filter <- mb_exclusion_tokens(rule$target_atc)
  hit <- if (!length(atc_filter) || identical(toupper(atc_filter), "ALL")) {
    rep(TRUE, nrow(disp))
  } else {
    mb_exclusion_match_atc(disp[[atc_col]], toupper(atc_filter))
  }

  if (!is.na(rule$person_rule)) {
    pr <- mb_exclusion_parse_person_rule(rule$person_rule)
    if (is.null(pr) || identical(pr$age_event, "diagnosis")) {
      return(skip(paste0("person_rule '", rule$person_rule, "' is not one ",
                         "this version can evaluate for dispensings (it ",
                         "understands 'sex == female' or 'sex == male', ",
                         "'age_at_dispensing < N', or one of each joined by ",
                         "AND) - skipped.")))
    }
    needs_sex <- !is.na(pr$sex)
    needs_birth <- !is.na(pr$age_below)
    if (is.null(person) || (needs_sex && !"sex" %in% names(person)) ||
        (needs_birth && !"birthdate" %in% names(person))) {
      return(skip(paste0("needs `person` with ", paste(c(
        if (needs_sex) "sex",
        if (needs_birth) "birthdate (age is taken at each dispensing)"),
        collapse = " and "), " - skipped.")))
    }
    # The persons the rule names: one sex (P03: women), or everyone when the
    # rule is on age alone (P07).
    named <- if (needs_sex) {
      mb_exclusion_sex_ids(person, id_col, pr$sex)
    } else {
      as.character(person[[id_col]])
    }
    cand <- named
    if (needs_birth) {
      named <- intersect(named, as.character(
        person[[id_col]][!is.na(person$birthdate)]))
      # Only a person who was under the age limit at some point inside the
      # dispensing window can lose a dispensing. With `from` known, a person
      # who had already passed it then cannot, so she is not counted as
      # someone the rule might change (the warning about missing
      # dispensings would otherwise count every older diabetic woman).
      cand <- named
      if (!is.null(from)) {
        p_birth <- person$birthdate[match(cand, as.character(person[[id_col]]))]
        cand <- cand[mb_exclusion_birthday(p_birth, pr$age_below) > from]
      }
    }
    hit <- hit & disp[[id_col]] %in% named
    if (needs_birth) {
      birth <- person$birthdate[match(disp[[id_col]],
                                      as.character(person[[id_col]]))]
      # "Under 40" means dispensed before the 40th birthday.
      cutoff <- mb_exclusion_birthday(birth, pr$age_below)
      hit <- hit & !is.na(cutoff) & disp[[date_col]] < cutoff
    }
  }

  has_excluder <- !is.na(rule$excluder_condition) || !is.na(rule$excluder_icd)
  if (has_excluder) {
    if (identical(rule$timing, "as_of") && is.null(as_of)) {
      return(skip("timing is as_of but as_of is NULL - skipped (it never falls back to \"at any time\")."))
    }
    excl <- mb_exclusion_excluder_onsets(excl_source, rule, excluder_onsets,
                                         id_col)
    if (identical(excl$status, "missing")) return(skip(excl$message))
    eo <- excl$onsets
    if (identical(rule$timing, "as_of")) {
      eo <- eo[eo$onset_date <= as_of, , drop = FALSE]
    }
    if (!nrow(eo)) {
      return(skip(mb_exclusion_no_excluder(rule, excl_source,
                                           excluder_onsets, codes)))
    }
    first <- mb_exclusion_first_onset(eo, id_col)
    # Persons whose excluder started on or before their medication onset:
    # only for them can an ignored dispensing fall within the route.
    e_t <- first$onset_date[match(trow[[id_col]], first[[id_col]])]
    could <- !is.na(e_t) & !is.na(trow$rx_date) & e_t <= trow$rx_date
    if (identical(rule$timing, "as_of")) {
      could <- could & !is.na(trow$onset_date) & trow$onset_date <= as_of
    }
    ex_ids <- trow[[id_col]][could]
    cand <- if (is.null(cand)) ex_ids else intersect(cand, ex_ids)
    e_onset <- first$onset_date[match(disp[[id_col]], first[[id_col]])]
    after <- !is.na(e_onset) & disp[[date_col]] >= e_onset
    if (!is.na(rule$excluder_window_days)) {
      after <- after & disp[[date_col]] <= e_onset + rule$excluder_window_days
    }
    if (identical(rule$timing, "as_of")) {
      t_onset <- trow$onset_date[match(disp[[id_col]], trow[[id_col]])]
      after <- after & !is.na(t_onset) & t_onset <= as_of
    }
    hit <- hit & after
  }

  list(ignore = hit, cand = cand, message = character(0))
}


#' Medication onset per person from a set of dispensings
#'
#' One mb_flag_users_impl() call for all persons, which groups by id itself.
#' @return Date vector aligned with `ids`, NA where the rule is not met.
#' @keywords internal
mb_exclusion_rx_onsets <- function(d, ids, id_col, atc_col, date_col,
                                   min_prescriptions, window_days,
                                   dedupe_same_day) {
  out <- rep(as.Date(NA), length(ids))
  if (!nrow(d)) return(out)
  flagged <- mb_flag_users_impl(
    data = d,
    code_col = atc_col,
    min_prescriptions = min_prescriptions,
    window_days = window_days,
    id_col = id_col,
    date_col = date_col,
    dedupe_same_day = dedupe_same_day,
    keep_all = FALSE
  )
  if (!nrow(flagged)) return(out)
  as.Date(flagged$onset_date)[match(ids, as.character(flagged[[id_col]]))]
}


# 4b. Diagnosis-route age rules (drop_dx_codes) ----

#' Apply every drop_dx_codes rule on one target together
#'
#' The diagnosis twin of mb_exclusion_drop_rx_target(), for the age rules
#' added on 2026-10-18 (P06 copd before 30, P10 dementia before 60, P11
#' osteoporosis before 50; P08, asthma before 6, was rejected on 2026-12-17
#' and replaced by P12). `long` holds only the
#' first diagnosis date (icd_date), which cannot say whether a later
#' diagnosis came at an older age, so the rules read the diagnosis rows from
#' `diagnoses`, as the drug rules read `dispensings`.
#'
#' The diagnosis route is "first matching diagnosis" (no minimum count), so
#' the new icd_date is simply the first diagnosis the rules did not ignore.
#' Only a person whose current icd_date falls before the age cut can change;
#' for everyone else the ignored diagnoses all come after the onset.
#'
#' Before a route is changed, the supplied diagnoses must reproduce the
#' extraction: their first date must equal icd_date and, when `long` has the
#' `n_icd` column from mb_merge_all(), their number must equal n_icd (per
#' person-day under dedupe_same_day, as the extractor counts). A person who
#' fails is left unchanged and counted in one warning, as for dispensings.
#' @return list(long, messages, warnings)
#' @keywords internal
mb_exclusion_drop_dx_target <- function(long, target, rules_t, diagnoses,
                                        person, codes, id_col, dx_code_col,
                                        dx_date_col, dedupe_same_day) {
  rids <- rules_t$rule_id
  skip_all <- function(reason, warn = FALSE) {
    text <- paste0("rule ", rids, " (drop_dx_codes): ", reason)
    list(long = long,
         warnings = if (warn) paste0("mb_apply_exclusions: ",
                                     paste(text, collapse = " ")) else
                                       character(0),
         messages = if (warn) character(0) else text)
  }

  if (is.null(diagnoses)) {
    return(skip_all(paste0("diagnoses not supplied - skipped (medication ",
                           "route left intact; whole condition is not ",
                           "dropped).")))
  }
  if (!all(c("icd_date", "rx_date") %in% names(long))) {
    return(skip_all(paste0("long table needs icd_date and rx_date (from ",
                           "mb_merge_conditions) so the medication route can ",
                           "be kept - skipped.")))
  }
  if (is.null(codes)) {
    return(skip_all("no code list available to match the diagnoses - skipped."))
  }
  target_codes <- codes[codes$condition == target &
                          toupper(codes$vocab_id) == "ICD10", , drop = FALSE]
  trow <- long[long$condition == target, , drop = FALSE]
  if (!nrow(target_codes)) {
    # Same reasoning as for the drug rules: diagnosis routes in the data but
    # no ICD-10 rows to match them almost always means the wrong code list
    # (a subgroup such as copd with the default codes).
    has_dx_route <- any(!is.na(trow$icd_date))
    return(skip_all(paste0(
      "no ICD-10 rows for '", target, "' in the code list - skipped.",
      if (has_dx_route) paste0(
        " '", target, "' has diagnosis routes in your data, so pass the ",
        "code list you extracted with as `codes` (for a subgroup such as ",
        "copd, e.g. codes = mb_codelist(subgroups = \"copd\")).")),
      warn = has_dx_route))
  }
  logic <- tryCatch(mb_condition_logic(codes, target),
                    error = function(e) "OR")

  # The target's diagnoses: persons who have the target, codes the target's
  # list includes and does not exclude, matched as the extractor matches
  # them (WHO form, anchored prefix).
  d <- diagnoses[diagnoses[[id_col]] %in% trow[[id_col]],
                 c(id_col, dx_code_col, dx_date_col), drop = FALSE]
  excl_flag <- !is.na(target_codes$exclude) & as.logical(target_codes$exclude)
  include_pats <- mb_normalize_icd10(target_codes$code[!excl_flag])
  exclude_pats <- mb_normalize_icd10(target_codes$code[excl_flag])
  code_norm <- mb_normalize_icd10(d[[dx_code_col]])
  d <- d[mb_exclusion_match_atc(code_norm, include_pats) &
           !mb_exclusion_match_atc(code_norm, exclude_pats), , drop = FALSE]
  rownames(d) <- NULL

  messages <- character(0)
  ignore <- rep(FALSE, nrow(d))
  ignored_by <- list()
  cand <- character(0)
  for (i in seq_len(nrow(rules_t))) {
    rule <- as.list(rules_t[i, , drop = FALSE])
    pr <- mb_exclusion_parse_person_rule(rule$person_rule)
    # The validator guarantees an age_at_diagnosis clause; this guards a
    # table built by hand and passed without validation.
    if (is.null(pr) || !identical(pr$age_event, "diagnosis")) {
      messages <- c(messages, paste0("rule ", rule$rule_id, ": person_rule '",
                                     rule$person_rule, "' is not an age on ",
                                     "the diagnosis date - skipped."))
      next
    }
    needs_sex <- !is.na(pr$sex)
    if (is.null(person) || !"birthdate" %in% names(person) ||
        (needs_sex && !"sex" %in% names(person))) {
      messages <- c(messages, paste0(
        "rule ", rule$rule_id, ": needs `person` with ",
        if (needs_sex) "sex and ", "birthdate (age is taken at each ",
        "diagnosis) - skipped."))
      next
    }
    named <- if (needs_sex) {
      mb_exclusion_sex_ids(person, id_col, pr$sex)
    } else {
      as.character(person[[id_col]])
    }
    pid <- as.character(person[[id_col]])
    # "Before age N" means dated before the Nth birthday, as for P03.
    cut_d <- mb_exclusion_birthday(person$birthdate[match(d[[id_col]], pid)],
                                   pr$age_below)
    hit <- d[[id_col]] %in% named & !is.na(cut_d) & d[[dx_date_col]] < cut_d
    # Only a person whose first diagnosis falls before the cut can change.
    cut_t <- mb_exclusion_birthday(person$birthdate[match(trow[[id_col]], pid)],
                                   pr$age_below)
    could <- trow[[id_col]] %in% named & !is.na(cut_t) &
      !is.na(trow$icd_date) & trow$icd_date < cut_t
    ignore <- ignore | hit
    ignored_by[[rule$rule_id]] <- hit
    cand <- union(cand, as.character(trow[[id_col]][could]))
  }
  ids <- cand
  if (!length(ids)) {
    return(list(long = long, messages = messages, warnings = character(0)))
  }

  # First date per person, from all the supplied diagnoses and from those
  # the rules kept. NA where a person has none.
  first_date <- function(keep) {
    x <- d[keep, c(id_col, dx_date_col), drop = FALSE]
    x <- x[order(x[[id_col]], x[[dx_date_col]], method = "radix"), ,
           drop = FALSE]
    x <- x[!duplicated(x[[id_col]]), , drop = FALSE]
    x[[dx_date_col]][match(ids, x[[id_col]])]
  }
  in_ids <- d[[id_col]] %in% ids
  old_icd <- trow$icd_date[match(ids, trow[[id_col]])]
  full_icd <- first_date(in_ids)
  new_icd <- first_date(in_ids & !ignore)

  reproduced <- !is.na(full_icd) & full_icd == old_icd
  count_differs <- rep(FALSE, length(ids))
  if ("n_icd" %in% names(trow)) {
    old_n <- trow$n_icd[match(ids, trow[[id_col]])]
    supplied <- d[in_ids, c(id_col, dx_date_col), drop = FALSE]
    if (dedupe_same_day) supplied <- unique(supplied)
    new_n <- as.integer(table(factor(supplied[[id_col]], levels = ids)))
    count_differs <- !is.na(old_n) & old_n != new_n
    reproduced <- reproduced & !count_differs
  }

  warnings <- character(0)
  if (any(!reproduced)) {
    n_none <- sum(is.na(full_icd) & !reproduced)
    n_count <- sum(count_differs)
    detail <- c(if (n_none) paste0(n_none, " with none of its diagnoses"),
                if (n_count) paste0(n_count, " whose number of diagnoses ",
                                    "differs from n_icd"))
    warnings <- paste0(
      "mb_apply_exclusions: for ", sum(!reproduced), " person(s) with '",
      target, "', the diagnoses you supplied do not reproduce the ",
      "extraction",
      if (length(detail)) paste0(" (", paste(detail, collapse = "; "), ")"),
      ", so diagnosis rule(s) ", paste(names(ignored_by), collapse = ", "),
      " were not applied to them and their rows are unchanged. This happens ",
      "when `diagnoses` covers another period than the extraction (pass the ",
      "extraction's `from` and `to`), holds fewer codes or other diagnosis ",
      "types, or when `dedupe_same_day` differs from the one you extracted ",
      "with.")
  }
  ids <- ids[reproduced]
  new_icd <- new_icd[reproduced]
  if (!length(ids)) {
    return(list(long = long, messages = messages, warnings = warnings))
  }

  rows <- which(long$condition == target & long[[id_col]] %in% ids)
  ni <- new_icd[match(long[[id_col]][rows], ids)]
  rx <- long$rx_date[rows]
  long$icd_date[rows] <- ni
  if (identical(logic, "AND")) {
    # Both routes required: without a diagnosis route the condition is not
    # met, and otherwise the onset is when the later route is met.
    onset <- as.Date(ifelse(is.na(ni) | is.na(rx), NA, pmax(ni, rx)),
                     origin = "1970-01-01")
  } else {
    onset <- suppressWarnings(pmin(ni, rx, na.rm = TRUE))
  }
  long$onset_date[rows] <- onset
  if ("source" %in% names(long)) {
    long$source[rows] <- ifelse(is.na(ni), "medication",
                                ifelse(is.na(rx), "diagnosis", "both"))
  }
  gone <- rows[is.na(onset)]
  if (length(gone)) long <- long[-gone, , drop = FALSE]

  used <- names(ignored_by)[vapply(ignored_by, function(x) {
    any(x & d[[id_col]] %in% ids)
  }, logical(1))]
  messages <- c(messages, paste0(
    if (length(used) == 1L) "rule " else "rules ",
    paste(used, collapse = ", "), ": updated diagnosis route for ",
    length(rows), " person-row(s) of '", target, "' (", length(gone),
    " removed)."))
  list(long = long, messages = messages, warnings = warnings)
}


# 5. Excluders, persons and small helpers ----

#' Excluder onsets for one rule, from the input conditions and excluder_onsets
#'
#' `excluder_condition` keys are looked up in `excl_source` (the input before
#' any rule ran) and among condition names in `excluder_onsets`.
#' `excluder_icd` codes are prefix-matched against the codes in
#' `excluder_onsets`, after both are normalised with mb_normalize_icd10(), so
#' the LPR form DI634 matches I63.
#' @return list(status = "ok" / "missing", message, onsets)
#' @keywords internal
mb_exclusion_excluder_onsets <- function(excl_source, rule, excluder_onsets,
                                         id_col) {
  conds <- mb_exclusion_tokens(rule$excluder_condition)
  icds <- mb_exclusion_tokens(rule$excluder_icd)
  icds_norm <- mb_normalize_icd10(icds)

  parts <- list()
  if (length(conds)) {
    hit <- excl_source[excl_source$condition %in% conds,
                       c(id_col, "condition", "onset_date"), drop = FALSE]
    names(hit)[names(hit) == "condition"] <- "code_or_condition"
    parts[[length(parts) + 1L]] <- hit
  }
  if (!is.null(excluder_onsets)) {
    raw <- trimws(as.character(excluder_onsets$code_or_condition))
    keep <- tolower(raw) %in% tolower(conds)
    if (length(icds_norm)) {
      # Condition names are compared as written; only codes are normalised,
      # because normalising would turn a key such as "dementia" into
      # "EMENTIA" (the Danish D prefix rule).
      code_norm <- mb_normalize_icd10(raw)
      for (p in icds_norm) keep <- keep | startsWith(code_norm, p)
    }
    parts[[length(parts) + 1L]] <-
      excluder_onsets[keep, c(id_col, "code_or_condition", "onset_date"),
                      drop = FALSE]
  }

  onsets <- if (length(parts)) do.call(rbind, parts) else NULL
  if (is.null(onsets) || !nrow(onsets)) {
    if (length(icds) && is.null(excluder_onsets)) {
      return(list(
        status = "missing",
        message = paste0(
          "excluder (", paste(c(conds, icds), collapse = " "),
          ") not found in the data, and the ICD codes need excluder_onsets ",
          "(", id_col, ", code_or_condition, onset_date) - skipped."),
        onsets = NULL))
    }
    empty <- data.frame(id = character(0), code_or_condition = character(0),
                        onset_date = as.Date(character(0)),
                        stringsAsFactors = FALSE)
    names(empty)[1] <- id_col
    return(list(status = "ok", message = NULL, onsets = empty))
  }

  onsets[[id_col]] <- as.character(onsets[[id_col]])
  onsets$onset_date <- as.Date(onsets$onset_date)
  onsets <- onsets[!is.na(onsets$onset_date), , drop = FALSE]
  list(status = "ok", message = NULL, onsets = onsets)
}


#' Earliest excluder onset per person
#' @keywords internal
mb_exclusion_first_onset <- function(onsets, id_col) {
  # Radix sort for speed; see the same choice in mb_exclusion_drop_rx_target.
  onsets <- onsets[order(onsets[[id_col]], onsets$onset_date,
                         method = "radix"), , drop = FALSE]
  onsets[!duplicated(onsets[[id_col]]), , drop = FALSE]
}


#' Why a rule found no excluder onsets, in words
#'
#' "Nobody has the excluder" and "the excluder was never extracted" look the
#' same in `long`, which holds only people who have a condition. When the
#' excluder key is in neither `long` nor `excluder_onsets` AND not in
#' `codes` (the code list extracted with), it cannot have been extracted,
#' and the rule could never have run: that gets a warning. Otherwise the
#' message names both possibilities.
#' @return The message text (the warning, if any, is raised here).
#' @keywords internal
mb_exclusion_no_excluder <- function(rule, excl_source, excluder_onsets,
                                     codes) {
  conds <- mb_exclusion_tokens(rule$excluder_condition)
  icds <- mb_exclusion_tokens(rule$excluder_icd)
  seen <- c(as.character(excl_source$condition),
            if (!is.null(excluder_onsets)) {
              as.character(excluder_onsets$code_or_condition)
            })
  absent <- conds[!tolower(conds) %in% tolower(seen)]
  # A rule that also has ICD excluders (H01) can still be met through
  # excluder_onsets, so only a condition-only excluder gets the long text.
  if (!length(conds) || length(icds) || length(absent) < length(conds)) {
    return("no matching excluder onsets - rule not applied.")
  }
  not_extracted <- is.data.frame(codes) && !any(absent %in% codes$condition)
  if (not_extracted) {
    warning("mb_apply_exclusions: rule ", rule$rule_id, " was not applied: ",
            "its excluder condition ", paste0("'", absent, "'",
                                              collapse = ", "),
            " is not in `codes`, so it was not extracted. Extract it, or ",
            "pass its onsets in `excluder_onsets` (code_or_condition = '",
            absent[1], "').", call. = FALSE)
  }
  paste0("excluder condition ", paste0("'", absent, "'", collapse = ", "),
         " is not in the data: either nobody has it, or it was not ",
         "extracted (then extract it, or pass its onsets in ",
         "`excluder_onsets`) - rule not applied.")
}


#' Parse a person_rule string
#'
#' A person rule is one clause, or two joined by `AND`: a sex clause
#' (`sex == female` or `sex == male`) and an age clause
#' (`age_at_dispensing < N`, `age_at_diagnosis < N` or
#' `age_at_last_record < N`, N a whole number of years). At most one of
#' each. Case and spaces inside a clause do not matter. Until 2026-10-18 only
#' `sex == female` and `sex == female AND age_at_dispensing < N` were
#' understood; `sex == male` (P05) and the age clauses without a sex
#' (P06-P11) were added for the research-draft rules, and
#' `age_at_last_record` (P12) on 2026-12-17.
#' @return list(sex = "female" / "male" / NA, age_below = N or NA,
#'   age_event = "dispensing" / "diagnosis" / "last_record" / NA), or NULL
#'   when the text is not understood.
#' @keywords internal
mb_exclusion_parse_person_rule <- function(person_rule) {
  if (is.null(person_rule) || length(person_rule) != 1L ||
      is.na(person_rule)) {
    return(NULL)
  }
  clauses <- strsplit(as.character(person_rule), "[[:space:]]+AND[[:space:]]+",
                      perl = TRUE)[[1]]
  # The split above is case-sensitive; a lower-case "and" is split here.
  clauses <- unlist(strsplit(clauses, "[[:space:]]+and[[:space:]]+",
                             perl = TRUE), use.names = FALSE)
  out <- list(sex = NA_character_, age_below = NA_integer_,
              age_event = NA_character_)
  for (cl in clauses) {
    cl <- tolower(gsub("[[:space:]]+", "", cl))
    m_sex <- regmatches(cl, regexec("^sex==(female|male)$", cl))[[1]]
    m_age <- regmatches(cl, regexec(
      "^age_at_(dispensing|diagnosis|last_record)<([0-9]+)$", cl))[[1]]
    if (length(m_sex) == 2L && is.na(out$sex)) {
      out$sex <- m_sex[2]
    } else if (length(m_age) == 3L && is.na(out$age_below)) {
      out$age_event <- m_age[2]
      out$age_below <- as.integer(m_age[3])
    } else {
      # An unknown clause, or a second clause of the same kind: the rule
      # cannot be read, and the caller skips it with a message.
      return(NULL)
    }
  }
  if (is.na(out$sex) && is.na(out$age_below)) return(NULL)
  out
}


#' Ids of persons with a recognised code for one sex
#'
#' NA, blank and unrecognised values match neither sex; the unrecognised
#' ones were already warned about once in mb_apply_exclusions().
#' @param sex "female" or "male".
#' @keywords internal
mb_exclusion_sex_ids <- function(person, id_col, sex = "female") {
  parsed <- mb_exclusion_parse_sex(person$sex)
  is_sex <- if (identical(sex, "male")) parsed$male else parsed$female
  as.character(person[[id_col]][is_sex])
}


#' The date of a given birthday
#'
#' Calendar arithmetic rather than days / 365.25, so a woman is under 40 up to
#' the day before her 40th birthday. A 29 February birthday falls on 1 March
#' in a non-leap year.
#' @keywords internal
mb_exclusion_birthday <- function(birthdate, years) {
  lt <- as.POSIXlt(as.Date(birthdate))
  lt$year <- lt$year + years
  as.Date(lt)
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


#' Check and normalise `dispensings` once
#' @keywords internal
mb_exclusion_check_dispensings <- function(dispensings, id_col, atc_col,
                                           date_col) {
  if (is.null(dispensings)) return(NULL)
  if (!is.data.frame(dispensings)) {
    stop("`dispensings` must be a data frame or NULL.", call. = FALSE)
  }
  for (nm in c(id_col, atc_col, date_col)) {
    if (!nm %in% names(dispensings)) {
      stop("dispensings is missing column '", nm, "'. Present: ",
           paste(names(dispensings), collapse = ", "),
           ". Use id_col / atc_col / date_col to name yours.", call. = FALSE)
    }
  }
  # as.data.frame(): a tibble or data.table from collect() indexes
  # differently, and only these three columns are needed.
  d <- as.data.frame(dispensings)[, c(id_col, atc_col, date_col),
                                  drop = FALSE]
  d[[id_col]] <- as.character(d[[id_col]])
  d[[atc_col]] <- toupper(trimws(as.character(d[[atc_col]])))
  d[[date_col]] <- mb_as_date(d[[date_col]], date_col)
  d[!is.na(d[[id_col]]) & !is.na(d[[date_col]]) & !is.na(d[[atc_col]]) &
      nzchar(d[[atc_col]]), , drop = FALSE]
}


#' Check and normalise `diagnoses` once
#'
#' The mirror of mb_exclusion_check_dispensings(), for the drop_dx_codes
#' rules. Codes are kept as supplied; they are normalised (Danish D prefix,
#' dots) only where they are matched.
#' @keywords internal
mb_exclusion_check_diagnoses <- function(diagnoses, id_col, dx_code_col,
                                         dx_date_col) {
  if (is.null(diagnoses)) return(NULL)
  if (!is.data.frame(diagnoses)) {
    stop("`diagnoses` must be a data frame or NULL.", call. = FALSE)
  }
  for (nm in c(id_col, dx_code_col, dx_date_col)) {
    if (!nm %in% names(diagnoses)) {
      stop("diagnoses is missing column '", nm, "'. Present: ",
           paste(names(diagnoses), collapse = ", "),
           ". Use id_col / dx_code_col / dx_date_col to name yours.",
           call. = FALSE)
    }
  }
  d <- as.data.frame(diagnoses)[, c(id_col, dx_code_col, dx_date_col),
                                drop = FALSE]
  d[[id_col]] <- as.character(d[[id_col]])
  d[[dx_code_col]] <- toupper(trimws(as.character(d[[dx_code_col]])))
  d[[dx_date_col]] <- mb_as_date(d[[dx_date_col]], dx_date_col)
  d[!is.na(d[[id_col]]) & !is.na(d[[dx_date_col]]) &
      !is.na(d[[dx_code_col]]) & nzchar(d[[dx_code_col]]), , drop = FALSE]
}


#' Check and normalise `excluder_onsets` once
#' @keywords internal
mb_exclusion_check_excluder_onsets <- function(excluder_onsets, id_col) {
  if (is.null(excluder_onsets)) return(NULL)
  need <- c(id_col, "code_or_condition", "onset_date")
  if (!is.data.frame(excluder_onsets) ||
      !all(need %in% names(excluder_onsets))) {
    stop("`excluder_onsets` must be a data frame with columns ",
         paste(need, collapse = ", "), ".", call. = FALSE)
  }
  eo <- as.data.frame(excluder_onsets)[, need, drop = FALSE]
  eo[[id_col]] <- as.character(eo[[id_col]])
  eo$code_or_condition <- as.character(eo$code_or_condition)
  eo$onset_date <- mb_as_date(eo$onset_date, "onset_date")
  eo
}


#' Check `person` once; warn about the retired age_at_dispensing column
#' @keywords internal
mb_exclusion_check_person <- function(person, id_col) {
  if (is.null(person)) return(NULL)
  if (!is.data.frame(person) || !id_col %in% names(person)) {
    stop("`person` must be a data frame with an '", id_col, "' column.",
         call. = FALSE)
  }
  person <- as.data.frame(person)
  person[[id_col]] <- as.character(person[[id_col]])
  if ("age_at_dispensing" %in% names(person)) {
    warning("mb_apply_exclusions: column 'age_at_dispensing' in `person` ",
            "is not used. It holds one age per person, but P03 needs the ",
            "age at each metformin dispensing: with one age, a woman who ",
            "was under 40 once would lose metformin bought at any age. Add ",
            "a `birthdate` column instead; P03 then takes the age at every ",
            "dispensing. Without birthdate, P03 is skipped.", call. = FALSE)
  }
  if ("birthdate" %in% names(person)) {
    person$birthdate <- mb_as_date(person$birthdate, "birthdate")
  }
  person
}


#' ATC codes/prefixes as uppercase character vector
#' @keywords internal
mb_exclusion_atc_patterns <- function(codes) {
  codes <- toupper(trimws(as.character(codes)))
  codes[!is.na(codes) & nzchar(codes)]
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


# 6. Long / wide converters ----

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


#' Condition columns of a wide table: the Date columns
#'
#' Same rule as mb_count_conditions(): a cohort table joined onto the wide
#' result carries sex, age, index dates and so on, and those must not be read
#' as conditions. Before 2026-10-18 every column was, which turned age 50
#' into the date 1970-02-20 and stopped on a character sex column.
#' @keywords internal
mb_exclusions_wide_date_cols <- function(wide, id_col) {
  is_date <- vapply(wide, function(x) inherits(x, "Date"), logical(1))
  setdiff(names(wide)[is_date], c(id_col, "n_conditions", "multimorbid"))
}


#' @keywords internal
mb_exclusions_wide_to_long <- function(wide, id_col) {
  cond_cols <- mb_exclusions_wide_date_cols(wide, id_col)
  if (!length(cond_cols)) {
    stop("Wide input has no condition columns: only Date columns are read ",
         "as conditions (onset dates from mb_to_wide()).", call. = FALSE)
  }
  ids <- as.character(wide[[id_col]])
  parts <- lapply(cond_cols, function(cond) {
    dates <- wide[[cond]]
    keep <- !is.na(dates)
    data.frame(id = ids[keep], condition = rep(cond, sum(keep)),
               onset_date = dates[keep], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, parts)
  names(out)[1] <- id_col
  rownames(out) <- NULL
  out
}


#' Put the exclusions back into the wide table the caller passed
#'
#' On a wide table only whole-condition rules can act (there are no route
#' columns), so a cell can only be removed, never re-dated: a cell keeps its
#' value when its (id, condition) pair survived, and becomes NA otherwise.
#' Non-condition columns are not touched.
#' @keywords internal
mb_exclusions_long_to_wide <- function(long, wide_template, id_col) {
  cond_cols <- mb_exclusions_wide_date_cols(wide_template, id_col)
  out <- wide_template
  # "\r" as the separator, as in mb_exclusions_restore_long(): it cannot
  # occur in an id or a key, so the pasted keys cannot collide.
  kept <- paste(long[[id_col]], long$condition, sep = "\r")
  ids <- as.character(out[[id_col]])
  for (cond in cond_cols) {
    still_there <- paste(ids, cond, sep = "\r") %in% kept
    out[[cond]][!still_there] <- as.Date(NA)
  }
  # The counts were computed before the exclusions and would now be wrong;
  # the caller recounts with mb_count_conditions().
  out$n_conditions <- NULL
  out$multimorbid <- NULL
  out
}
