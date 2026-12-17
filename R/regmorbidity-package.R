# .............................................................................
# regmorbidity-package.R - the package-level help page, and the imports
#
# PURPOSE
#   Two jobs. It carries the overview a person sees when they type ?regmorbidity,
#   which is where a grouped list of the functions belongs - visible to users
#   rather than buried in NAMESPACE. And it holds the @importFrom tags, so
#   NAMESPACE can be generated in full and never edited by hand.
#
# CONTENTS
#   1. Package documentation
# .............................................................................


# 1. Package documentation ----

#' regmorbidity: condition indicators from Danish register data
#'
#' @description
#' Conditions are defined in editable CSV code lists - one file per condition -
#' rather than in code. The package reads those lists, extracts the conditions
#' from a dispensing register and a hospital register, and combines the two
#' halves.
#'
#' This is not an implementation of any published index. The bundled lists
#' (ATC and ICD-10 working drafts; distress archived out of the default set)
#' take their starting point in those of Prior et al. (2016) and are meant to
#' be revised, not cited. The number of conditions comes from your CSV lists; the package
#' API is a fixed set of exported functions. For the choices that move a
#' number, and for how to use each step, see `vignette("regmorbidity")`.
#'
#' How far it has been tested: the batched medication design was checked on
#' the real dispensing register at Statistics Denmark on 2026-09-26 by a
#' prototype script (the first 3000 matching people per condition, under the
#' 15 ATC code lists of that date), against Jie Zhang's original DST
#' pipeline. The package functions themselves, and the current code lists,
#' have not yet been run on DST. The diagnosis half and the exclusion stage
#' have been tested on synthetic data only: check the ICD-10 lists against
#' your LPR with [mb_check_codes()] (`vocab = "ICD10"`) before relying on
#' them.
#'
#' @section Recommended workflow:
#' \describe{
#'   \item{[mb_codelist()]}{load/filter lists (`conditions=`, `vocab=`).
#'     Default = group-level keys only; `subgroups=` loads subgroups such as
#'     diabetes_type1 / diabetes_type2 or hypothyroidism / hyperthyroidism
#'     instead of the group they belong to}
#'   \item{[mb_condition_groups()]}{which keys are groups and which are
#'     subgroups (reads `condition_groups.csv`)}
#'   \item{[mb_extract_diagnosis()]}{LPR onset}
#'   \item{[mb_extract_medication_batch()]}{preferred medication onset (SQL,
#'     low RAM). Point-in-time prevalence is the same call with `from`/`to`
#'     set to the window, in a fresh outdir}
#'   \item{[mb_merge_all()]}{combine dx+rx extract directories -> long}
#'   \item{[mb_to_wide()] / [mb_count_conditions()]}{ever-after counts as of
#'     a date}
#' }
#'
#' @section Backup / special:
#' \describe{
#'   \item{[mb_extract_medication()]}{sequential; use when you need
#'     `keep_events=TRUE` or one-condition debug}
#'   \item{[mb_extract_diagnosis_batch()]}{option: all diagnosis conditions
#'     in one DuckDB query, same result as [mb_extract_diagnosis()]; not yet
#'     run on DST}
#'   \item{[mb_merge_conditions()]}{merge one condition's two data frames
#'     (in memory)}
#'   \item{[mb_load_conditions()]}{load one extract outdir to long (skips
#'     `*_all_events.rds`); medication-only studies}
#' }
#'
#' @section Preflight QA (optional, before long DST runs):
#' \describe{
#'   \item{[mb_check_codes()]}{for each list code, count register rows that
#'     match (prefix); catch typos / dead codes before a long extract. ATC
#'     codes against LMDB, or ICD-10 codes against LPR with
#'     `vocab = "ICD10"`}
#'   \item{[mb_lookup()]}{which conditions claim this code? Each code is
#'     looked up as ATC or ICD-10 by its shape, never both}
#'   \item{[mb_overlap()]}{codes shared between conditions}
#' }
#'
#' @section Advanced:
#' \describe{
#'   \item{[mb_inspect_code_lengths()]}{reports string lengths of code columns
#'     in the *register* sample (e.g. is `atc2` 3 characters?). Use before
#'     sequential medication extract / prefilter debugging. Not for reviewing
#'     the code list.}
#' }
#'
#' @section Optional stage 2 (exclusions):
#' \describe{
#'   \item{[mb_exclusion_rules()]}{the bundled rule table
#'     (`inst/extdata/exclusion_rules.csv`): one row per rule, with kind,
#'     target, status, rationale and sources}
#'   \item{[mb_apply_exclusions()]}{apply the rules whose `status` you name
#'     (`"default"` unless you say otherwise; also `"prior2016"`,
#'     `"sensitivity"`, `"option"`, `"dormant"`). Order: person, drug,
#'     hierarchy. Drug rules need `dispensings`, person rules a `person`
#'     table with sex, ICD-only excluders `excluder_onsets`. A rule whose
#'     input is missing is skipped with a message; it never drops a whole
#'     condition}
#' }
#'
#' @section Authors:
#' Jie Zhang and Sara Schwartz (saras@@clin.au.dk).
#'
#' @importFrom rlang .data
#' @importFrom rlang :=
#' @importFrom data.table .N
#' @importFrom dplyr %>%
#' @keywords internal
"_PACKAGE"
