# .............................................................................
# test_regmorbidity.R - the whole test suite
#
# PURPOSE
#   Prove that the rules the package claims to apply are the rules it actually
#   applies. Every check below corresponds to a decision documented in
#   ASSUMPTIONS_AND_LIMITATIONS.txt; if a check fails, either the code changed
#   or that document is now wrong.
#
# RUN     Rscript tests/test_regmorbidity.R   (from the repo root or tests/)
#         From a source tree this tests the SOURCE, loaded with
#         pkgload::load_all(), never an installed copy. Under R CMD check it
#         tests the installed package. The first lines of output say which.
# INPUT   the bundled code lists; all patient data here is synthetic
# OUTPUT  PASS/FAIL/SKIP lines on stdout and a count at the end. Nothing is
#         written outside tempdir().
#
# WHAT THESE TESTS DO NOT COVER
#   Nothing here has touched real register data. Behaviour on the full LMDB -
#   especially memory during collect() for pain and hypertension - is unverified.
#   The DST runs still to do are in TODO.txt section 5; what ran there on
#   2026-09-26 is in DECISIONS.md Appendix A.
#
# WHY SO MUCH ATTENTION TO EMPTY RESULTS
#   The failure mode that matters in this package is silent: a wrong column, a
#   truncated code, an unanchored pattern all produce an empty result rather
#   than an error, and an empty result reads as a finding. Several tests below
#   exist only to prove that a specific wrong answer is NOT returned quietly.
#
# CONTENTS
#   0. Setup: which copy of the package is under test, and ok()
#   1. Code lists
#   1b. Overlap column
#   1c. Groups and subgroups
#   1d. congenital_other
#   1e. Bundled code-list data (review of 2026-10-18)
#   2. Validation
#   3. One CSV per disease
#   4. The prescription rule
#   5. Two-stage matching
#   6. Anchoring
#   7. Checkpoint and resume
#   8. Error handling
#   9. Combining output (9b: an index date per person)
#   10. flag_users()
#   11. Missing prefilter column
#   12. Short codes
#   13. mb_check_codes()
#   14. Provenance
#   15. from/to date window
#   16. ICD-10 code normalisation
#   17. mb_extract_diagnosis() (17b diag_types, 17c batch, 17d outdir and merge)
#   18. Merging the two halves
#   19. logic column and merging from disk
#   20. mb_compare()
#   21. mb_overlap() and mb_lookup()
#   22. Diagnosis de-duplication and merge counts
#   23. The public surface (exports)
#   24. Regressions from the 2026-09-05 review, incl. the ASCII guard
#   26. ids= cohort restriction
#   28. mb_extract_medication_batch() (28a: same tables as the sequential path)
#   29. ADHD code list
#   30. Exclusion engine
#   31. Extraction regressions (review of 2026-10-18)
#   32. Exclusion engine review fixes (review of 2026-10-18)
#   33. Default exclusion rules: one test per kind of rule
#   34. ICD-10 code shape
#   35. Rule columns are read from ATC rows
#   36. Unreadable cells stop the load
#   37. Blank condition cells
#   38. mb_check_codes() on the diagnosis register
#   39. mb_lookup() keeps ATC and ICD-10 apart
#   40. mb_overlap() respects the covering condition's exclusions
#   41. mb_compare() also compares condition_groups.csv
#   42. mb_count_conditions() refuses long input
#   43. A date column that is not a condition is flagged
#   44. Help text and shipped CSVs cite only shipped documents
#   45. DESCRIPTION Suggests
#   46. Second review of 2026-10-18 (exclusions and extractors)
#   47. Third review of 2026-10-18 (data.table inputs, codes forms, counting
#       0/1 columns, as_of, text dates, ties, code-list checks)
#   48. Research-draft exclusion rules (E18, E19, H04-H06, P05-P11) and
#       the diagnosis-route age rules (drop_dx_codes)
#   49. References and citation: every source key expands in the vignette,
#       DESCRIPTION URL/BugReports, inst/CITATION
#   50. Sara's code-list and rule decisions of 2026-11-21 (DECISIONS 6.24,
#       6.25): exclude rows, E03 excluders, H01 on the subgroups, P04 gone,
#       the warning for a subgroup loaded without its sibling
#   51. Sara's decisions of 2026-12-17 (DECISIONS 6.27-6.29): H05, P08 and
#       P09 rejected; P12, the RUKS asthma rule on the last record; the
#       depression and anxiety subgroups
#   There is no section 25 or 27. Those sections were removed earlier, and the
#   numbers are not reused, so references to "test 24" or "test 28g"
#   elsewhere still point at the right place.
# .............................................................................

suppressMessages({library(dplyr); library(data.table); library(rlang)})
# 0. Setup ----

## 0.1 Which copy of the package is under test ----
# Two configurations, and the suite has to know which one it is in.
# - Under R CMD check, the tests run in <pkg>.Rcheck/tests against the
#   INSTALLED package. That is the configuration that matters (CLAUDE.md).
#   R CMD check sets _R_CHECK_PACKAGE_NAME_, which is how we recognise it.
# - Run by hand from the source tree, the suite must test the SOURCE. It used
#   to test whichever copy happened to be installed. On 2026-10-18 that was a
#   build from 10 days earlier: 7 false FAILs, then an abort. A stale copy
#   could just as easily have passed while the source was broken.
find_source_root <- function() {
  for (dir in c(".", "..")) {
    desc <- file.path(dir, "DESCRIPTION")
    if (file.exists(desc) && dir.exists(file.path(dir, "R")) &&
        identical(unname(read.dcf(desc, fields = "Package")[1, 1]),
                  "regmorbidity")) {
      return(normalizePath(dir))
    }
  }
  NA_character_
}
under_r_cmd_check <- nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))
SRC_ROOT <- if (under_r_cmd_check) NA_character_ else find_source_root()

if (!is.na(SRC_ROOT)) {
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    stop("Running from the source tree needs the pkgload package, so that ",
         "the suite tests the code in R/ and not an installed copy, which ",
         "may be older. Fix: install.packages(\"pkgload\"), or test the ",
         "installed build with R CMD build + R CMD check.", call. = FALSE)
  }
  # export_all = FALSE attaches only the exported functions, as library()
  # would for an installed package, so a missing export still shows up.
  pkgload::load_all(SRC_ROOT, export_all = FALSE, helpers = FALSE,
                    quiet = TRUE)
  UNDER_TEST <- paste0("the source tree at ", SRC_ROOT,
                       " (pkgload::load_all)")
  CODES <- file.path(SRC_ROOT, "inst", "extdata", "codelists")
} else {
  library(regmorbidity)
  UNDER_TEST <- paste0("the installed package, version ",
                       utils::packageVersion("regmorbidity"), ", at ",
                       find.package("regmorbidity"))
  CODES <- system.file("extdata", "codelists", package = "regmorbidity")
}
cat("Testing", UNDER_TEST, "\n")
stopifnot(dir.exists(CODES))

# Internals the suite reaches into. They are not public on purpose, so they
# have to be fetched explicitly here, from whichever copy was loaded above.
for (nm in c("MB_CODELIST_COLS", "mb_run_conditions", "mb_restrict_ids",
             "mb_rule_batches", "mb_batch_query",
             "mb_is_lazy", "mb_add_who_code", "mb_diagnosis_batch_query",
             # demoted from export (DECISIONS.md 1.3); suite still covers them.
             # mb_overlap / mb_lookup are public again (2026-09-28) - not listed here.
             "mb_validate_codelist", "mb_condition_logic", "mb_normalize_icd10",
             "mb_flag_users", "mb_compare",
             # groups/subgroups layer (2026-10-06): raw folder read
             "mb_codelist_raw",
             # exclusion rule table internals (section 48, 2026-10-18)
             "mb_exclusion_parse_person_rule",
             "mb_exclusion_validate_rules")) {
  assign(nm, get(nm, envir = asNamespace("regmorbidity")))
}

# The package's R/ folder, for the checks that read source files (ASCII,
# help text). From a source tree it is SRC_ROOT/R. Under R CMD check the
# source sits next to the tests, in <pkg>.Rcheck/00_pkg_src/<pkg>/R. NA if
# neither exists; those checks then SKIP and say so, never pass silently.
SRC_R_DIR <- c(if (!is.na(SRC_ROOT)) file.path(SRC_ROOT, "R"),
               file.path("..", "00_pkg_src", "regmorbidity", "R"))
SRC_R_DIR <- c(SRC_R_DIR[dir.exists(SRC_R_DIR)], NA_character_)[1]

## 0.2 ok() and skip() ----
# Deliberately minimal - no testthat dependency, so the suite runs anywhere R
# does, including a locked-down analysis server.
#
# Failures are counted, so the script can end with an error (see the end of
# the file). Without that, R CMD check reports the tests as OK even when a
# line says FAIL, because it only looks at whether the script errored.
#
# The check is evaluated inside tryCatch: a check that throws an error is one
# FAIL that shows the error, and the remaining checks still run. Errors in
# the setup code BETWEEN checks still stop the script; the handler below then
# says how far it got, so a short run is never mistaken for a full one.
n_passed <- 0L
n_failed <- 0L
n_skipped <- 0L
ok <- function(label, cond) {
  result <- tryCatch(isTRUE(cond), error = function(e) e)
  if (inherits(result, "error")) {
    n_failed <<- n_failed + 1L
    cat("  FAIL  ", label, "\n          error:", conditionMessage(result), "\n")
    return(invisible(FALSE))
  }
  if (result) n_passed <<- n_passed + 1L else n_failed <<- n_failed + 1L
  cat(if (result) "  PASS  " else "  FAIL  ", label, "\n")
  invisible(result)
}
skip <- function(reason) {
  n_skipped <<- n_skipped + 1L
  cat("  SKIP  ", reason, "\n")
}
# Only in a script run: interactively the handler would outlive the suite.
# It must end with q(status = 1). An error handler that just returns lets a
# script run carry on after the error, and exit 0 as if all was well.
if (!interactive()) {
  options(error = function() {
    cat("\nSTOPPED EARLY by an error outside ok(), after", n_passed,
        "PASS,", n_failed, "FAIL,", n_skipped, "SKIP. Later checks did not run.\n")
    q("no", status = 1, runLast = FALSE)
  })
}
# 1. Code lists ----

cat("\n=== 1. code list loads and validates ===\n")
codes <- mb_codelist(CODES)
# The default load is group-level keys only: the subgroups listed in
# condition_groups.csv (diabetes_type1, diabetes_type2, asthma, copd,
# rheumatoid_arthritis, hypothyroidism, hyperthyroidism) are opt-in through
# subgroups= (Sara 2026-10-06 / thyroid subgroups 2026-10-07).
#
# Key and row totals are DERIVED from the CSV files and condition_groups.csv,
# not hard-coded. The lists are working drafts, and a hard-coded total failed
# on every intended edit (five false FAILs on 2026-10-18; adding one CSV still
# broke three checks after that). What must hold whatever the lists say:
# every CSV is one key and every row is read; the default load is every key
# that is not a subgroup; and overlap resolution drops exactly the rows whose
# overlap partner is loaded. On 2026-10-18 that was 66 CSVs, 59 default keys,
# 635 raw rows, 590 for the default keys and 586 after dropping the four
# alcohol overlap rows K70/K860/G621/I426. Later the same day nine unused
# cancer categories were removed (C27 C28 C29 C35 C36 C42 C59 C87 C89), giving
# 626, 581 and 577.
raw_all <- mb_codelist_raw(CODES)
csv_files <- list.files(CODES, pattern = "\\.csv$", full.names = TRUE)
csv_rows <- sum(vapply(csv_files, function(f)
  nrow(utils::read.csv(f, colClasses = "character")), integer(1)))
groups_tab <- mb_condition_groups(CODES)
subgroup_keys <- groups_tab$condition[groups_tab$level == "subgroup"]
ok("default load is every CSV key except the subgroups (distress archived)",
   identical(sort(unique(codes$condition)),
             sort(setdiff(unique(raw_all$condition), subgroup_keys))))
ok("raw folder read: one key per CSV, and every CSV row is read",
   length(csv_files) > 0 &&
     length(unique(raw_all$condition)) == length(csv_files) &&
     nrow(raw_all) == csv_rows)
default_raw <- raw_all[raw_all$condition %in% codes$condition, ]
ok("default load with resolve_overlaps=FALSE keeps every row of its keys",
   nrow(mb_codelist(CODES, resolve_overlaps = FALSE)) == nrow(default_raw))
# Rows a resolved load must drop: an overlap partner that is also loaded.
n_overlap_dropped <- function(raw_rows, loaded) {
  ov <- trimws(as.character(raw_rows$overlap))
  sum(!is.na(ov) & nzchar(ov) & ov %in% loaded)
}
ok("default overlap resolution drops exactly the rows whose partner is loaded",
   nrow(default_raw) - nrow(codes) ==
     n_overlap_dropped(default_raw, unique(codes$condition)))
ok("with the bundled lists those are the 4 alcohol overlap rows",
   nrow(default_raw) - nrow(codes) == 4 &&
     identical(sort(setdiff(default_raw$code[default_raw$condition == "alcohol"],
                            codes$code[codes$condition == "alcohol"])),
               c("G621", "I426", "K70", "K860")))
ok("pain needs 4",  unique(codes$min_prescriptions[codes$condition == "pain"]) == 4)
ok("window 365",    unique(codes$window_days[codes$condition == "hypertension"]) == 365)
ok("HTN excludes C02CA (prostate ATC)",
   any(codes$condition == "hypertension" & codes$code == "C02CA" & codes$exclude))
ok("distress absent from default bundled set (Sara 2026-09-28)",
   !"distress" %in% codes$condition)
ok("epilepsy ICD is G40-G41 only",
   identical(sort(unique(codes$code[codes$condition == "epilepsy" &
                                    codes$vocab_id == "ICD10"])),
             c("G40", "G41")))
# Widened 2026-10-02 from Prior's I50 alone; see CODELIST_REVIEW.md section 6.
ok("heart_failure is I50 plus the Prigge/RUKS codes",
   identical(sort(unique(codes$code[codes$condition == "heart_failure"])),
             c("I110", "I130", "I132", "I420", "I426", "I427", "I50")))
# Ambiguous for everyone, so removed by code (EXCLUSION_SCHEMA.md section 4).
ok("hypertension excludes loop diuretics C03C and sacubitril/valsartan C09DX04",
   all(c("C03C", "C09DX04") %in%
       codes$code[codes$condition == "hypertension" & codes$exclude]))
ok("epilepsy excludes gabapentin N03AX12 and pregabalin N03AX16",
   all(c("N03AX12", "N03AX16") %in%
       codes$code[codes$condition == "epilepsy" & codes$exclude]))
# Every code must say where it came from, so a study can cite it.
ok("every bundled code has a source",
   !any(is.na(codes$source) | !nzchar(codes$source)))
# GLP-1 and SGLT2 drugs are prescribed without diabetes (RUKS 2024, osdc).
ok("diabetes excludes GLP-1 RA, dapagliflozin, empagliflozin, tirzepatide",
   all(c("A10BJ", "A10BK01", "A10BK03", "A10BX16") %in%
       codes$code[codes$condition == "diabetes" & codes$exclude]))
# Prior's N03/N11 and Prigge's hypertensive kidney codes; N19 left out on purpose.
ok("ckd is N18, N03, N11 and I12.0/I13.1/I13.2, without N19",
   identical(sort(unique(codes$code[codes$condition == "ckd"])),
             c("I120", "I131", "I132", "N03", "N11", "N18")))
ok("mb_codelist(conditions=) keeps named conditions",
   identical(sort(unique(mb_codelist(CODES, conditions = c("pain", "migraine"))$condition)),
             c("migraine", "pain")))
ok("mb_codelist(conditions=) refuses unknown names",
   inherits(try(mb_codelist(CODES, conditions = "not_a_condition"), silent = TRUE),
            "try-error"))

# C02CA is prostate; HTN must not count it even though C02C would match.
c02ca_lmdb <- data.frame(
  pnr = c("x","x","y","y"),
  atc = c("C02CA01","C02CA01","C09AA05","C09AA05"),
  atc2 = c("C02","C02","C09","C09"),
  eksd = as.Date(c("2010-01-01","2010-02-01","2010-01-01","2010-02-01")),
  stringsAsFactors = FALSE
)
c02ca_htn <- mb_extract_medication(c02ca_lmdb, "hypertension", codes = codes,
                                   from = as.Date("1990-01-01"),
                                   verbose = FALSE)[["hypertension"]]
c02ca_pros <- mb_extract_medication(c02ca_lmdb, "prostate", codes = codes,
                                    from = as.Date("1990-01-01"),
                                    verbose = FALSE)[["prostate"]]
ok("C02CA01 does not count as hypertension (exclude row)",
   !"x" %in% c02ca_htn$pnr)
ok("C09AA05 still counts as hypertension",
   "y" %in% c02ca_htn$pnr)
ok("C02CA01 still counts as prostate",
   "x" %in% c02ca_pros$pnr)
# 1b. Overlap column ----

cat("\n=== 1b. overlap column ===\n")
# Alcohol alone: partner set is only "alcohol", so organ-owned codes stay.
alc_alone <- mb_codelist(CODES, conditions = "alcohol")
alc_codes <- alc_alone$code[alc_alone$condition == "alcohol"]
ok("alcohol alone keeps K70, K860, G621, I426",
   all(c("K70", "K860", "G621", "I426") %in% alc_codes))

# Alcohol + liver: only K70 is owned by a loaded partner.
alc_liver <- mb_codelist(CODES, conditions = c("alcohol", "liver"))
alc_with_liver <- alc_liver$code[alc_liver$condition == "alcohol"]
ok("alcohol+liver drops K70 from alcohol",
   !"K70" %in% alc_with_liver)
ok("alcohol+liver keeps K860, G621, I426 on alcohol",
   all(c("K860", "G621", "I426") %in% alc_with_liver))
ok("alcohol+liver still has K70 on liver",
   "K70" %in% alc_liver$code[alc_liver$condition == "liver"])

# All four partners loaded: every alcohol overlap row is dropped.
partners <- c("alcohol", "liver", "chronic_pancreatitis", "neuropathy",
              "heart_failure")
alc_all <- mb_codelist(CODES, conditions = partners)
alc_after <- alc_all$code[alc_all$condition == "alcohol"]
ok("alcohol+all partners drops K70, K860, G621, I426 from alcohol",
   !any(c("K70", "K860", "G621", "I426") %in% alc_after))

# resolve_overlaps = FALSE keeps every alcohol overlap row even with partners.
alc_keep <- mb_codelist(CODES, conditions = partners, resolve_overlaps = FALSE)
ok("resolve_overlaps=FALSE keeps all four alcohol overlap codes",
   all(c("K70", "K860", "G621", "I426") %in%
       alc_keep$code[alc_keep$condition == "alcohol"]))

# A finished data frame is never re-resolved: passing the resolve_overlaps=FALSE
# frame back in keeps the rows (internal callers rely on this).
ok("a data frame passed back in keeps its overlap rows",
   all(c("K70", "K860", "G621", "I426") %in%
       mb_codelist(alc_keep, resolve_overlaps = FALSE)$code))

# Validation: a space in overlap is not a legal condition key.
bad_ov <- data.frame(
  condition = c("a", "a"),
  vocab_id = c("ICD10", "ICD10"),
  code = c("X01", "X02"),
  exclude = c(FALSE, FALSE),
  overlap = c("", "bad partner"),
  min_prescriptions = c(1L, 1L),
  window_days = c(NA_integer_, NA_integer_),
  stringsAsFactors = FALSE
)
ok("overlap with a space fails validation",
   inherits(try(mb_validate_codelist(bad_ov, quiet = TRUE), silent = TRUE),
            "try-error"))

# exclude=TRUE rows added for psoriasis / hypertension (not overlap).
ok("psoriasis has L405 as exclude=TRUE",
   any(codes$condition == "psoriasis" & codes$code == "L405" & codes$exclude))
ok("hypertension has C02AC02 as exclude=TRUE",
   any(codes$condition == "hypertension" & codes$code == "C02AC02" &
       codes$exclude))
ok("hypertension has C02KX as exclude=TRUE",
   any(codes$condition == "hypertension" & codes$code == "C02KX" &
       codes$exclude))
# 1c. Groups and subgroups ----

cat("\n=== 1c. groups and subgroups ===\n")
# Two levels only. A person is counted under a group OR under its subgroups,
# never both (Sara 2026-10-06). condition_groups.csv drives the choice.
# depression and anxiety added 2026-12-17 (DECISIONS 6.29).
SUBGROUPS <- c("diabetes_type1", "diabetes_type2", "asthma", "copd",
               "rheumatoid_arthritis", "hypothyroidism", "hyperthyroidism",
               "depression", "anxiety")
keys_of <- function(x) sort(unique(x$condition))

# Default: groups only. No subgroup key is loaded; the groups they belong to are.
ok("default load has no subgroup keys",
   !any(SUBGROUPS %in% codes$condition))
ok("default load keeps diabetes, pulmonary, thyroid and connective_tissue",
   all(c("diabetes", "pulmonary", "thyroid", "connective_tissue") %in%
       codes$condition))
ok("default connective_tissue still has M05 and M06 (RA not loaded)",
   all(c("M05", "M06") %in%
       codes$code[codes$condition == "connective_tissue"]))

# subgroups = TRUE: every built subgroup in; diabetes, pulmonary and thyroid out
# (their subgroups replace them); connective_tissue stays but loses M05/M06
# through overlap=rheumatoid_arthritis.
# Rows derived as in section 1: every raw row of the loaded keys, minus the 4
# alcohol overlap rows and connective_tissue's M05/M06 (598 on 2026-10-18).
sub_all <- mb_codelist(CODES, subgroups = TRUE)
sub_raw <- raw_all[raw_all$condition %in% sub_all$condition, ]
replaced_groups <- unique(groups_tab$subgroup_of[
  groups_tab$level == "subgroup" &
    toupper(as.character(groups_tab$replaces_group)) %in% "TRUE"])
ok("subgroups=TRUE: every key except the replaced groups, minus overlap rows",
   identical(sort(unique(sub_all$condition)),
             sort(setdiff(unique(raw_all$condition), replaced_groups))) &&
     nrow(sub_all) == nrow(sub_raw) -
       n_overlap_dropped(sub_raw, unique(sub_all$condition)))
ok("subgroups=TRUE loads all nine subgroups",
   all(SUBGROUPS %in% sub_all$condition))
ok("subgroups=TRUE drops diabetes, pulmonary and thyroid",
   !any(c("diabetes", "pulmonary", "thyroid") %in% sub_all$condition))
ok("subgroups=TRUE keeps connective_tissue",
   "connective_tissue" %in% sub_all$condition)
ok("subgroups=TRUE: connective_tissue has no M05/M06",
   !any(c("M05", "M06") %in%
        sub_all$code[sub_all$condition == "connective_tissue"]))
ok("subgroups=TRUE: M05/M06 counted under rheumatoid_arthritis",
   identical(sort(sub_all$code[sub_all$condition == "rheumatoid_arthritis"]),
             c("M05", "M06")))
ok("subgroups=TRUE: no ICD/ATC code row is in both a group and its subgroup",
   !length(intersect(sub_all$code[sub_all$condition == "connective_tissue"],
                     sub_all$code[sub_all$condition == "rheumatoid_arthritis"])))

# A character vector picks named subgroups only. diabetes_type1 alone
# replaces diabetes (replaces_group = TRUE) and nothing else changes.
t1 <- mb_codelist(CODES, subgroups = "diabetes_type1")
ok("subgroups='diabetes_type1': type1 in, diabetes and type2 out",
   "diabetes_type1" %in% t1$condition &&
   !any(c("diabetes", "diabetes_type2") %in% t1$condition))
ok("subgroups='diabetes_type1': pulmonary untouched",
   "pulmonary" %in% t1$condition && !any(c("asthma", "copd") %in% t1$condition))
t1_only <- mb_codelist(CODES, conditions = "diabetes_type1")
ok("conditions='diabetes_type1' loads just that key",
   identical(keys_of(t1_only), "diabetes_type1"))

# Naming both a group and its subgroup: the group is dropped, with a message.
both_msg <- NULL
both <- withCallingHandlers(
  mb_codelist(CODES, conditions = c("diabetes", "diabetes_type2")),
  message = function(m) {
    both_msg <<- c(both_msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
ok("c('diabetes','diabetes_type2') never double counts: diabetes dropped",
   identical(keys_of(both), "diabetes_type2"))
ok("dropping the group says so in a message",
   any(grepl("dropped 'diabetes'", both_msg, fixed = TRUE)))
# conditions + subgroups = TRUE: subgroups of the named groups come in.
dm_sub <- mb_codelist(CODES, conditions = "diabetes", subgroups = TRUE)
ok("conditions='diabetes', subgroups=TRUE gives type1 + type2, no diabetes",
   identical(keys_of(dm_sub), c("diabetes_type1", "diabetes_type2")))
# RA is not a replacing subgroup: naming both keeps both, minus M05/M06.
ra_ct <- mb_codelist(CODES, conditions = c("connective_tissue",
                                           "rheumatoid_arthritis"))
ok("connective_tissue + rheumatoid_arthritis keeps both keys",
   identical(keys_of(ra_ct), c("connective_tissue", "rheumatoid_arthritis")))
ok("... and M05/M06 sit only under rheumatoid_arthritis",
   !any(c("M05", "M06") %in% ra_ct$code[ra_ct$condition == "connective_tissue"]))
ok("subgroups= rejects an unknown key",
   inherits(try(mb_codelist(CODES, subgroups = "not_a_subgroup"), silent = TRUE),
            "try-error"))
ok("subgroups= rejects a group key",
   inherits(try(mb_codelist(CODES, subgroups = "diabetes"), silent = TRUE),
            "try-error"))

# Subgroup code content (carried over from the donor fine-layer tests).
fine <- mb_codelist(CODES, conditions = SUBGROUPS)
fcodes <- function(k, excl = FALSE) {
  sort(unique(fine$code[fine$condition == k & fine$exclude == excl]))
}
ok("diabetes_type1 is E10 + A10A only (no A10B)",
   identical(fcodes("diabetes_type1"), c("A10A", "E10")))
ok("diabetes_type1 excludes insulin + GLP-1 fixed combinations",
   identical(fcodes("diabetes_type1", TRUE), c("A10AE54", "A10AE56", "A10AE57")))
# Sara 2026-10-06: the three insulin + GLP-1 combinations count as type 2.
ok("diabetes_type2 is E11 + A10B + A10AE54/56/57 (no other A10A, no E12-E14)",
   identical(fcodes("diabetes_type2"),
             c("A10AE54", "A10AE56", "A10AE57", "A10B", "E11")))
ok("diabetes_type2 has the same excludes as the group",
   identical(fcodes("diabetes_type2", TRUE),
             sort(unique(codes$code[codes$condition == "diabetes" & codes$exclude]))))
ok("diabetes subgroups use the group rule (2 in 365 days)",
   all(fine$min_prescriptions[grepl("^diabetes_", fine$condition)] == 2) &&
   all(fine$window_days[grepl("^diabetes_", fine$condition)] == 365))
# Sara 2026-11-21 (TODO B30): R03 AND a diagnosis, as Prior's Stata
# ru_astma / ru_kol, replacing OR lists of diagnoses and RUKS drugs.
x_r03 <- c("R03A", "R03B", "R03C", "R03D")
ok("asthma is J45, J46 AND all of R03",
   identical(fcodes("asthma"), c("J45", "J46", x_r03)) &&
     all(fine$logic[fine$condition == "asthma"] == "AND"))
ok("copd is J40-J44 AND all of R03",
   identical(fcodes("copd"), c("J40", "J41", "J42", "J43", "J44", x_r03)) &&
     all(fine$logic[fine$condition == "copd"] == "AND"))
ok("asthma and copd share all of R03, so one person can be in both",
   identical(intersect(fcodes("asthma"), fcodes("copd")), x_r03))
ok("rheumatoid_arthritis is M05-M06 only",
   identical(fcodes("rheumatoid_arthritis"), c("M05", "M06")))
ok("hypothyroidism is E00, E02, E03 + H03A",
   identical(fcodes("hypothyroidism"), c("E00", "E02", "E03", "H03A")))
ok("hyperthyroidism is E05 + H03B",
   identical(fcodes("hyperthyroidism"), c("E05", "H03B")))
ok("thyroid subgroups use the group rule (2 in 365 days)",
   all(fine$min_prescriptions[fine$condition %in%
                               c("hypothyroidism", "hyperthyroidism")] == 2) &&
   all(fine$window_days[fine$condition %in%
                        c("hypothyroidism", "hyperthyroidism")] == 365))
ok("no code is in both hypothyroidism and hyperthyroidism",
   !length(intersect(fcodes("hypothyroidism"), fcodes("hyperthyroidism"))))
thy_only <- mb_codelist(CODES, subgroups = c("hypothyroidism", "hyperthyroidism"))
ok("subgroups=c(hypothyroidism,hyperthyroidism) drops thyroid",
   all(c("hypothyroidism", "hyperthyroidism") %in% thy_only$condition) &&
   !"thyroid" %in% thy_only$condition)
# Prior's E061-E069 is a Stata string range; E066-E068 are not ICD-10 codes
# and were removed on 2026-10-18 (they matched nothing). See also 1e.
ok("thyroid group has Prior's list, valid E06 codes only",
   identical(sort(unique(codes$code[codes$condition == "thyroid"])),
             c("E00", "E01", "E02", "E03", "E04", "E05",
               "E061", "E062", "E063", "E064", "E065", "E069",
               "E07", "H03A", "H03B", "H03C")))
# The pulmonary pin (R03 only, Sara 2026-10-18) lives in 1e.1, once.

# condition_groups.csv itself.
grp <- mb_condition_groups(CODES)
ok("mb_condition_groups() returns the table",
   is.data.frame(grp) && nrow(grp) > 0)
ok("condition_groups.csv level is group or subgroup",
   all(grp$level %in% c("group", "subgroup")))
ok("every built row has a CSV; planned rows may not",
   all(grp$available[grp$status == "built"]))
ok("the nine subgroups are level = subgroup",
   setequal(grp$condition[grp$level == "subgroup" & grp$available], SUBGROUPS))
ok("gout and osteoporosis are in the musculoskeletal coarse group",
   all(c("gout", "osteoporosis") %in%
       grp$condition[grp$group == "musculoskeletal"]))
ok("subgroup_of names a bundled group for every built subgroup",
   all(grp$subgroup_of[grp$level == "subgroup" & grp$available] %in%
       raw_all$condition))

# A custom folder without condition_groups.csv loads everything, no error.
cust <- file.path(tempdir(), "custom_no_groups")
unlink(cust, recursive = TRUE)
dir.create(cust)
for (k in c("diabetes", "diabetes_type1", "pulmonary", "asthma")) {
  file.copy(file.path(CODES, paste0(k, ".csv")), cust)
}
cust_cl <- mb_codelist(cust)
ok("custom folder without condition_groups.csv loads every CSV",
   identical(keys_of(cust_cl),
             c("asthma", "diabetes", "diabetes_type1", "pulmonary")))
cust_msg <- NULL
withCallingHandlers(
  invisible(mb_condition_groups(cust)),
  message = function(m) {
    cust_msg <<- c(cust_msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
ok("mb_condition_groups() on a folder without the file says so",
   is.null(suppressMessages(mb_condition_groups(cust))) && length(cust_msg) > 0)
# 1d. congenital_other ----

cat("\n=== 1d. congenital_other ===\n")
# Hvidberg 2016 Q chapter minus EUROCAT minor anomalies (Sara 2026-10-06).
cong <- mb_codelist(CODES, conditions = "congenital_other")
# Counts derived from the CSV (84 include + 83 exclude rows on 2026-10-18).
cong_csv <- utils::read.csv(file.path(CODES, "congenital_other.csv"),
                            colClasses = "character")
ok("congenital_other loads every row, includes and excludes alike",
   nrow(cong) == nrow(cong_csv) &&
     sum(cong$exclude) == sum(toupper(cong_csv$exclude) == "TRUE") &&
     sum(!cong$exclude) > 0 && sum(cong$exclude) > 0)
ok("congenital_other has no Q90 (Down syndrome has its own key)",
   !any(startsWith(cong$code, "Q90")))
ok("congenital_other has no G80 (cerebral palsy is not congenital)",
   !any(startsWith(cong$code, "G80")))
ok("Q250 and Q256 are exclude=TRUE for everyone (Sara 2026-10-07)",
   all(c("Q250","Q256") %in% cong$code[cong$exclude]) &&
   !any(cong$code[!cong$exclude] %in% c("Q250","Q256")))
ok("congenital_other leaves out the whole minor codes Q53 and Q95",
   !any(cong$code %in% c("Q53", "Q95")))
ok("congenital_other is ICD10 only, one record is enough",
   all(cong$vocab_id == "ICD10") && all(cong$min_prescriptions == 1))
ok("every congenital_other row cites a source and a note",
   all(nzchar(cong$source)) && all(nzchar(cong$note)))
ok("every exclude row sits under an included 3-character code",
   all(substr(cong$code[cong$exclude], 1, 3) %in% cong$code[!cong$exclude]))
ok("no other bundled condition shares a Q code with congenital_other",
   !any(startsWith(raw_all$code[raw_all$condition != "congenital_other" &
                                raw_all$condition != "down_syndrome"], "Q")))
# A minor anomaly on its own does not count; a major code does.
cong_lpr <- data.frame(
  pnr = c("minor_only", "major", "major"),
  C_DIAG = c("DQ170", "DQ170", "DQ210"),
  D_INDDTO = as.Date(c("2010-01-01", "2010-01-01", "2011-06-01")),
  stringsAsFactors = FALSE)
cong_hit <- mb_extract_diagnosis(cong_lpr, codes = cong,
                                 verbose = FALSE)$congenital_other
ok("an isolated EUROCAT minor anomaly (Q17.0) does not count",
   !"minor_only" %in% cong_hit$pnr)
ok("a person with a major anomaly (Q21.0) counts",
   "major" %in% cong_hit$pnr)

# 1e. Bundled code-list data, review of 2026-10-18 ----
# Each check below locks in one change to the bundled CSVs made in the review
# of 2026-10-18 (DECISIONS.md section 6). The CSVs are working drafts, so these
# are expected to change again - but only on purpose, with this file updated in
# the same edit.

cat("\n=== 1e. bundled code-list data (2026-10-18) ===\n")
cl18 <- mb_codelist(CODES)
cl18_sub <- mb_codelist(CODES, subgroups = TRUE)
cl18_raw <- mb_codelist_raw(CODES)
codes_of <- function(tab, cond, vocab = NULL) {
  keep <- tab$condition == cond & !tab$exclude
  if (!is.null(vocab)) keep <- keep & tab$vocab_id == vocab
  sort(unique(tab$code[keep]))
}

## 1e.1 Pulmonary is ATC R03 only (Sara 2026-10-18, decision 2) ----
# Prior's main category, Anders's ruling and the Stata (r_lunge = l_inhal) all
# say R03 only. The J40-J46 arm shipped as ordinary rows, so one hospital
# bronchitis contact made a lifelong chronic pulmonary case.
ok("pulmonary default is R03A-R03D and nothing else",
   identical(codes_of(cl18, "pulmonary"), c("R03A", "R03B", "R03C", "R03D")))
ok("pulmonary has no ICD-10 rows at all (bundled file, before any loading)",
   !any(cl18_raw$condition == "pulmonary" & cl18_raw$vocab_id == "ICD10"))
# The subgroups keep the codes Anders ruled for the subcategories.
ok("asthma subgroup keeps J45 and J46",
   identical(codes_of(cl18_sub, "asthma", "ICD10"), c("J45", "J46")))
ok("copd subgroup keeps J40-J44",
   identical(codes_of(cl18_sub, "copd", "ICD10"),
             c("J40", "J41", "J42", "J43", "J44")))
# End to end: a diagnosis alone no longer makes a pulmonary case by default,
# but still makes a copd case when the subgroup is loaded.
pul_lpr <- data.frame(
  pnr      = c("bronchitis", "copd_dx"),
  C_DIAG   = c("DJ40", "DJ449"),
  D_INDDTO = as.Date(c("2010-01-01", "2012-05-05")),
  stringsAsFactors = FALSE)
pul_def <- mb_extract_diagnosis(pul_lpr, codes = cl18[cl18$vocab_id == "ICD10", ],
                                verbose = FALSE)
# The loaded ICD-10 list has no pulmonary key at all, which the check before
# already says; this one guards the end-to-end result, and that pulmonary is
# not run under another name.
ok("a J40/J44 diagnosis alone gives no default pulmonary case",
   !"pulmonary" %in% names(pul_def) &&
     !any(vapply(pul_def, function(x) any(c("bronchitis", "copd_dx") %in% x$pnr),
                 logical(1))))
pul_sub <- mb_extract_diagnosis(pul_lpr,
                                codes = cl18_sub[cl18_sub$vocab_id == "ICD10", ],
                                verbose = FALSE)
ok("the same J44 diagnosis is a copd case with subgroups = TRUE",
   "copd_dx" %in% pul_sub$copd$pnr)

## 1e.2 back_disease drops the symptom codes M53 and M54 (decision 3) ----
# One acute low-back-pain contact (M54.5) used to make a lifelong case.
ok("back_disease is M47, M50, M51 only",
   identical(codes_of(cl18, "back_disease"), c("M47", "M50", "M51")))
back_lpr <- data.frame(
  pnr      = c("low_back_pain", "disc"),
  C_DIAG   = c("DM545", "DM511"),
  D_INDDTO = as.Date(c("2015-02-02", "2016-03-03")),
  stringsAsFactors = FALSE)
back_hit <- mb_extract_diagnosis(back_lpr,
                                 codes = cl18[cl18$condition == "back_disease", ],
                                 verbose = FALSE)$back_disease
ok("one M54.5 low-back-pain contact is not back_disease",
   !"low_back_pain" %in% back_hit$pnr)
ok("an M51 disc disorder still is", "disc" %in% back_hit$pnr)

## 1e.3 autism adds F84.8 and F84.9 (decision 4) ----
# Danish child psychiatry records much autism as F84.8/F84.9; Prigge's UK list
# (F84.0, F84.1, F84.5) undercounts in Danish data.
ok("autism is F84.0, F84.1, F84.5, F84.8, F84.9",
   identical(codes_of(cl18, "autism"),
             c("F840", "F841", "F845", "F848", "F849")))
autism_new_src <- cl18$source[cl18$condition == "autism" &
                              cl18$code %in% c("F848", "F849")]
ok("the two new autism rows carry a source",
   length(autism_new_src) == 2L && all(nzchar(autism_new_src)))
ok("Rett syndrome F84.2 is still not autism",
   !any(startsWith(codes_of(cl18, "autism"), "F842")))

## 1e.4 thyroid: E066-E068 are not ICD-10 codes ----
# Prior's E061-E069 is a Stata string range; ICD-10 E06 has .0-.5 and .9 only.
ok("thyroid lists no E066, E067 or E068",
   !any(c("E066", "E067", "E068") %in% cl18_raw$code))
# That thyroid keeps E061-E065 and E069 is pinned with the full list in 1c.

## 1e.5 Notes match the rows they describe ----
ok("dementia notes no longer say G31 was skipped (G310/G318 are present)",
   !any(grepl("G31 NEW skipped", cl18_raw$note, fixed = TRUE)) &&
   all(c("G310", "G318") %in% codes_of(cl18, "dementia")))
ok("liver notes no longer say K75 was skipped (K754 is present)",
   !any(grepl("K760/K75 NEW skipped", cl18_raw$note, fixed = TRUE)) &&
   "K754" %in% codes_of(cl18, "liver"))
# Internal shorthand that means nothing to a user, and that survived in
# anemia and parkinson after the dementia and liver fixes above.
ok("no shipped note says 'NEW skipped', 'pending Sara' or 'future exclusion engine'",
   !any(grepl("NEW skipped|pending Sara|future exclusion engine",
              cl18_raw$note)))
ok("no copd/asthma note justifies a code by mirroring the pulmonary group",
   !any(grepl("mirror the pulmonary|match the pulmonary ICD arm|Same code as the group",
              cl18_raw$note[cl18_raw$condition %in% c("copd", "asthma")])))

## 1e.6 hypertension guard rows ----
# C04A departs from Prior (l_bt includes C04), so it must not cite Prior2016.
htn_raw <- cl18_raw[cl18_raw$condition == "hypertension", ]
ok("hypertension C04A exclude row does not cite Prior2016",
   !grepl("Prior2016", htn_raw$source[htn_raw$code == "C04A"], fixed = TRUE))
ok("C03C and C04A exclude rows are marked as documentation and guard rows",
   all(grepl("guard row", htn_raw$note[htn_raw$code %in% c("C03C", "C04A")],
             ignore.case = TRUE)))

## 1e.7 Every bundled CSV uses LF line endings ----
# congenital_other.csv was CRLF; R reads it, but diffs and other tools do not.
# Every shipped CSV, not only the code lists: exclusion_rules.csv was CRLF
# too, and condition_groups.csv sits next to them.
crlf <- vapply(list.files(dirname(CODES), pattern = "\\.csv$",
                          full.names = TRUE, recursive = TRUE),
               function(f) {
                 bytes <- readBin(f, "raw", file.info(f)$size)
                 any(bytes == as.raw(13L))
               }, logical(1))
ok("no shipped CSV contains a carriage return",
   length(crlf) > length(list.files(CODES, pattern = "\\.csv$")) && !any(crlf))

# 2. Validation ----

cat("\n=== 2. validation catches silent mistakes ===\n")
bad <- codes; bad$min_prescriptions[bad$condition == "hypertension"][1] <- 3L
ok("conflicting rule rejected",
   inherits(try(mb_validate_codelist(bad, quiet = TRUE), silent = TRUE), "try-error"))
bad2 <- codes; bad2$exclude[bad2$condition == "thyroid"] <- TRUE
ok("exclude-only condition rejected",
   inherits(try(mb_validate_codelist(bad2, quiet = TRUE), silent = TRUE), "try-error"))
# 3. One CSV per disease ----

cat("\n=== 3. one CSV per disease ===\n")
d <- file.path(tempdir(), "per_disease")
unlink(d, recursive = TRUE)
dir.create(d, recursive = TRUE)
roundtrip_conditions <- c("hypertension", "migraine")
small <- codes[codes$condition %in% roundtrip_conditions,
               MB_CODELIST_COLS, drop = FALSE]
for (condition in roundtrip_conditions) {
  utils::write.csv(small[small$condition == condition, , drop = FALSE],
                   file.path(d, paste0(condition, ".csv")),
                   row.names = FALSE, na = "")
}
back <- mb_codelist(d)
ok("2 condition files written", length(list.files(d, pattern = "\\.csv$") ) == 2)
ok("selected conditions round-trip identically",
   isTRUE(all.equal(small[order(small$condition, small$code), MB_CODELIST_COLS],
                    back[order(back$condition, back$code), MB_CODELIST_COLS],
                    check.attributes = FALSE)))

# a user-added file with no `condition` column: name comes from the file name
write.csv(data.frame(vocab_id = "ATC", code = "M04", min_prescriptions = 2,
                     window_days = 365),
          file.path(d, "gigt.csv"), row.names = FALSE)
back2 <- mb_codelist(d)
ok("condition taken from file name", "gigt" %in% back2$condition)
# 4. The prescription rule ----

cat("\n=== 4. the 2-prescription rule ===\n")
# p1: two C09 a month apart          -> qualifies, onset = 2nd
# p2: two C09 three years apart      -> outside a 365-day window, no onset
# p3: two boxes on the SAME day      -> one dispensing after dedupe, no onset
# p4: one C09 only                   -> no onset
lmdb <- data.frame(
  pnr  = c("p1","p1", "p2","p2", "p3","p3", "p4"),
  atc  = c("C09AA05","C09CA01", "C09AA05","C09AA05", "C09AA05","C09CA01", "C09AA05"),
  atc2 = "C09",
  eksd = as.Date(c("2010-01-10","2010-02-10", "2010-01-10","2013-01-10",
                   "2010-05-01","2010-05-01", "2010-01-10")),
  year = c(2010,2010, 2010,2013, 2010,2010, 2010),
  stringsAsFactors = FALSE
)
res <- mb_extract_medication(lmdb, "hypertension", codes = codes, verbose = FALSE,
                           from = as.Date("1990-01-01"))[["hypertension"]]
ok("only p1 qualifies", identical(res$pnr, "p1"))
ok("onset = 2nd dispensing", res$onset_date == as.Date("2010-02-10"))
ok("p3 same-day pair does not qualify", !"p3" %in% res$pnr)

res_nodedupe <- mb_extract_medication(lmdb, "hypertension", codes = codes,
                                   dedupe_same_day = FALSE, verbose = FALSE,
                           from = as.Date("1990-01-01"))[["hypertension"]]
ok("without dedupe, p3 would qualify", "p3" %in% res_nodedupe$pnr)

res_nowin <- mb_extract_medication(lmdb, "hypertension",
                                codes = transform(codes, window_days = NA_integer_),
                                verbose = FALSE,
                           from = as.Date("1990-01-01"))[["hypertension"]]
ok("with no window, p2 qualifies too", all(c("p1","p2") %in% res_nowin$pnr))
# 5. Two-stage matching ----

cat("\n=== 5. stage 2 separates codes sharing a stage-1 prefix ===\n")
# N02A = pain, N02C = migraine. Both sit under atc2 = "N02".
lmdb2 <- data.frame(
  pnr  = c(rep("a", 4), rep("b", 2)),
  atc  = c("N02AA05","N02AA05","N02AA05","N02AA05", "N02CC01","N02CC01"),
  atc2 = "N02",
  eksd = as.Date(c("2010-01-01","2010-02-01","2010-03-01","2010-04-01",
                   "2010-01-01","2010-02-01")),
  year = 2010, stringsAsFactors = FALSE
)
r <- mb_extract_medication(lmdb2, c("pain","migraine"), codes = codes, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("pain finds only a", identical(r$pain$pnr, "a"))
ok("migraine finds only b", identical(r$migraine$pnr, "b"))
ok("pain onset = 4th (min_prescriptions = 4)",
   r$pain$onset_date == as.Date("2010-04-01"))
# 6. Anchoring ----

cat("\n=== 6. anchoring ===\n")
# An unanchored 'C09' would also match a code that merely contains it.
lmdb3 <- data.frame(pnr = c("x","x"), atc = c("XC09AA","XC09AA"), atc2 = "C09",
                    eksd = as.Date(c("2010-01-01","2010-02-01")), year = 2010,
                    stringsAsFactors = FALSE)
r3 <- mb_extract_medication(lmdb3, "hypertension", codes = codes, verbose = FALSE,
                           from = as.Date("1990-01-01"))[["hypertension"]]
ok("mid-string match rejected", nrow(r3) == 0)
# 7. Checkpoint and resume ----

cat("\n=== 7. checkpoint and resume ===\n")
od <- file.path(tempdir(), "out"); unlink(od, recursive = TRUE)
s1 <- mb_extract_medication(lmdb, c("hypertension","dyslipidemia"), codes = codes,
                         outdir = od, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("two files written", length(list.files(od, pattern = "\\.rds$")) == 2)
ok("both marked done", all(s1$status == "done"))
s2 <- mb_extract_medication(lmdb, c("hypertension","dyslipidemia"), codes = codes,
                         outdir = od, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("second run skips both", all(s2$status == "skipped"))
s3 <- mb_extract_medication(lmdb, c("hypertension","dyslipidemia"), codes = codes,
                         outdir = od, resume = FALSE, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("resume = FALSE re-runs", all(s3$status == "done"))
# 8. Error handling ----

cat("\n=== 8. a failing condition does not kill the batch ===\n")
lmdb_bad <- rbind(lmdb,
                  data.frame(pnr = "p9", atc = "C10AA01", atc2 = "C10",
                             eksd = as.Date("2010-01-01"), year = 2010))
# Any date column that cannot be compared with `from` makes each condition
# fail inside the loop. Until 2026-10-18 this used the text "not-a-date";
# text dates are now checked once before the loop (review code-07, test
# 47.6), so a complex column stands in for "a condition that errors".
lmdb_bad$eksd <- complex(real = 1, imaginary = 1)
sfail <- suppressWarnings(
  mb_extract_medication(lmdb_bad, c("hypertension","dyslipidemia"), codes = codes,
                     outdir = od, resume = FALSE, verbose = FALSE,
                           from = as.Date("1990-01-01")))
ok("errors recorded, loop continues", nrow(sfail) == 2 && all(sfail$status == "error"))

# A missing column is a configuration error and should stop before the loop.
ok("missing column fails fast",
   inherits(try(mb_extract_medication(lmdb, "hypertension", codes = codes,
                                   date_col = "NOPE", verbose = FALSE,
                           from = as.Date("1990-01-01")),
                silent = TRUE), "try-error"))
# 9. Combining output ----

cat("\n=== 9. load back, widen, count ===\n")
unlink(od, recursive = TRUE)
mb_extract_medication(lmdb2, c("pain","migraine"), codes = codes, outdir = od,
                   verbose = FALSE,
                           from = as.Date("1990-01-01"))
long <- mb_load_conditions(od)
ok("2 person-condition rows", nrow(long) == 2)
wide <- mb_to_wide(long, id_col = "pnr")
ok("one column per condition", all(c("pain","migraine") %in% names(wide)))
cnt <- mb_count_conditions(wide, id_col = "pnr")
ok("each person has 1 condition", all(cnt$n_conditions == 1))
ok("nobody multimorbid", !any(cnt$multimorbid))
cnt_early <- mb_count_conditions(wide, id_col = "pnr", as_of = "2010-01-15")
ok("as_of excludes later onsets", sum(cnt_early$n_conditions) == 0)

## 9b. a date per person (index date) ----
# The bug this section exists for: joined onto a cohort, the old function
# counted EVERY non-id column as a condition, so the index date itself (and
# sex, age, ...) each added one to everyone's count, with no error.
cat("\n=== 9b. mb_count_conditions with an index date per person ===\n")
idx_long <- data.frame(
  pnr        = c("a", "a", "b"),
  condition  = c("diabetes", "ihd", "ihd"),
  onset_date = as.Date(c("2010-01-01", "2018-01-01", "2015-01-01")),
  stringsAsFactors = FALSE
)
idx_cohort <- data.frame(
  pnr        = c("a", "b", "c"),
  sex        = c(1, 2, 1),
  index_date = as.Date(c("2015-01-01", "2015-01-01", "2016-01-01")),
  stringsAsFactors = FALSE
)
idx_wide <- merge(idx_cohort, mb_to_wide(idx_long), by = "pnr", all.x = TRUE)
idx_cnt <- mb_count_conditions(idx_wide, as_of = "index_date", verbose = FALSE)
idx_n <- setNames(idx_cnt$n_conditions, idx_cnt$pnr)

ok("index_date and sex are not counted as conditions (regression)",
   idx_n[["a"]] == 1 && idx_n[["c"]] == 0)
ok("a person with no conditions counts 0, not NA",
   idx_n[["c"]] == 0)
ok("onset ON the index date is not counted by default (strictly before)",
   idx_n[["b"]] == 0)
ok("include_same_day = TRUE counts an onset on the index date",
   mb_count_conditions(idx_wide, as_of = "index_date", include_same_day = TRUE,
                       verbose = FALSE)$n_conditions[idx_wide$pnr == "b"] == 1)
ok("each row uses its own date: a later onset (2018) is not counted for a",
   idx_n[["a"]] == 1)

idx_ind <- mb_count_conditions(idx_wide, as_of = "index_date",
                               indicators = TRUE, verbose = FALSE)
ok("indicators = TRUE gives 0/1 per condition as of the index date",
   identical(idx_ind$diabetes, c(1L, 0L, 0L)) &&
     identical(idx_ind$ihd, c(0L, 0L, 0L)))

ok("the same person twice with two index dates gives two answers",
   identical(mb_count_conditions(
     data.frame(pnr = c("a", "a"),
                index_date = as.Date(c("2012-01-01", "2019-01-01")),
                diabetes = as.Date("2010-01-01"), ihd = as.Date("2018-01-01")),
     as_of = "index_date", verbose = FALSE)$n_conditions, c(1, 2)))

idx_na <- idx_wide
idx_na$index_date[idx_na$pnr == "c"] <- NA
ok("a missing index date gives NA, not 0",
   is.na(mb_count_conditions(idx_na, as_of = "index_date",
                             verbose = FALSE)$n_conditions[idx_na$pnr == "c"]))

ok("conditions = names exactly which columns are counted",
   all(mb_count_conditions(idx_wide, as_of = "index_date",
                           conditions = "diabetes",
                           verbose = FALSE)$n_conditions == c(1, 0, 0)))
ok("a count table (no date columns) is an error, not a wrong count",
   inherits(tryCatch(mb_count_conditions(
     mb_to_wide(transform(idx_long, n_records = 1L), value = "n_records"),
     verbose = FALSE), error = function(e) e), "error"))
# A vector as_of means index_date is counted, so the call also warns about
# it (section 43). That warning is correct and not what this check is about.
ok("as_of of the wrong length is an error",
   inherits(tryCatch(suppressWarnings(mb_count_conditions(
                       idx_wide,
                       as_of = as.Date(c("2015-01-01", "2016-01-01")),
                       verbose = FALSE)),
                     error = function(e) e), "error"))
# 10. flag_users() ----

cat("\n=== 10. flag_users() keeps Jie's calling convention ===\n")
disp <- data.frame(pnr = c("q","q","q"), atc = "C09AA05",
                   eksd = as.Date(c("2010-01-01","2010-02-01","2010-03-01")),
                   stringsAsFactors = FALSE)
f1 <- mb_flag_users(disp, atc, min_prescriptions = 2)
f2 <- mb_flag_users(disp, "atc", min_prescriptions = 2)
ok("bare column name works", nrow(f1) == 1 && f1$onset_date == as.Date("2010-02-01"))
ok("string column name works", identical(f1, f2))
ok("n_records reported",f1$n_records == 3)
# 11. Missing prefilter column ----

cat("\n=== 11. missing prefilter column falls back ===\n")
lmdb4 <- lmdb[, c("pnr","atc","eksd","year")]
r4 <- mb_extract_medication(lmdb4, "hypertension", codes = codes, verbose = FALSE,
                           from = as.Date("1990-01-01"))[["hypertension"]]
ok("still finds p1 without atc2", identical(r4$pnr, "p1"))
# 12. Short codes ----

cat("\n=== 12. codes shorter than the prefilter column ===\n")
short <- rbind(codes[codes$condition == "hypertension", ][1, ])
short$code <- "C0"; short$condition <- "short_code"
lmdb5 <- data.frame(pnr = c("z","z"), atc = c("C09AA05","C01DA02"), atc2 = c("C09","C01"),
                    eksd = as.Date(c("2010-01-01","2010-02-01")), year = 2010,
                    stringsAsFactors = FALSE)
r5 <- mb_extract_medication(lmdb5, "short_code", codes = rbind(codes, short),
                         verbose = FALSE,
                           from = as.Date("1990-01-01"))[["short_code"]]
ok("2-char code matched via full atc column", nrow(r5) == 1 && r5$pnr == "z")
# 13. mb_check_codes() ----

cat("\n=== 13. mb_check_codes finds codes that match nothing ===\n")
chk <- mb_check_codes(lmdb, codes = codes[codes$condition %in% c("hypertension","thyroid"), ])
ok("C09A found",  chk$found[chk$code == "C09A"])
ok("H03A missing", !chk$found[chk$code == "H03A"])
# 14. Provenance ----

cat("\n=== 14. stage-1 prefixes still reproduce dgt_medication.R ===\n")
# If someone edits a code list so its 3-character truncation no longer covers
# Jie's atc2 pattern, the pushed-down filter silently drops rows the codes
# should have caught. Lock the mapping down.
jie_atc2 <- list(
  # C04 left Jie's pattern when C04A (peripheral vasodilators) became an
  # exclude row in the 2026-10-02 review (hypertension.csv, CODELIST_REVIEW.md).
  hypertension = "C02|C03|C07|C08|C09", dyslipidemia = "C10",
  ihd = "C01", diabetes = "A10", thyroid = "H03", pulmonary = "R03",
  allergy = "R06|R01", prostate = "C02|G04", osteoporosis = "M05|G03|H05",
  pain = "N02|M01|M02", migraine = "N02", epilepsy = "N03",
  bipolar = "N05", dementia = "N06"
  # distress (N06A) archived out of default LTC set - Sara 2026-09-28
)
bad <- character(0)
for (cond in names(jie_atc2)) {
  # ICD rows now share files with ATC; provenance check is ATC-only
  cc <- codes$code[codes$condition == cond & !codes$exclude &
                   codes$vocab_id == "ATC"]
  derived <- sort(unique(substr(cc, 1L, 3L)))
  expected <- sort(unique(strsplit(jie_atc2[[cond]], "|", fixed = TRUE)[[1]]))
  if (!identical(derived, expected)) bad <- c(bad, cond)
}
ok("ATC conditions match Jie's atc2 patterns", length(bad) == 0)
if (length(bad)) cat("     mismatched:", paste(bad, collapse = ", "), "\n")
# 15. from/to date window ----

cat("\n=== 15. from/to date window (from required on LMDB) ===\n")
ok("medication from formal still defaults to NULL (runtime error if left)",
   is.null(formals(mb_extract_medication)$from))
ok("to defaults to NULL",   is.null(formals(mb_extract_medication)$to))
ok("batch from formal still defaults to NULL (runtime error if left)",
   is.null(formals(mb_extract_medication_batch)$from))
ok("diagnosis from defaults to NULL",
   is.null(formals(mb_extract_diagnosis)$from))

old <- data.frame(pnr = c("o","o"), atc = "C09AA05", atc2 = "C09",
                  eksd = as.Date(c("1995-01-01","1995-06-01")),
                  stringsAsFactors = FALSE)
ok("NULL from errors on medication extract",
   inherits(try(mb_extract_medication(old, "hypertension", codes = codes,
                           verbose = FALSE), silent = TRUE), "try-error"))
ok("NULL from errors on medication batch extract",
   inherits(try(mb_extract_medication_batch(old, codes = codes,
                           verbose = FALSE), silent = TRUE), "try-error"))
ok("early from keeps the entire register, including 1995",
   nrow(mb_extract_medication(old, "hypertension", codes = codes,
                           from = as.Date("1990-01-01"),
                           verbose = FALSE)[["hypertension"]]) == 1)
ok("from = 1997-01-01 drops 1995 dispensings",
   nrow(mb_extract_medication(old, "hypertension", codes = codes,
                           from = as.Date("1997-01-01"),
                           verbose = FALSE)[["hypertension"]]) == 0)

# Inclusive bounds on both ends, and a mid-window person who qualifies.
win <- data.frame(
  pnr = c("a","a", "b","b", "c","c"),
  atc = "C09AA05", atc2 = "C09",
  eksd = as.Date(c("1999-12-01","2000-01-15",
                   "2000-06-01","2000-07-01",
                   "2001-01-01","2001-02-01")),
  stringsAsFactors = FALSE)
win_res <- mb_extract_medication(win, "hypertension", codes = codes,
                                 from = as.Date("2000-01-01"),
                                 to   = as.Date("2000-12-31"),
                                 verbose = FALSE)[["hypertension"]]
ok("from/to inclusive: person fully inside the window qualifies",
   "b" %in% win_res$pnr)
ok("from/to inclusive: person with both dates after `to` is dropped",
   !"c" %in% win_res$pnr)
ok("from/to inclusive: person whose only in-window date cannot meet min=2 alone",
   !"a" %in% win_res$pnr)

ok("bad from errors clearly",
   inherits(try(mb_extract_medication(old, "hypertension", codes = codes,
                                   from = "not-a-date", verbose = FALSE),
                silent = TRUE), "try-error"))


# 16. ICD-10 code normalisation ----

cat("\n=== 16. the Danish D prefix ===\n")
# The discrimination that matters: DD86 is the Danish form of D86, but D86 is
# already WHO form. Stripping blindly would turn D86 into 86.
ok("DE10 -> E10", mb_normalize_icd10("DE10") == "E10")
ok("DD86 -> D86", mb_normalize_icd10("DD86") == "D86")
ok("D86 unchanged (second char is a digit)", mb_normalize_icd10("D86") == "D86")
ok("I50 unchanged", mb_normalize_icd10("I50") == "I50")
ok("dots and case handled", mb_normalize_icd10("dj30.1") == "J301")


# 17. mb_extract_diagnosis() ----

cat("\n=== 17. mb_extract_diagnosis ===\n")
dx_codes <- data.frame(
  condition = c("hf", "hf", "connective"),
  vocab_id  = "ICD10",
  code      = c("I50", "DI50", "D86"),   # same code both conventions
  stringsAsFactors = FALSE
)
lpr <- data.frame(
  pnr      = c("a", "a", "b", "c"),
  C_DIAG   = c("DI500", "DI509", "DD86", "DI10"),
  D_INDDTO = as.Date(c("2005-03-01", "2001-01-01", "2009-05-05", "2000-01-01")),
  stringsAsFactors = FALSE
)
dx <- mb_extract_diagnosis(lpr, codes = dx_codes, verbose = FALSE)
ok("heart failure finds a", identical(dx$hf$pnr, "a"))
ok("onset is the EARLIEST diagnosis", dx$hf$onset_date == as.Date("2001-01-01"))
ok("both records counted", dx$hf$n_records == 2)
ok("source labelled", dx$hf$source == "diagnosis")
ok("D86 written without the D prefix still matches DD86",
   identical(dx$connective$pnr, "b"))
ok("DI10 not picked up by either condition",
   !"c" %in% c(dx$hf$pnr, dx$connective$pnr))

## 17b. diag_types filters BEFORE the first diagnosis is found ----
# The reason the filter is an argument and not left to the user: person a's
# first heart-failure record is a secondary (B) diagnosis in 2001, the first
# action (A) diagnosis comes in 2005. Filtering the output for type A would
# have nothing to filter - the output only keeps the 2001 record.
cat("\n=== 17b. diag_types ===\n")
typed_lpr <- data.frame(
  pnr        = c("a", "a", "b", "c"),
  C_DIAG     = c("DI509", "DI500", "DI500", "DI500"),
  D_INDDTO   = as.Date(c("2001-01-01", "2005-03-01", "2003-03-03", "2004-04-04")),
  C_DIAGTYPE = c("B", "A", "G", NA),
  stringsAsFactors = FALSE
)
hf_only <- dx_codes[dx_codes$condition == "hf", ]

typed_all <- mb_extract_diagnosis(typed_lpr, codes = hf_only, verbose = FALSE)$hf
ok("diag_types = NULL keeps every type, including NA",
   setequal(typed_all$pnr, c("a", "b", "c")))
ok("diag_types = NULL: onset is the first diagnosis of any type",
   typed_all$onset_date[typed_all$pnr == "a"] == as.Date("2001-01-01"))

typed_a <- mb_extract_diagnosis(typed_lpr, codes = hf_only, diag_types = "A",
                                verbose = FALSE)$hf
ok("diag_types = 'A': onset moves to the first A diagnosis, not the earlier B",
   identical(typed_a$pnr, "a") &&
     typed_a$onset_date == as.Date("2005-03-01"))

typed_ab <- mb_extract_diagnosis(typed_lpr, codes = hf_only,
                                 diag_types = c("A", "B"), verbose = FALSE)$hf
ok("diag_types = c('A','B') drops G and missing types",
   identical(typed_ab$pnr, "a") && typed_ab$n_records == 2)

ok("diag_types without the type column is an error naming the column",
   grepl("C_DIAGTYPE", tryCatch(
     mb_extract_diagnosis(lpr, codes = hf_only, diag_types = "A",
                          verbose = FALSE),
     error = conditionMessage)))
ok("without diag_types the type column is not required",
   is.list(mb_extract_diagnosis(lpr, codes = hf_only, verbose = FALSE)))
ok("diag_types must be character",
   inherits(tryCatch(mb_extract_diagnosis(typed_lpr, codes = hf_only,
                                          diag_types = 1, verbose = FALSE),
                     error = function(e) e), "error"))

renamed_lpr <- typed_lpr
names(renamed_lpr)[names(renamed_lpr) == "C_DIAGTYPE"] <- "diag_kode_type"
typed_renamed <- mb_extract_diagnosis(renamed_lpr, codes = hf_only,
                                      diag_types = "A",
                                      diagtype_col = "diag_kode_type",
                                      verbose = FALSE)$hf
ok("diagtype_col reads the type from another column name",
   identical(typed_renamed$pnr, "a"))

if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {
  con17 <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(con17, "typed_lpr", typed_lpr)
  typed_lazy <- mb_extract_diagnosis(dplyr::tbl(con17, "typed_lpr"),
                                     codes = hf_only, diag_types = "A",
                                     verbose = FALSE)$hf
  ok("diag_types gives the same answer on a lazy DuckDB table",
     identical(typed_lazy$pnr, "a") &&
       typed_lazy$onset_date == as.Date("2005-03-01"))
  DBI::dbDisconnect(con17, shutdown = TRUE)
} else {
  skip("duckdb/dbplyr not installed - lazy diag_types check skipped")
}


## 17c. mb_extract_diagnosis_batch() gives the same answer ----
# The batch function must be a faster route to the SAME result, never a
# different definition. Every test here runs both functions on the same data
# and requires identical output, on a data frame and on DuckDB.
cat("\n=== 17c. mb_extract_diagnosis_batch ===\n")
bx_lpr <- data.frame(
  pnr        = c("a", "a", "a", "b", "b", "c", "d", "e", "f", "f", "g", NA, "h"),
  C_DIAG     = c("DE109", "DE100", "DE110", "DI500", "DI509", "DD86", "DE10",
                 "DI10", "DE11.9", "DE119", "I501", "DE10", "DE10"),
  D_INDDTO   = as.Date(c("2005-01-01", "2005-01-01", "2007-03-03",
                         "2010-01-01", "2009-01-01", "2011-01-01",
                         "2012-02-02", "2000-01-01", "2013-01-01",
                         "2013-01-01", "2014-01-01", "2015-01-01", NA)),
  C_DIAGTYPE = c("A", "B", "A", "A", "B", "A", "G", "A", "A", "A", "B", "A", "A"),
  stringsAsFactors = FALSE
)
# Both code conventions, an exclude code, and a condition nobody has
bx_codes <- data.frame(
  condition = c("dm", "dm", "hf", "hf", "sarc", "stroke"),
  vocab_id  = "ICD10",
  code      = c("E10", "DE11", "I50", "I509", "D86", "I63"),
  exclude   = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
  stringsAsFactors = FALSE
)
same_result <- function(x, y) {
  identical(sort(names(x)), sort(names(y))) &&
    all(vapply(names(x), function(k)
      isTRUE(all.equal(x[[k]], y[[k]], check.attributes = FALSE)),
      logical(1)))
}
bx_settings <- list(
  "defaults"            = list(),
  "dedupe_same_day = F" = list(dedupe_same_day = FALSE),
  "diag_types = A"      = list(diag_types = "A"),
  "from / to"           = list(from = as.Date("2006-01-01"),
                               to   = as.Date("2013-01-01")),
  "ids"                 = list(ids = c("a", "f", "zz"))
)
for (nm in names(bx_settings)) {
  args <- c(list(bx_lpr, codes = bx_codes, verbose = FALSE), bx_settings[[nm]])
  ok(paste("batch = one-at-a-time on a data frame:", nm),
     same_result(do.call(mb_extract_diagnosis, args),
                 do.call(mb_extract_diagnosis_batch, args)))
}

bx_res <- mb_extract_diagnosis_batch(bx_lpr, codes = bx_codes, verbose = FALSE)
ok("exclude code I509 is dropped: b's onset is the 2010 I500, not the 2009 I509",
   bx_res$hf$onset_date[bx_res$hf$pnr == "b"] == as.Date("2010-01-01"))
ok("rows with no id or no date are dropped",
   !any(is.na(bx_res$dm$pnr)) && !"h" %in% bx_res$dm$pnr)
ok("a condition nobody has gives an empty, correctly-shaped table",
   nrow(bx_res$stroke) == 0 &&
     identical(names(bx_res$stroke), names(bx_res$dm)))

if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {
  conbx <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(conbx, "bx_lpr", bx_lpr)
  bx_lazy <- dplyr::tbl(conbx, "bx_lpr")

  ## the WHO-form rewrite in SQL equals mb_normalize_icd10()
  who_cases <- c("DE109", "de10.9", "DD86", "D86", "DI 500", "E11", "DA01",
                 "DZ", "D", "", NA, "dd86", "D.E10")
  DBI::dbWriteTable(conbx, "who_cases", data.frame(mb_raw = who_cases))
  who_sql <- dplyr::collect(mb_add_who_code(dplyr::tbl(conbx, "who_cases")))
  ok("the SQL rewrite to WHO form equals mb_normalize_icd10(), edge cases included",
     identical(who_sql$mb_norm, mb_normalize_icd10(who_cases)))

  for (nm in names(bx_settings)) {
    args_df   <- c(list(bx_lpr, codes = bx_codes, verbose = FALSE),
                   bx_settings[[nm]])
    args_lazy <- c(list(bx_lazy, codes = bx_codes, verbose = FALSE),
                   bx_settings[[nm]])
    ok(paste("batch on DuckDB = one-at-a-time on a data frame:", nm),
       same_result(do.call(mb_extract_diagnosis, args_df),
                   do.call(mb_extract_diagnosis_batch, args_lazy)))
  }

  bx_sql <- toupper(as.character(dbplyr::remote_query(mb_diagnosis_batch_query(
    bx_lazy, mb_codelist(bx_codes, vocab = "ICD10", validate = FALSE),
    c("dm", "hf"), "pnr", "C_DIAG", "D_INDDTO", NULL, NULL, NULL,
    "C_DIAGTYPE", NULL))))
  ok("the first-diagnosis step runs in the database (GROUP BY + UNION ALL in the SQL)",
     grepl("GROUP BY", bx_sql, fixed = TRUE) &&
       grepl("UNION ALL", bx_sql, fixed = TRUE))
  ok("the branches read a saved base, not the source table once per condition",
     !grepl("BX_LPR", bx_sql, fixed = TRUE))

  ## a lazy LPR built by joining two tables, as on DST
  DBI::dbWriteTable(conbx, "bx_adm",
                    data.frame(pnr = c("a", "b"), recnum = c("r1", "r2"),
                               d_inddto = as.Date(c("2010-01-01", "2011-01-01"))))
  DBI::dbWriteTable(conbx, "bx_diag",
                    data.frame(recnum = c("r1", "r2"), c_diag = c("DE109", "DI500")))
  bx_joined <- dplyr::tbl(conbx, "bx_adm") %>%
    dplyr::select(pnr, recnum, D_INDDTO = d_inddto) %>%
    dplyr::inner_join(dplyr::tbl(conbx, "bx_diag") %>%
                        dplyr::select(recnum, C_DIAG = c_diag), by = "recnum") %>%
    dplyr::select(pnr, C_DIAG, D_INDDTO)
  bx_j <- mb_extract_diagnosis_batch(bx_joined, codes = bx_codes, verbose = FALSE)
  ok("works on a lazy LPR built from joined tables",
     identical(bx_j$dm$pnr, "a") && identical(bx_j$hf$pnr, "b"))

  DBI::dbDisconnect(conbx, shutdown = TRUE)
} else {
  skip("duckdb/dbplyr not installed - lazy diagnosis batch checks skipped")
}

## 17d. outdir, resume and merge ----
bx_dir <- file.path(tempdir(), "bx_dx"); unlink(bx_dir, recursive = TRUE)
mb_extract_diagnosis_batch(bx_lpr, codes = bx_codes, outdir = bx_dir,
                           verbose = FALSE)
ok("one .rds per condition is written",
   setequal(list.files(bx_dir), paste0(c("dm", "hf", "sarc", "stroke"), ".rds")))
bx_again <- mb_extract_diagnosis_batch(bx_lpr, codes = bx_codes, outdir = bx_dir,
                                       verbose = FALSE)
ok("resume skips the query when every file exists",
   all(bx_again$status == "skipped"))
ok("mb_merge_all reads the batch output",
   setequal(unique(mb_merge_all(diagnosis_dir = bx_dir, codes = bx_codes,
                                verbose = FALSE)$condition),
            c("dm", "hf", "sarc")))

if (requireNamespace("arrow", quietly = TRUE)) {
  bx_arrow_msg <- tryCatch(
    mb_extract_diagnosis_batch(arrow::arrow_table(bx_lpr), codes = bx_codes,
                               verbose = FALSE),
    error = conditionMessage)
  ok("an Arrow table gives a clear error that names the fix",
     is.character(bx_arrow_msg) &&
       grepl("mb_extract_diagnosis()", bx_arrow_msg, fixed = TRUE))
} else {
  skip("arrow not installed - Arrow guard check for the diagnosis batch skipped")
}


# 18. Merging the two halves ----

cat("\n=== 18. OR / AND merge ===\n")
dxh <- data.frame(pnr = c("p","q"), condition = "x", source = "diagnosis",
                  onset_date = as.Date(c("2005-01-01","2007-01-01")),
                  stringsAsFactors = FALSE)
rxh <- data.frame(pnr = c("p","r"), condition = "x", source = "medication",
                  onset_date = as.Date(c("2003-01-01","2008-01-01")),
                  stringsAsFactors = FALSE)

m_or <- mb_merge_conditions(dxh, rxh, logic = "OR")
ok("OR keeps everyone", setequal(m_or$pnr, c("p","q","r")))
ok("OR takes the earlier date",
   m_or$onset_date[m_or$pnr == "p"] == as.Date("2003-01-01"))
ok("source = both where both halves present",
   m_or$source[m_or$pnr == "p"] == "both")
ok("source = diagnosis where only that half",
   m_or$source[m_or$pnr == "q"] == "diagnosis")

m_and <- mb_merge_conditions(dxh, rxh, logic = "AND")
ok("AND keeps only p", identical(m_and$pnr, "p"))
ok("AND takes the LATER date",
   m_and$onset_date == as.Date("2005-01-01"))

ok("AND with an empty half warns and returns nothing",
   nrow(suppressWarnings(
     mb_merge_conditions(dxh, NULL, logic = "AND"))) == 0)
ok("OR with one half still works",
   nrow(mb_merge_conditions(dxh, NULL, logic = "OR")) == 2)
ok("bad logic rejected",
   inherits(try(mb_merge_conditions(dxh, rxh, logic = "XOR"), silent = TRUE),
            "try-error"))


# 19. logic column and merging from disk ----

cat("\n=== 19. logic from the code list ===\n")
lg <- data.frame(condition = c("a","b"), vocab_id = "ICD10",
                 code = c("I50","G40"), logic = c(NA, "AND"),
                 stringsAsFactors = FALSE)
lg <- mb_codelist(lg, validate = FALSE)
ok("blank logic defaults to OR", mb_condition_logic(lg, "a") == "OR")
ok("AND is read from the column", mb_condition_logic(lg, "b") == "AND")

dxd <- file.path(tempdir(), "dx"); unlink(dxd, recursive = TRUE)
rxd <- file.path(tempdir(), "rx"); unlink(rxd, recursive = TRUE)
mb_extract_diagnosis(lpr, codes = dx_codes, outdir = dxd, verbose = FALSE)
all_merged <- mb_merge_all(diagnosis_dir = dxd, codes = dx_codes,
                           verbose = FALSE)
ok("merge_all works with only a diagnosis half", nrow(all_merged) == 2)
ok("both conditions present",
   setequal(all_merged$condition, c("hf", "connective")))

# Regression: a condition on disk but missing from `codes` used to be merged
# with OR in silence. It must now say so, name the condition, and still run.
merge_warning <- NULL
partial_merged <- withCallingHandlers(
  mb_merge_all(diagnosis_dir = dxd,
               codes = dx_codes[dx_codes$condition == "hf", ],
               verbose = FALSE),
  warning = function(w) {
    merge_warning <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  })
ok("missing merge rule gives a warning naming the condition",
   !is.null(merge_warning) && grepl("connective", merge_warning) &&
     !grepl("hf", merge_warning))
ok("the warning says how to fix it",
   !is.null(merge_warning) && grepl("codes = codes", merge_warning, fixed = TRUE))
ok("the merge still completes (both conditions returned)",
   setequal(partial_merged$condition, c("hf", "connective")))
full_warning <- tryCatch(
  { mb_merge_all(diagnosis_dir = dxd, codes = dx_codes, verbose = FALSE); NULL },
  warning = function(w) conditionMessage(w))
ok("no warning when every condition is in codes", is.null(full_warning))


# 20. mb_compare() ----

cat("\n=== 20. code list diffing ===\n")
base_cl <- data.frame(
  condition = c("dm","dm","bt","gone"),
  vocab_id  = c("atc","ICD10","atc","atc"),
  code      = c("A10A","E10","C09","M04"),
  min_prescriptions = c(2,NA,2,2),
  window_days = c(365,NA,365,365),
  stringsAsFactors = FALSE)

ok("identical lists report nothing",
   nrow(mb_compare(base_cl, base_cl, verbose = FALSE)) == 0)

# formatting-only differences must NOT be reported
noise <- base_cl
noise$code <- tolower(noise$code)
noise <- noise[rev(seq_len(nrow(noise))), ]
ok("case and row order are not changes",
   nrow(mb_compare(base_cl, noise, verbose = FALSE)) == 0)

edited <- base_cl[base_cl$condition != "gone", ]
edited$code[edited$condition == "dm" & edited$vocab_id == "atc"] <- "A10B"
edited <- rbind(edited, data.frame(condition = "new", vocab_id = "ICD10",
                                   code = "I50", min_prescriptions = NA,
                                   window_days = NA, stringsAsFactors = FALSE))
edited$window_days[edited$condition == "bt"] <- 730

d <- mb_compare(base_cl, edited, verbose = FALSE)
ok("condition removed detected",
   any(d$change == "condition removed" & d$condition == "gone"))
ok("condition added detected",
   any(d$change == "condition added" & d$condition == "new"))
ok("code removed detected",
   any(d$change == "code removed" & d$item == "A10A"))
ok("code added detected",
   any(d$change == "code added" & d$item == "A10B"))
ok("rule change detected with old and new",
   any(d$change == "rule changed" & d$item == "window_days" &
       d$old == "365" & d$new == "730"))
ok("untouched vocab not reported",
   !any(d$condition == "dm" & d$item == "E10"))

# a code moving from include to exclude is one change, not two
flip <- base_cl
flip$exclude <- c(FALSE, FALSE, TRUE, FALSE)
f <- mb_compare(base_cl, flip, verbose = FALSE)
ok("include -> exclude is one 'exclude changed' row",
   nrow(f) == 1 && f$change == "exclude changed" && f$item == "C09")

# labels are cosmetic and off by default
lab <- base_cl; lab$condition_label <- "Renamed"
ok("label change hidden by default",
   nrow(mb_compare(base_cl, lab, verbose = FALSE)) == 0)
ok("label change shown on request",
   any(mb_compare(base_cl, lab, include_labels = TRUE,
                  verbose = FALSE)$change == "label changed"))


# 21. mb_overlap() and mb_lookup() ----

cat("\n=== 21. overlaps between conditions ===\n")
ov_codes <- rbind(
  data.frame(condition="hyp",  vocab_id="ATC",   code=c("C02C","C09A")),
  data.frame(condition="pros", vocab_id="ATC",   code="C02CA"),
  data.frame(condition="kol",  vocab_id="ICD10", code=c("DJ44","DJ45")),
  data.frame(condition="asth", vocab_id="ICD10", code="DJ45",
             stringsAsFactors = FALSE))

ov <- mb_overlap(ov_codes, verbose = FALSE)
ok("prefix overlap found (C02C covers C02CA)",
   any(ov$code_a == "C02C" & ov$code_b == "C02CA"))
ok("identical overlap found (DJ45 in two conditions)",
   any(ov$relation == "identical" & ov$code_a == "DJ45"))
ok("non-overlapping codes not reported", !any(ov$code_a == "C09A"))

ok("disjoint list reports nothing",
   nrow(mb_overlap(data.frame(condition=c("a","b"), vocab_id="ATC",
                              code=c("A10","C09"), stringsAsFactors=FALSE),
                   verbose = FALSE)) == 0)

# an exclusion narrows a condition; it is not an overlap with another
excl <- rbind(ov_codes[ov_codes$condition %in% c("hyp","pros"), ],
              data.frame(condition="pros", vocab_id="ATC", code="C02C",
                         stringsAsFactors = FALSE))
excl$exclude <- excl$code == "C02C" & excl$condition == "pros"
ok("exclude rows ignored",
   !any(mb_overlap(excl, verbose = FALSE)$code_b == "C02C"))

cat("\n=== 21b. what does one code become ===\n")
lk <- mb_lookup("C02CA01", ov_codes)
ok("one dispensing maps to two conditions",
   setequal(lk$condition, c("hyp","pros")))
ok("ICD lookup works across the D convention",
   nrow(mb_lookup("J450", ov_codes)) == 2)
ok("unknown code returns nothing", nrow(mb_lookup("ZZZZ", ov_codes)) == 0)


# 22. Diagnosis de-duplication and merge counts ----

cat("\n=== 22. counts on both halves ===\n")
lpr2 <- data.frame(
  pnr      = c("a","a","a","b"),
  C_DIAG   = c("DI500","DI509","DI50","DI50"),   # two codes, same day
  D_INDDTO = as.Date(c("2005-01-01","2005-01-01","2008-01-01","2001-01-01")),
  stringsAsFactors = FALSE)
hf <- data.frame(condition="hf", vocab_id="ICD10", code="I50",
                 stringsAsFactors = FALSE)

d_dedup <- mb_extract_diagnosis(lpr2, codes = hf, verbose = FALSE)$hf
ok("same-day records count once by default",
   d_dedup$n_records[d_dedup$pnr == "a"] == 2)
d_raw <- mb_extract_diagnosis(lpr2, codes = hf, dedupe_same_day = FALSE,
                           verbose = FALSE)$hf
ok("without dedup they count separately",
   d_raw$n_records[d_raw$pnr == "a"] == 3)
ok("onset unaffected by dedup",
   d_dedup$onset_date[d_dedup$pnr == "a"] == as.Date("2005-01-01"))

rxh2 <- data.frame(pnr = "a", condition = "hf", onset_date = as.Date("2004-01-01"),
                   n_records = 7L, stringsAsFactors = FALSE)
mg <- mb_merge_conditions(d_dedup, rxh2, logic = "OR")
ok("n_icd carried into the merge", mg$n_icd[mg$pnr == "a"] == 2)
ok("n_rx carried into the merge",  mg$n_rx[mg$pnr == "a"] == 7)
ok("n_rx is NA where there is no medication half",
   is.na(mg$n_rx[mg$pnr == "b"]))


# 23. NAMESPACE is generated, and exports only what it should ----

cat("\n=== 23. the public surface ===\n")
# NAMESPACE is generated by roxygen2 from the @export tags, so it cannot drift
# from them. What it CAN do is quietly grow: an @export tag added to a helper
# makes it public, and a public function is a promise. This checks the surface
# is the one we meant.
#
# The exports are read from the loaded namespace, not from the NAMESPACE file
# in a source tree. That way the check also runs under R CMD check, against
# the installed package. It used to SKIP there, so it only ever guarded
# source-tree runs.
pkg_path <- getNamespaceInfo("regmorbidity", "path")
ns_lines <- readLines(file.path(pkg_path, "NAMESPACE"), warn = FALSE)
ok("NAMESPACE is generated, not hand-edited",
   any(grepl("^# Generated by roxygen2", ns_lines)))

declared <- sort(getNamespaceExports("regmorbidity"))

expected <- sort(c(
  "mb_codelist",
  # added 2026-10-06 with the groups/subgroups layer (condition_groups.csv)
  "mb_condition_groups",
  "mb_inspect_code_lengths", "mb_check_codes",
  "mb_lookup", "mb_overlap",
  "mb_extract_medication", "mb_extract_medication_batch",
  "mb_extract_diagnosis", "mb_extract_diagnosis_batch",
  "mb_merge_conditions", "mb_merge_all",
  "mb_load_conditions", "mb_to_wide",
  "mb_count_conditions",
  "mb_apply_exclusions",
  "mb_exclusion_rules"))

ok("exactly the intended 17 functions are public",
   identical(declared, expected))
if (!identical(declared, expected)) {
  cat("     unexpectedly public:", paste(setdiff(declared, expected), collapse = ", "), "\n")
  cat("     expected but absent:", paste(setdiff(expected, declared), collapse = ", "), "\n")
}

# the per-condition workers and the driver are implementation, not API
ok("internal helpers stay internal",
   !any(c("mb_extract_one", "mb_diagnose_one", "mb_run_conditions",
          "mb_onset", "mb_pattern", "mb_half",
          "mb_validate_codelist", "mb_condition_logic", "mb_normalize_icd10",
          "mb_flag_users",
          "mb_compare") %in% declared))


# 24. Regressions found in the 2026-09-05 review ----

cat("\n=== 24. review regressions ===\n")
rev_codes <- data.frame(condition = "dm", vocab_id = "ATC", code = "A10A",
                        min_prescriptions = 2, window_days = 365,
                        stringsAsFactors = FALSE)
rev_lmdb <- data.frame(pnr = c("a","a"), atc = "A10AB01", atc2 = "A10",
                       eksd = as.Date(c("2005-01-01","2005-02-01")), year = 2005,
                       stringsAsFactors = FALSE)

# side files must not be read back as conditions
sf <- file.path(tempdir(), "sidefiles"); unlink(sf, recursive = TRUE)
mb_extract_medication(rev_lmdb, codes = rev_codes, outdir = sf,
                   keep_events = TRUE, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("a side file is written", file.exists(file.path(sf, "dm_all_events.rds")))
back <- mb_load_conditions(sf)
ok("mb_load_conditions ignores side files",
   nrow(back) == 1 && identical(unique(back$condition), "dm"))
ok("mb_merge_all ignores them too",
   nrow(mb_merge_all(medication_dir = sf, codes = rev_codes,
                     verbose = FALSE)) == 1)

# a worker field clashing with one the driver sets should not crash the run
clash <- mb_run_conditions("x", function(cond)
  list(data = data.frame(a = 1), condition = "CLASH", status = "CLASH",
       n_persons = 0, n_rows = 0), verbose = FALSE)
ok("worker cannot overwrite the driver's summary fields",
   clash$summary$condition == "x" && clash$summary$status == "done")

# duplicated person-condition rows are a warning, not a silent choice
dup <- data.frame(pnr = c("a","a"), condition = "c",
                  onset_date = as.Date(c("2005-01-01","2001-01-01")),
                  stringsAsFactors = FALSE)
ok("mb_to_wide warns on duplicate person rows",
   tryCatch({ mb_to_wide(dup); FALSE }, warning = function(w) TRUE))

# the package must stay ASCII-clean or R CMD check warns. This used to pass
# without reading a single file when R/ was not where it looked (under R CMD
# check): list.files() on a missing folder is character(0), and no lines
# means no non-ASCII lines. Now it SKIPs and says so, and it checks that it
# actually read some files.
if (is.na(SRC_R_DIR)) {
  skip("R/ source folder not found - ASCII check skipped")
} else {
  r_files <- list.files(SRC_R_DIR, pattern = "\\.R$", full.names = TRUE)
  non_ascii <- unlist(lapply(r_files, function(f) {
    lines <- readLines(f, warn = FALSE)
    hit <- grep("[^\x01-\x7F]", lines, useBytes = TRUE)
    if (length(hit)) paste0(basename(f), ":", hit) else NULL
  }))
  if (length(non_ascii)) cat("     non-ASCII at:", non_ascii, "\n")
  ok(paste0("no non-ASCII characters in R/ (", length(r_files), " files read)"),
     length(r_files) > 0 && length(non_ascii) == 0)
}



# 26. ids= cohort restriction (DECISIONS.md 7.5) ----

cat("\n=== 26. ids= restricts to a cohort before anything else runs ===\n")

ids_codes <- data.frame(condition = "dm", vocab_id = "ATC", code = "A10A",
                        min_prescriptions = 1, window_days = NA,
                        stringsAsFactors = FALSE)
ids_lmdb <- data.frame(pnr = c("a", "b", "c"), atc = "A10AB01",
                       atc2 = "A10",
                       eksd = as.Date("2010-01-01"), year = 2010,
                       stringsAsFactors = FALSE)

full_result <- mb_extract_medication(ids_lmdb, codes = ids_codes,
                                     outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))$dm
ok("ids = NULL (default) keeps everyone, unchanged",
   setequal(full_result$pnr, c("a", "b", "c")))

restricted <- mb_extract_medication(ids_lmdb, codes = ids_codes,
                                    outdir = NULL, verbose = FALSE,
                                    ids = c("a", "c"),
                           from = as.Date("1990-01-01"))$dm
ok("ids = restricts to exactly that cohort",
   setequal(restricted$pnr, c("a", "c")))
ok("a person not in ids never appears, even though they match the codes",
   !"b" %in% restricted$pnr)

ids_lpr <- data.frame(pnr = c("a", "b"), C_DIAG = "DI10",
                      D_INDDTO = as.Date("2010-01-01"),
                      stringsAsFactors = FALSE)
ids_dx_codes <- data.frame(condition = "hf", vocab_id = "ICD10", code = "I10",
                           exclude = FALSE, stringsAsFactors = FALSE)
restricted_dx <- mb_extract_diagnosis(ids_lpr, codes = ids_dx_codes,
                                      outdir = NULL, verbose = FALSE,
                                      ids = "a")$hf
ok("ids = works the same way on the diagnosis side",
   identical(restricted_dx$pnr, "a"))

## 26b. ids= against a real lazy backend ----
# Confirms the restriction is an actual JOIN in the generated SQL, not a
# silent fallback to collecting everyone and filtering in R afterward.
if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {

  con <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(con, "lmdb_lazy", ids_lmdb)
  lazy_lmdb <- dplyr::tbl(con, "lmdb_lazy")

  lazy_query <- mb_restrict_ids(lazy_lmdb, "pnr", c("a", "c"))
  sql_text <- toupper(as.character(dbplyr::remote_query(lazy_query)))
  # dbplyr translates semi_join() to a correlated "WHERE EXISTS" subquery
  # against a copied-in temp table, not the literal word JOIN - that is the
  # standard SQL form for a semi-join, and this is what proves the
  # restriction runs server-side rather than collecting everyone first.
  ok("mb_restrict_ids() pushes the restriction into the SQL (WHERE EXISTS)",
     grepl("WHERE", sql_text, fixed = TRUE) &&
       grepl("EXISTS", sql_text, fixed = TRUE))

  lazy_result <- mb_extract_medication(lazy_lmdb, codes = ids_codes,
                                       outdir = NULL, verbose = FALSE,
                                       ids = c("a", "c"),
                           from = as.Date("1990-01-01"))$dm
  ok("mb_extract_medication() against a lazy backend gives the same answer",
     setequal(lazy_result$pnr, c("a", "c")))

  DBI::dbDisconnect(con, shutdown = TRUE)
} else {
  skip("duckdb/dbplyr not installed - lazy-backend check skipped")
}



# 28. mb_extract_medication_batch() ----

cat("\n=== 28. mb_extract_medication_batch() ===\n")

mb28_codes <- data.frame(
  condition = c("dm","dm", "htn","htn","htn", "pain","pain"),
  vocab_id  = "ATC",
  code      = c("A10A","A10B", "C02","C03","C09", "N02A","M01A"),
  min_prescriptions = c(2,2, 2,2,2, 4,4),
  window_days = 365,
  stringsAsFactors = FALSE)

mb28_lmdb <- data.frame(
  pnr  = c("a","a","a", "b",       "c","c",       "d","d",   "e","e","e","e"),
  atc  = c(rep("A10AB01", 3), "A10AB01", rep("C02CA01", 2),
          rep("A10AB01", 2), rep("N02AA01", 4)),
  eksd = as.Date(c("2005-01-01","2005-02-01","2010-01-01",
                   "2005-01-01",
                   "2020-01-01","2020-02-01",
                   "2004-06-01","2005-03-01",
                   "2018-01-01","2018-03-01","2018-05-01","2018-07-01")),
  year = c(2005,2005,2010, 2005, 2020,2020, 2004,2005, 2018,2018,2018,2018),
  stringsAsFactors = FALSE)
# a: qualifies for dm (2005-01-01, 2005-02-01 within 365d); 2010 dispensing
#    is irrelevant. b: only one dm dispensing - never qualifies. c: two htn
#    dispensings within 365d. d: dm pair straddling 2004/2005, 273 days
#    apart - qualifies. e: four pain dispensings within a year - qualifies
#    on the 4th, the only min_prescriptions = 4 rule.

## 28a. matches mb_extract_medication() exactly, whole tables ----
# The batch function must be a faster route to the SAME result, as in 17c
# for diagnoses. This used to compare only pnr and onset_date under one
# setting, so a change in onset_code tie-breaking or in the counts would have
# passed. Now every column is compared (onset_code, n_records, first_date,
# last_date included), plus the summary counts, under several settings, on
# data built to make the two paths disagree if they can.
mb28_new <- mb_extract_medication_batch(mb28_lmdb, codes = mb28_codes,
                                        outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
mb28_old <- mb_extract_medication(mb28_lmdb, codes = mb28_codes,
                                  outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
for (cond in c("dm", "htn", "pain")) {
  ok(paste(cond, "- batch output columns match mb_extract_medication()'s"),
     identical(names(mb28_new[[cond]]), names(mb28_old[[cond]])))
}

# Same-day ties between two codes of one condition (which code is onset_code
# must not depend on the path), exclude codes (A10BJ, C02CA), a person whose
# dispensings are too far apart, rows with no id or no date, and a pain
# person whose 4 dispensings need same-day records to count once.
eq_codes <- data.frame(
  condition = c("dm", "dm", "dm", "htn", "htn", "htn", "htn", "pain", "pain"),
  vocab_id  = "ATC",
  code      = c("A10A", "A10B", "A10BJ", "C02", "C02CA", "C03", "C09",
                "N02A", "M01A"),
  exclude   = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
  min_prescriptions = c(2, 2, 2, 2, 2, 2, 2, 4, 4),
  window_days = 365,
  stringsAsFactors = FALSE)
eq_rows <- list(
  # a: dm, a tie on the onset day: A10BA02 and A10AB01 both on 2005-02-01
  c("a", "A10BA02", "2005-01-01"), c("a", "A10AB01", "2005-02-01"),
  c("a", "A10BA02", "2005-02-01"), c("a", "A10AB01", "2008-01-01"),
  # b: dm, two excluded GLP-1 fills and one metformin - never qualifies
  c("b", "A10BJ02", "2006-01-01"), c("b", "A10BJ02", "2006-02-01"),
  c("b", "A10BA02", "2006-03-01"),
  # c: htn, excluded C02CA01, then a C03/C09 tie on the first day
  c("c", "C02CA01", "2009-01-01"), c("c", "C02CA01", "2009-02-01"),
  c("c", "C09AA05", "2010-03-01"), c("c", "C03AA03", "2010-03-01"),
  c("c", "C09AA05", "2010-05-01"),
  # d: htn, 400 days apart, then a third fill that qualifies
  c("d", "C09AA05", "2004-01-01"), c("d", "C09AA05", "2005-02-04"),
  c("d", "C09AA05", "2005-06-01"),
  # e: pain, 5 records on 4 days (two codes on 2012-02-01)
  c("e", "N02AA01", "2012-01-01"), c("e", "N02AA01", "2012-02-01"),
  c("e", "M01AE01", "2012-02-01"), c("e", "N02AA01", "2012-03-01"),
  c("e", "M01AE01", "2012-04-01"),
  # f: pain, 4 days spread over two years
  c("f", "N02AA01", "2012-01-01"), c("f", "N02AA01", "2012-08-01"),
  c("f", "N02AA01", "2013-03-01"), c("f", "N02AA01", "2013-10-01"),
  # rows with no person id or no date
  c(NA, "A10BA02", "2007-01-01"), c(NA, "A10BA02", "2007-02-01"),
  c("g", "A10BA02", NA), c("g", "A10BA02", "2011-05-05"))
eq_lmdb <- data.frame(
  pnr  = vapply(eq_rows, `[`, character(1), 1),
  atc  = vapply(eq_rows, `[`, character(1), 2),
  eksd = as.Date(vapply(eq_rows, `[`, character(1), 3)),
  stringsAsFactors = FALSE)
eq_lmdb$atc2 <- substr(eq_lmdb$atc, 1, 3)

eq_settings <- list(
  "defaults"            = list(from = as.Date("1990-01-01")),
  "from / to"           = list(from = as.Date("2005-01-15"),
                               to   = as.Date("2012-03-01")),
  "dedupe_same_day = F" = list(from = as.Date("1990-01-01"),
                               dedupe_same_day = FALSE),
  "ids"                 = list(from = as.Date("1990-01-01"),
                               ids = c("a", "c", "e", "zz")))
eq_sorted <- function(x) {
  x <- x[order(x$pnr), , drop = FALSE]
  rownames(x) <- NULL
  x
}
eq_counts <- function(res) {
  s <- attr(res, "summary")
  s[order(s$condition), c("condition", "n_rows", "n_persons_any", "n_persons")]
}
for (nm in names(eq_settings)) {
  args <- c(list(eq_lmdb, codes = eq_codes, verbose = FALSE),
            eq_settings[[nm]])
  seq_res   <- do.call(mb_extract_medication, args)
  batch_res <- do.call(mb_extract_medication_batch, args)
  ok(paste("medication batch = sequential, every column:", nm),
     all(vapply(c("dm", "htn", "pain"), function(k)
       same_result(eq_sorted(seq_res[[k]]), eq_sorted(batch_res[[k]])),
       logical(1))))
  ok(paste("medication batch = sequential, summary counts:", nm),
     isTRUE(all.equal(eq_counts(seq_res), eq_counts(batch_res),
                      check.attributes = FALSE)))
}
# The data has to exercise what it claims to, or the checks above prove
# little: the tie must be on a's onset day, and the excludes must matter.
eq_def <- mb_extract_medication_batch(eq_lmdb, codes = eq_codes,
                                      from = as.Date("1990-01-01"),
                                      verbose = FALSE)
ok("28a data: a's onset falls on the same-day tie, b and NA ids never qualify",
   eq_def$dm$onset_date[eq_def$dm$pnr == "a"] == as.Date("2005-02-01") &&
     !any(c("b", NA) %in% eq_def$dm$pnr) &&
     identical(eq_def$pain$pnr, "e"))

## 28b. exclusion codes (existing per-row exclude = TRUE mechanism) ----
mb28_codes_ex <- data.frame(
  condition = c("ex", "ex"), vocab_id = "ATC", code = c("A10", "A10B"),
  exclude = c(FALSE, TRUE), min_prescriptions = 2, window_days = 365,
  stringsAsFactors = FALSE)
mb28_lmdb_ex <- data.frame(
  pnr  = c("p1","p1", "p2","p2"),
  atc  = c("A10AB01","A10AB01", "A10BA01","A10BA01"),
  eksd = as.Date(c("2020-01-01","2020-02-01", "2020-01-01","2020-02-01")),
  year = 2020, stringsAsFactors = FALSE)
mb28_ex <- mb_extract_medication_batch(mb28_lmdb_ex, codes = mb28_codes_ex,
                                       outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("exclude = TRUE removes a code from within its own condition",
   "p1" %in% mb28_ex$ex$pnr && !("p2" %in% mb28_ex$ex$pnr))

## 28c. a condition matching nothing gets a correctly-shaped, empty result ----
mb28_codes_zero <- data.frame(
  condition = c("real", "nothing"), vocab_id = "ATC", code = c("A10", "Z99"),
  min_prescriptions = 2, window_days = 365, stringsAsFactors = FALSE)
mb28_zero <- mb_extract_medication_batch(mb28_lmdb, conditions = c("dm", "nothing"),
                                         codes = rbind(mb28_codes[mb28_codes$condition == "dm", ],
                                                      mb28_codes_zero["nothing" == mb28_codes_zero$condition, ]),
                                         outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("a condition matching nothing gets a 0-row result, not an error",
   nrow(mb28_zero$nothing) == 0)
ok("that empty result has the same 8 columns as a real one",
   identical(names(mb28_zero$nothing), names(mb28_zero$dm)))

## 28d. window_days = NA - any distance apart still qualifies ----
mb28_codes_na <- data.frame(condition = "any", vocab_id = "ATC", code = "A10",
                            min_prescriptions = 2, window_days = NA,
                            stringsAsFactors = FALSE)
mb28_lmdb_na <- data.frame(pnr = c("p1","p1"), atc = c("A10AB01","A10AB01"),
                          eksd = as.Date(c("2000-01-01","2020-01-01")),
                          year = c(2000,2020), stringsAsFactors = FALSE)
mb28_na <- mb_extract_medication_batch(mb28_lmdb_na, codes = mb28_codes_na,
                                       outdir = NULL,
                                       verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("window_days = NA - a 20-year gap still qualifies",
   "p1" %in% mb28_na$any$pnr)

## 28e. from is applied upstream, not as a post-hoc filter on onset ----
# The mechanism behind the bipolar anomaly found on real DST data,
# 2026-09-26 (DECISIONS.md Appendix A).
mb28_codes_ym <- data.frame(condition = "x", vocab_id = "ATC", code = "A10",
                           min_prescriptions = 2, window_days = 365,
                           stringsAsFactors = FALSE)
mb28_lmdb_ym <- data.frame(
  pnr = c("p1","p1"), atc = c("A10AB01","A10AB01"),
  eksd = as.Date(c("1996-12-01","1997-02-01")),
  stringsAsFactors = FALSE)
mb28_ym <- mb_extract_medication_batch(mb28_lmdb_ym, codes = mb28_codes_ym,
                                       outdir = NULL,
                                       from = as.Date("1997-01-01"),
                                       verbose = FALSE)
ok("from removes a pre-window anchor dispensing, not just a post-hoc onset filter",
   !("p1" %in% mb28_ym$x$pnr))

## 28f. resume is batch-granular ----
# Skip only when EVERY condition sharing a rule already has its .rds;
# otherwise the whole batch reruns.
mb28_dir <- file.path(tempdir(), "mb28resume"); unlink(mb28_dir, recursive = TRUE)
mb28_codes_r <- data.frame(condition = c("c1","c2"), vocab_id = "ATC",
                          code = c("A10","C02"), min_prescriptions = 2,
                          window_days = 365, stringsAsFactors = FALSE)
mb28_lmdb_r <- data.frame(pnr = "p1", atc = "A10AB01",
                         eksd = as.Date("2020-01-01"), year = 2020,
                         stringsAsFactors = FALSE)
s1 <- mb_extract_medication_batch(mb28_lmdb_r, codes = mb28_codes_r,
                                  outdir = mb28_dir, verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("first run: both conditions done", all(s1$status == "done"))

s2 <- mb_extract_medication_batch(mb28_lmdb_r, codes = mb28_codes_r,
                                  outdir = mb28_dir, resume = TRUE,
                                  verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("second run: both files exist, whole batch skipped",
   all(s2$status == "skipped"))

unlink(file.path(mb28_dir, "c1.rds"))
s3 <- mb_extract_medication_batch(mb28_lmdb_r, codes = mb28_codes_r,
                                  outdir = mb28_dir, resume = TRUE,
                                  verbose = FALSE,
                           from = as.Date("1990-01-01"))
ok("third run: one file missing, whole batch reruns (not per-condition)",
   all(s3$status == "done"))

## 28g. interop of the two medication extractors in one outdir ----
# mb_load_conditions()/mb_merge_all() work unchanged on a mix of
# mb_extract_medication() and mb_extract_medication_batch() output.
mb28_dir2 <- file.path(tempdir(), "mb28interop"); unlink(mb28_dir2, recursive = TRUE)
mb28_codes_i <- data.frame(condition = c("old_fn","new_fn"), vocab_id = "ATC",
                          code = c("A10","C02"), min_prescriptions = 2,
                          window_days = 365, stringsAsFactors = FALSE)
mb28_lmdb_i <- data.frame(
  pnr = c("p1","p1","p2","p2"),
  atc = c("A10AB01","A10AB01","C02CA01","C02CA01"),
  eksd = as.Date(c("2020-01-01","2020-02-01","2020-01-01","2020-02-01")),
  year = 2020, stringsAsFactors = FALSE)
mb_extract_medication(mb28_lmdb_i, conditions = "old_fn", codes = mb28_codes_i,
                      outdir = mb28_dir2, verbose = FALSE,
                           from = as.Date("1990-01-01"))
mb_extract_medication_batch(mb28_lmdb_i, conditions = "new_fn", codes = mb28_codes_i,
                            outdir = mb28_dir2, verbose = FALSE,
                           from = as.Date("1990-01-01"))
mb28_combined <- mb_load_conditions(mb28_dir2)
ok("mb_load_conditions() reads output from both extraction functions together",
   setequal(unique(mb28_combined$condition), c("old_fn", "new_fn")))

## 28h. batch medication against a real lazy backend ----
# Confirms push-down (LAG/OVER/PARTITION BY), not a silent fallback to
# collecting everyone first.
if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {

  con <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(con, "mb28_lazy", mb28_lmdb)
  mb28_lazy_tbl <- dplyr::tbl(con, "mb28_lazy")

  ok("mb_is_lazy() recognises a dbplyr tbl, not a plain data frame",
     mb_is_lazy(mb28_lazy_tbl) && !mb_is_lazy(mb28_lmdb))

  mb28_batch <- mb_rule_batches(mb_codelist(mb28_codes, vocab = "ATC"),
                                c("dm", "htn"))[["2|365"]]
  mb28_q <- mb_batch_query(mb28_lazy_tbl, mb_codelist(mb28_codes, vocab = "ATC"),
                           mb28_batch, "pnr", "atc", "eksd", NULL, NULL,
                           TRUE, NULL)
  mb28_sql <- toupper(as.character(dbplyr::remote_query(mb28_q)))
  ok("batch query pushes down: LAG/OVER/PARTITION BY all in the generated SQL",
     grepl("LAG(", mb28_sql, fixed = TRUE) &&
       grepl("OVER (", mb28_sql, fixed = TRUE) &&
       grepl("PARTITION BY", mb28_sql, fixed = TRUE))

  mb28_lazy_res <- mb_extract_medication_batch(mb28_lazy_tbl, codes = mb28_codes,
                                               outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
  for (cond in c("dm", "htn", "pain")) {
    a <- mb28_lazy_res[[cond]][order(mb28_lazy_res[[cond]]$pnr), ]
    b <- mb28_new[[cond]][order(mb28_new[[cond]]$pnr), ]
    ok(paste(cond, "- lazy DuckDB backend agrees with the local data.frame path"),
       setequal(a$pnr, b$pnr) && isTRUE(all.equal(a$onset_date, b$onset_date)))
  }

  ## 28i. no confusing warnings on a normal run ----
  # Two warnings used to reach users on correct runs: "Missing values are
  # always removed in SQL aggregation functions" (every DuckDB run) and "no
  # non-missing arguments to min" (a local data frame where the window
  # leaves no rows). Neither meant anything was wrong. dbplyr normally shows
  # its warning once per 8 hours; the option makes it show every time, so
  # this test cannot pass by luck.
  collect_warnings <- function(expr) {
    seen <- character(0)
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    seen
  }
  old_opt <- options(rlib_warning_verbosity = "verbose")
  w_lazy <- collect_warnings(
    mb_extract_medication_batch(mb28_lazy_tbl, codes = mb28_codes,
                                verbose = FALSE, from = as.Date("1990-01-01")))
  w_empty <- collect_warnings(
    mb_extract_medication_batch(mb28_lmdb, codes = mb28_codes,
                                verbose = FALSE, from = as.Date("2090-01-01")))
  options(old_opt)
  ok("no warnings on a normal DuckDB batch run", !length(w_lazy))
  ok("no warnings on a local run where the window leaves no rows",
     !length(w_empty))

  DBI::dbDisconnect(con, shutdown = TRUE)
} else {
  skip("duckdb/dbplyr not installed - lazy-backend check skipped")
}


# 29. ADHD code list (Sara 2026-10-07) ----

cat("\n=== 29. ADHD code list ===\n")
ok("adhd is in the default load",
   "adhd" %in% codes$condition)
adhd_rows <- codes[codes$condition == "adhd", , drop = FALSE]
ok("adhd has F90 diagnosis and N06BA + C02AC02 medication",
   all(c("F90", "N06BA", "C02AC02") %in% adhd_rows$code[!adhd_rows$exclude]) &&
   all(c("N06BA07", "N06BA13", "N06BA14") %in%
       adhd_rows$code[adhd_rows$exclude]))
ok("adhd condition rule is 2 prescriptions in 365 days on every row",
   all(adhd_rows$min_prescriptions == 2) &&
   all(adhd_rows$window_days == 365))
ok("condition_groups marks adhd as built and available",
   {
     g <- mb_condition_groups(CODES)
     any(g$condition == "adhd" & g$status == "built" & g$available)
   })


# 30. Exclusion engine (schema CSV, Sara 2026-10-07) ----

cat("\n=== 30. exclusion engine ===\n")
erules <- mb_exclusion_rules()
ok("mb_exclusion_rules() reads the CSV",
   is.data.frame(erules) && "E01" %in% erules$rule_id &&
   "H01" %in% erules$rule_id && "P01" %in% erules$rule_id)

excl_long <- data.frame(
  pnr = c("a", "a", "b", "c", "c", "d"),
  condition = c("dyslipidemia", "ihd", "dyslipidemia",
                "pulmonary", "cystic_fibrosis", "prostate"),
  onset_date = as.Date(c("2010-01-01", "2012-01-01", "2011-01-01",
                         "2015-01-01", "2010-01-01", "2014-01-01")),
  icd_date = as.Date(c("2010-01-01", "2012-01-01", "2011-01-01",
                       "2015-01-01", "2010-01-01", "2014-01-01")),
  rx_date = as.Date(c(NA, NA, NA, NA, NA, NA)),
  source = c("diagnosis", "diagnosis", "diagnosis",
             "diagnosis", "diagnosis", "diagnosis"),
  stringsAsFactors = FALSE
)

# Default status: E01 needs dispensings, so dyslipidemia must NOT be wiped.
excl_msgs <- character(0)
excl_out <- withCallingHandlers(
  mb_apply_exclusions(excl_long, quiet = FALSE),
  message = function(m) {
    excl_msgs <<- c(excl_msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("default rules without dispensings keep dyslipidemia (E01 skipped)",
   "dyslipidemia" %in% excl_out$condition[excl_out$pnr == "a"] &&
   "dyslipidemia" %in% excl_out$condition[excl_out$pnr == "b"])
ok("E01 skip message mentions dispensings",
   any(grepl("E01.*dispensings", excl_msgs)))

# H01: pulmonary dropped when cystic_fibrosis onset is on or before pulmonary.
ok("H01 drops pulmonary when cystic_fibrosis is already present",
   !"pulmonary" %in% excl_out$condition[excl_out$pnr == "c"] &&
   "cystic_fibrosis" %in% excl_out$condition[excl_out$pnr == "c"])

# P01: needs person$sex
person <- data.frame(pnr = c("d", "e"), sex = c("female", "male"),
                     stringsAsFactors = FALSE)
excl_long2 <- rbind(
  excl_long,
  data.frame(pnr = "e", condition = "prostate",
             onset_date = as.Date("2014-01-01"),
             icd_date = as.Date("2014-01-01"),
             rx_date = as.Date(NA), source = "diagnosis",
             stringsAsFactors = FALSE)
)
excl_p <- mb_apply_exclusions(excl_long2, person = person, quiet = TRUE)
ok("P01 drops prostate for women and keeps it for men",
   !"prostate" %in% excl_p$condition[excl_p$pnr == "d"] &&
   "prostate" %in% excl_p$condition[excl_p$pnr == "e"])

# Regression 2026-10-08: DST BEF KOEN coding (1 = male, 2 = female) used to
# match nobody, so P01 silently did nothing. It must work as integer,
# numeric and character, and an unknown code must warn instead of passing.
koen_long <- data.frame(pnr = c("k1", "k2"), condition = "prostate",
                        onset_date = as.Date("2014-01-01"),
                        stringsAsFactors = FALSE)
for (koen in list(c(1L, 2L), c(1, 2), c("1", "2"))) {
  koen_out <- mb_apply_exclusions(
    koen_long, person = data.frame(pnr = c("k1", "k2"), sex = koen,
                                   stringsAsFactors = FALSE),
    codes = codes, quiet = TRUE)
  ok(paste0("P01 with KOEN as ", class(koen), ": 2 drops prostate, 1 keeps it"),
     !"k2" %in% koen_out$pnr && "k1" %in% koen_out$pnr)
}

sex_warn <- NULL
sex_out <- withCallingHandlers(
  mb_apply_exclusions(
    koen_long, person = data.frame(pnr = c("k1", "k2"), sex = c("X", "2"),
                                   stringsAsFactors = FALSE),
    codes = codes, quiet = TRUE),
  warning = function(w) {
    sex_warn <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  }
)
ok("unknown sex code warns, naming the column and the value",
   !is.null(sex_warn) && grepl("'sex'", sex_warn, fixed = TRUE) &&
   grepl("'X'", sex_warn, fixed = TRUE))
ok("unknown sex code is not treated as female; KOEN 2 still dropped",
   "k1" %in% sex_out$pnr && !"k2" %in% sex_out$pnr)

na_warn <- FALSE
na_msgs <- character(0)
na_out <- withCallingHandlers(
  mb_apply_exclusions(
    koen_long, person = data.frame(pnr = c("k1", "k2"), sex = c(NA, 2),
                                   stringsAsFactors = FALSE),
    codes = codes, quiet = FALSE),
  warning = function(w) { na_warn <<- TRUE; invokeRestart("muffleWarning") },
  message = function(m) {
    na_msgs <<- c(na_msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("NA sex: no warning, kept (not female), one count message",
   !na_warn && "k1" %in% na_out$pnr && !"k2" %in% na_out$pnr &&
   sum(grepl("1 person(s) with missing sex", na_msgs, fixed = TRUE)) == 1)

# prior2016 H03: whole dyslipidemia dropped while IHD present at as_of.
prior_out <- mb_apply_exclusions(
  excl_long, status = "prior2016", as_of = as.Date("2015-01-01"),
  quiet = TRUE
)
ok("prior2016 H03 drops whole dyslipidemia for person with IHD",
   !"dyslipidemia" %in% prior_out$condition[prior_out$pnr == "a"] &&
   "dyslipidemia" %in% prior_out$condition[prior_out$pnr == "b"])

# as_of rule without as_of: skipped, no ever_ever fallback.
h03_msgs <- character(0)
h03_skip <- withCallingHandlers(
  mb_apply_exclusions(excl_long, status = "prior2016", as_of = NULL,
                      quiet = FALSE),
  message = function(m) {
    h03_msgs <<- c(h03_msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("as_of rule without as_of is skipped (no ever_ever fallback)",
   "dyslipidemia" %in% h03_skip$condition[h03_skip$pnr == "a"] &&
   any(grepl("H03.*as_of", h03_msgs)))

# drop_rx with dispensings: statin after IHD does not wipe E78 diagnosis.
dx_rx_long <- data.frame(
  pnr = c("x", "x"),
  condition = c("dyslipidemia", "ihd"),
  onset_date = as.Date(c("2010-06-01", "2012-01-01")),
  icd_date = as.Date(c("2010-01-01", "2012-01-01")),
  rx_date = as.Date(c("2010-06-01", NA)),
  source = c("both", "diagnosis"),
  stringsAsFactors = FALSE
)
# Two pre-IHD C10 redemptions and two post-IHD; after E01 only pre-IHD remain,
# which still meet 2/365, so medication route stays (onset may move).
disp <- data.frame(
  pnr = rep("x", 4),
  atc = rep("C10AA01", 4),
  eksd = as.Date(c("2010-01-01", "2010-02-01", "2013-01-01", "2013-02-01")),
  stringsAsFactors = FALSE
)
# Person with only post-IHD statins + E78 diagnosis: medication route drops,
# diagnosis kept.
dx_only_rx_after <- data.frame(
  pnr = c("y", "y"),
  condition = c("dyslipidemia", "ihd"),
  onset_date = as.Date(c("2013-02-01", "2012-01-01")),
  icd_date = as.Date(c("2011-01-01", "2012-01-01")),
  rx_date = as.Date(c("2013-02-01", NA)),
  source = c("both", "diagnosis"),
  stringsAsFactors = FALSE
)
disp_y <- data.frame(
  pnr = rep("y", 2),
  atc = rep("C10AA01", 2),
  eksd = as.Date(c("2013-01-01", "2013-02-01")),
  stringsAsFactors = FALSE
)
both_long <- rbind(dx_rx_long, dx_only_rx_after)
both_disp <- rbind(disp, disp_y)
rx_out <- mb_apply_exclusions(
  both_long, dispensings = both_disp, codes = codes, quiet = TRUE
)
y_row <- rx_out[rx_out$pnr == "y" & rx_out$condition == "dyslipidemia", ]
ok("E01 with dispensings keeps diagnosis-only dyslipidemia after IHD",
   nrow(y_row) == 1 && is.na(y_row$rx_date) &&
   identical(as.character(y_row$source), "diagnosis") &&
   identical(as.Date(y_row$onset_date), as.Date("2011-01-01")))
x_row <- rx_out[rx_out$pnr == "x" & rx_out$condition == "dyslipidemia", ]
ok("E01 with dispensings keeps pre-IHD statin route",
   nrow(x_row) == 1 && !is.na(x_row$rx_date))

# Regression 2026-10-08: the drop_rx message counted a removed row twice
# (once in n_changed, once in drop_keys). One person, one removed row ->
# the message must say 1.
cnt_long <- data.frame(
  pnr = c("z", "z"), condition = c("dyslipidemia", "ihd"),
  onset_date = as.Date(c("2010-06-01", "2010-01-01")),
  icd_date = as.Date(c(NA, "2010-01-01")),
  rx_date = as.Date(c("2010-06-01", NA)),
  source = c("medication", "diagnosis"),
  stringsAsFactors = FALSE
)
cnt_disp <- data.frame(pnr = "z", atc = "C10AA01",
                       eksd = as.Date(c("2010-03-01", "2010-06-01")),
                       stringsAsFactors = FALSE)
cnt_msgs <- character(0)
cnt_out <- withCallingHandlers(
  mb_apply_exclusions(cnt_long, dispensings = cnt_disp, codes = codes),
  message = function(m) {
    cnt_msgs <<- c(cnt_msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
ok("E01 removes rx-only dyslipidemia after IHD",
   !"dyslipidemia" %in% cnt_out$condition)
ok("drop_rx message counts a removed row once",
   any(grepl("E01: updated medication route for 1 person-row(s)",
             cnt_msgs, fixed = TRUE)) &&
   any(grepl("(1 removed)", cnt_msgs, fixed = TRUE)))


# 31. Extraction regressions (review of 2026-10-18) ----
# Each block below reproduces one finding of the 2026-10-18 review and fails
# on the code as it was before the fix. All data is synthetic and inline.
# Only exported functions are used, so the section runs against the
# installed package as well as the source tree.

cat("\n=== 31. extraction regressions (2026-10-18 review) ===\n")

x31_cols <- c("pnr", "condition", "source", "onset_date", "onset_code",
              "n_records", "first_date", "last_date")
x31_rx_codes <- data.frame(condition = "dm", vocab_id = "ATC", code = "A10",
                           min_prescriptions = 2, window_days = 365,
                           stringsAsFactors = FALSE)
x31_counts <- function(summary) {
  unlist(summary[, c("n_rows", "n_persons_any", "n_persons")])
}
# Every warning a call gives, so a test can say which ones it expects.
x31_warnings <- function(expr) {
  seen <- character(0)
  withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  seen
}

## 31a. sequential medication: people match the codes but nobody qualifies ----
# One dispensing under a 2-dispensing rule used to fail the whole condition
# with "replacement has 1 row, data has 0", status "error", no .rds written.
x31_one <- data.frame(pnr = "a", atc = "A10BA02",
                      eksd = as.Date("2010-01-01"), stringsAsFactors = FALSE)
x31_seq <- mb_extract_medication(x31_one, codes = x31_rx_codes,
                                 prefilter_col = NULL,
                                 from = as.Date("1997-01-01"), verbose = FALSE)
x31_seq_sum <- attr(x31_seq, "summary")
ok("matched but nobody qualified: sequential status is done, not error",
   identical(x31_seq_sum$status, "done"))
ok("matched but nobody qualified: a 0-row table with the 8 onset columns",
   is.data.frame(x31_seq$dm) && nrow(x31_seq$dm) == 0 &&
     identical(names(x31_seq$dm), x31_cols))
ok("matched but nobody qualified: n_persons_any 1, n_persons 0",
   x31_seq_sum$n_persons_any == 1 && x31_seq_sum$n_persons == 0)
x31_bat <- mb_extract_medication_batch(x31_one, codes = x31_rx_codes,
                                       from = as.Date("1997-01-01"),
                                       verbose = FALSE)
ok("matched but nobody qualified: sequential and batch summaries agree",
   isTRUE(all.equal(x31_counts(x31_seq_sum),
                    x31_counts(attr(x31_bat, "summary")))))

x31_pain_codes <- data.frame(condition = "pain", vocab_id = "ATC",
                             code = "N02A", min_prescriptions = 4,
                             window_days = 365, stringsAsFactors = FALSE)
x31_pain_dir <- file.path(tempdir(), "x31_pain"); unlink(x31_pain_dir, recursive = TRUE)
x31_pain <- mb_extract_medication(
  data.frame(pnr = c("p1", "p1"), atc = "N02AA01", atc2 = "N02",
             eksd = as.Date(c("2006-01-01", "2006-02-01")),
             stringsAsFactors = FALSE),
  codes = x31_pain_codes, outdir = x31_pain_dir,
  from = as.Date("2005-01-01"), verbose = FALSE)
ok("pain rule (4) with 2 dispensings: done, and an empty .rds is written",
   identical(x31_pain$status, "done") &&
     file.exists(file.path(x31_pain_dir, "pain.rds")) &&
     nrow(readRDS(file.path(x31_pain_dir, "pain.rds"))) == 0)

x31_keep <- mb_extract_medication(x31_one, codes = x31_rx_codes,
                                  prefilter_col = NULL, keep_all_users = TRUE,
                                  from = as.Date("1997-01-01"), verbose = FALSE)
ok("keep_all_users = TRUE still returns the non-qualifier with NA onset",
   nrow(x31_keep$dm) == 1 && is.na(x31_keep$dm$onset_date))
ok("keep_all_users = TRUE: n_persons counts only people who met the rule",
   attr(x31_keep, "summary")$n_persons == 0 &&
     attr(x31_keep, "summary")$n_persons_any == 1)

## 31b. date-time (POSIXct) date columns ----
# A local date-time column used to be compared with a Date bound as seconds
# against days (`from` kept everything, `to` dropped everything), and a
# Copenhagen midnight was converted in UTC, one day early.
x31_px <- data.frame(
  pnr  = c("a", "a"), atc = "A10BA02",
  eksd = as.POSIXct(c("2010-01-01 00:00:00", "2010-03-01 00:00:00"),
                    tz = "Europe/Copenhagen"),
  stringsAsFactors = FALSE)
x31_px_bat <- mb_extract_medication_batch(x31_px, codes = x31_rx_codes,
                                          from = as.Date("1997-01-01"),
                                          verbose = FALSE)
x31_px_seq <- mb_extract_medication(x31_px, codes = x31_rx_codes,
                                    prefilter_col = NULL,
                                    from = as.Date("1997-01-01"),
                                    verbose = FALSE)
ok("POSIXct Copenhagen midnight: batch onset is that day, not the day before",
   identical(x31_px_bat$dm$onset_date, as.Date("2010-03-01")))
ok("POSIXct Copenhagen midnight: sequential onset is that day, not the day before",
   identical(x31_px_seq$dm$onset_date, as.Date("2010-03-01")))

x31_px_utc <- x31_px
x31_px_utc$eksd <- as.POSIXct(c("2010-01-01 12:00:00", "2010-03-01 12:00:00"),
                              tz = "UTC")
ok("POSIXct column: from after every dispensing leaves nobody",
   nrow(mb_extract_medication_batch(x31_px_utc, codes = x31_rx_codes,
                                    from = as.Date("2011-01-01"),
                                    verbose = FALSE)$dm) == 0)
ok("POSIXct column: to on the last day keeps that day's dispensing (inclusive)",
   identical(mb_extract_medication(x31_px_utc, codes = x31_rx_codes,
                                   prefilter_col = NULL,
                                   from = as.Date("1997-01-01"),
                                   to = as.Date("2010-03-01"),
                                   verbose = FALSE)$dm$onset_date,
             as.Date("2010-03-01")))

x31_dx_codes <- data.frame(condition = "dm", vocab_id = "ICD10", code = "E11",
                           stringsAsFactors = FALSE)
x31_px_lpr <- data.frame(pnr = "a", C_DIAG = "DE119",
                         D_INDDTO = as.POSIXct("2015-06-01 00:00:00",
                                               tz = "Europe/Copenhagen"),
                         stringsAsFactors = FALSE)
x31_px_dx  <- mb_extract_diagnosis(x31_px_lpr, codes = x31_dx_codes,
                                   to = as.Date("2020-01-01"), verbose = FALSE)
x31_px_dxb <- mb_extract_diagnosis_batch(x31_px_lpr, codes = x31_dx_codes,
                                         to = as.Date("2020-01-01"),
                                         verbose = FALSE)
ok("POSIXct D_INDDTO with `to`: the diagnosis is found, on its own date",
   identical(x31_px_dx$dm$onset_date, as.Date("2015-06-01")))
ok("POSIXct D_INDDTO with `to`: the batch finds it on the same date",
   identical(x31_px_dxb$dm$onset_date, as.Date("2015-06-01")))

if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {
  x31_con <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(x31_con, "x31_px", x31_px)
  DBI::dbWriteTable(x31_con, "x31_px_lpr", x31_px_lpr)
  x31_lazy_rx <- dplyr::tbl(x31_con, "x31_px")
  x31_lazy_dx <- dplyr::tbl(x31_con, "x31_px_lpr")
  x31_msg <- function(expr) tryCatch({ expr; "no error" }, error = conditionMessage)
  # DuckDB stores R date-times in UTC, so converting there would move the
  # Copenhagen midnight to the day before. The package refuses instead.
  ok("lazy TIMESTAMP column: batch medication stops with a message naming the fix",
     grepl("date-times", x31_msg(mb_extract_medication_batch(
       x31_lazy_rx, codes = x31_rx_codes, from = as.Date("1997-01-01"),
       verbose = FALSE)), fixed = TRUE))
  ok("lazy TIMESTAMP column: sequential medication stops the same way",
     grepl("date-times", x31_msg(mb_extract_medication(
       x31_lazy_rx, codes = x31_rx_codes, prefilter_col = NULL,
       from = as.Date("1997-01-01"), verbose = FALSE)), fixed = TRUE))
  ok("lazy TIMESTAMP column: both diagnosis extractors stop the same way",
     grepl("date-times", x31_msg(mb_extract_diagnosis(
       x31_lazy_dx, codes = x31_dx_codes, verbose = FALSE)), fixed = TRUE) &&
     grepl("date-times", x31_msg(mb_extract_diagnosis_batch(
       x31_lazy_dx, codes = x31_dx_codes, verbose = FALSE)), fixed = TRUE))
  # A DATE column on DuckDB is untouched by the check.
  DBI::dbWriteTable(x31_con, "x31_date", x31_one)
  ok("lazy DATE column: extraction runs as before",
     identical(attr(mb_extract_medication_batch(
       dplyr::tbl(x31_con, "x31_date"), codes = x31_rx_codes,
       from = as.Date("1997-01-01"), verbose = FALSE), "summary")$status,
       "done"))
  DBI::dbDisconnect(x31_con, shutdown = TRUE)
} else {
  skip("duckdb/dbplyr not installed - lazy date-time checks skipped")
}

## 31c. from/to: a bare year is refused, not read as days since 1970 ----
# from = 1997 used to become 1975-06-21 in silence, removing the mother-CPR
# protection; from = "1997" gave a raw charToDate() error.
x31_err <- function(expr) tryCatch({ expr; "no error" }, error = conditionMessage)
x31_y1 <- x31_err(mb_extract_medication_batch(x31_one, codes = x31_rx_codes,
                                              from = 1997, verbose = FALSE))
ok("from = 1997 (a number) is refused with a message showing as.Date(...)",
   grepl("as.Date(\"1997-01-01\")", x31_y1, fixed = TRUE) &&
     grepl("1975-06-21", x31_y1, fixed = TRUE))
x31_y2 <- x31_err(mb_extract_medication(x31_one, codes = x31_rx_codes,
                                        prefilter_col = NULL,
                                        from = "1997", verbose = FALSE))
ok("from = \"1997\" (a string year) gives the friendly message, not charToDate",
   grepl("as.Date(\"1997-01-01\")", x31_y2, fixed = TRUE) &&
     !grepl("charToDate", x31_y2, fixed = TRUE))
x31_y3 <- x31_err(mb_extract_diagnosis(x31_px_lpr, codes = x31_dx_codes,
                                       from = 1994, verbose = FALSE))
ok("diagnosis from = 1994 is refused the same way",
   grepl("as.Date(\"1997-01-01\")", x31_y3, fixed = TRUE))
x31_y4 <- x31_err(mb_extract_medication_batch(x31_one, codes = x31_rx_codes,
                                              from = as.Date("1997-01-01"),
                                              to = 2011, verbose = FALSE))
ok("to = 2011 is refused too", grepl("`to`", x31_y4, fixed = TRUE))
x31_y5 <- x31_err(mb_extract_medication_batch(x31_one, codes = x31_rx_codes,
                                              from = "2010-13-45",
                                              verbose = FALSE))
ok("an impossible date string gets the friendly message",
   grepl("not a valid date", x31_y5, fixed = TRUE))
x31_y6 <- x31_err(mb_extract_medication_batch(x31_one, codes = x31_rx_codes,
                                              from = as.Date(NA),
                                              verbose = FALSE))
ok("from = NA is refused rather than dropping every row",
   grepl("not a valid date", x31_y6, fixed = TRUE))
x31_two <- data.frame(pnr = c("a", "a"), atc = "A10BA02",
                      eksd = as.Date(c("1996-06-01", "1997-03-01")),
                      stringsAsFactors = FALSE)
# The summary's `seconds` column is wall-clock time and differs between two
# runs, so it is left out; everything else must be identical.
x31_str <- mb_extract_medication_batch(x31_two, codes = x31_rx_codes,
                                       from = "1997-01-01", verbose = FALSE)
x31_dte <- mb_extract_medication_batch(x31_two, codes = x31_rx_codes,
                                       from = as.Date("1997-01-01"),
                                       verbose = FALSE)
x31_sum_str <- attr(x31_str, "summary")
x31_sum_dte <- attr(x31_dte, "summary")
x31_sum_str$seconds <- NULL
x31_sum_dte$seconds <- NULL
ok("from = \"1997-01-01\" (full date string) works like as.Date(\"1997-01-01\")",
   identical(x31_str[["dm"]], x31_dte[["dm"]]) &&
     identical(x31_sum_str, x31_sum_dte))

## 31d. one outdir for both halves is refused ----
# Both halves write <condition>.rds. The second run used to mark every shared
# condition "skipped" and keep the other half's rows as its own.
x31_both <- data.frame(condition = c("dm", "dm"), vocab_id = c("ICD10", "ATC"),
                       code = c("E11", "A10"), min_prescriptions = c(NA, 2),
                       window_days = c(NA, 365), stringsAsFactors = FALSE)
x31_lpr <- data.frame(pnr = "x", C_DIAG = "DE110",
                      D_INDDTO = as.Date("2010-01-01"), stringsAsFactors = FALSE)
x31_lmdb <- data.frame(pnr = c("y", "y"), atc = "A10BA02",
                       eksd = as.Date(c("2010-01-01", "2010-02-01")),
                       stringsAsFactors = FALSE)
x31_shared <- file.path(tempdir(), "x31_shared"); unlink(x31_shared, recursive = TRUE)
mb_extract_diagnosis(x31_lpr, codes = x31_both, outdir = x31_shared,
                     verbose = FALSE)
x31_s1 <- x31_err(mb_extract_medication_batch(x31_lmdb, codes = x31_both,
                                              outdir = x31_shared,
                                              from = as.Date("1997-01-01"),
                                              verbose = FALSE))
ok("batch medication into a folder of diagnosis results stops, naming the fix",
   grepl("own outdir", x31_s1, fixed = TRUE))
x31_s2 <- x31_err(mb_extract_medication(x31_lmdb, codes = x31_both,
                                        outdir = x31_shared, resume = FALSE,
                                        prefilter_col = NULL,
                                        from = as.Date("1997-01-01"),
                                        verbose = FALSE))
ok("sequential medication stops too, even with resume = FALSE",
   grepl("own outdir", x31_s2, fixed = TRUE))
ok("...and the diagnosis file is left as it was",
   identical(readRDS(file.path(x31_shared, "dm.rds"))$source, "diagnosis"))

x31_shared_rx <- file.path(tempdir(), "x31_shared_rx")
unlink(x31_shared_rx, recursive = TRUE)
mb_extract_medication_batch(x31_lmdb, codes = x31_both, outdir = x31_shared_rx,
                            from = as.Date("1997-01-01"), verbose = FALSE)
ok("diagnosis (both extractors) into a folder of medication results stops",
   grepl("own outdir", x31_err(mb_extract_diagnosis(
     x31_lpr, codes = x31_both, outdir = x31_shared_rx, verbose = FALSE)),
     fixed = TRUE) &&
   grepl("own outdir", x31_err(mb_extract_diagnosis_batch(
     x31_lpr, codes = x31_both, outdir = x31_shared_rx, verbose = FALSE)),
     fixed = TRUE))
ok("sequential medication may still resume in a batch medication folder",
   identical(mb_extract_medication(x31_lmdb, codes = x31_both,
                                   outdir = x31_shared_rx,
                                   prefilter_col = NULL,
                                   from = as.Date("1997-01-01"),
                                   verbose = FALSE)$status, "skipped"))

## 31e. batch medication: no NA person; summaries agree across paths ----
x31_na <- data.frame(
  pnr  = c(NA, NA, "a", "a", "a", "b", "b"),
  atc  = c("A10BA02", "A10BA02", "A10BA02", "A10BB01", "A10BA02",
           "A10BA02", "A10BA02"),
  eksd = as.Date(c("2010-01-01", "2010-03-01", "2011-01-01", "2011-01-01",
                   "2011-02-01", "2012-01-01", NA)),
  stringsAsFactors = FALSE)
x31_na_bat <- mb_extract_medication_batch(x31_na, codes = x31_rx_codes,
                                          from = as.Date("1997-01-01"),
                                          verbose = FALSE)
x31_na_seq <- mb_extract_medication(x31_na, codes = x31_rx_codes,
                                    prefilter_col = NULL,
                                    from = as.Date("1997-01-01"),
                                    verbose = FALSE)
ok("batch: rows with no person id are dropped, not counted as an NA person",
   identical(x31_na_bat$dm$pnr, "a"))
ok("batch: n_persons_any counts real people only (a and b)",
   attr(x31_na_bat, "summary")$n_persons_any == 2)
ok("n_rows, n_persons_any, n_persons are the same in sequential and batch",
   isTRUE(all.equal(x31_counts(attr(x31_na_seq, "summary")),
                    x31_counts(attr(x31_na_bat, "summary")))))
ok("n_rows counts records after same-day de-duplication (a: 2 days, b: 1)",
   attr(x31_na_bat, "summary")$n_rows == 3)

x31_dx_lpr <- data.frame(
  pnr      = c("a", "a", "a", "b", NA),
  C_DIAG   = c("DE110", "DE119", "DE110", "DE11", "DE11"),
  D_INDDTO = as.Date(c("2010-01-01", "2010-01-01", "2011-01-01",
                       "2012-01-01", "2012-01-01")),
  stringsAsFactors = FALSE)
for (x31_dd in c(TRUE, FALSE)) {
  ok(paste("diagnosis summaries agree, sequential vs batch, dedupe_same_day =",
           x31_dd),
     isTRUE(all.equal(
       x31_counts(attr(mb_extract_diagnosis(x31_dx_lpr, codes = x31_dx_codes,
                                            dedupe_same_day = x31_dd,
                                            verbose = FALSE), "summary")),
       x31_counts(attr(mb_extract_diagnosis_batch(x31_dx_lpr,
                                                  codes = x31_dx_codes,
                                                  dedupe_same_day = x31_dd,
                                                  verbose = FALSE),
                       "summary")))))
}

if (requireNamespace("arrow", quietly = TRUE)) {
  x31_arrow_msg <- x31_err(mb_extract_medication_batch(
    arrow::arrow_table(x31_one), codes = x31_rx_codes,
    from = as.Date("1997-01-01"), verbose = FALSE))
  ok("batch medication on an Arrow table: a clear error that names the fix",
     grepl("mb_extract_medication()", x31_arrow_msg, fixed = TRUE))
} else {
  skip("arrow not installed - Arrow guard check skipped")
}

## 31f. conditions= does not re-settle overlaps (behaviour pinned) ----
# Deliberate, documented in @param conditions: the code list decides. Pinned
# so a future change to it is a decision, not an accident.
x31_ov <- data.frame(condition = c("alcohol", "alcohol", "liver"),
                     vocab_id = "ICD10", code = c("F10", "K70", "K70"),
                     overlap = c("", "liver", ""), stringsAsFactors = FALSE)
x31_k70 <- data.frame(pnr = "k", C_DIAG = "DK700",
                      D_INDDTO = as.Date("2010-01-01"), stringsAsFactors = FALSE)
x31_full  <- suppressMessages(mb_codelist(x31_ov))
x31_alone <- suppressMessages(mb_codelist(x31_ov, conditions = "alcohol"))
ok("conditions = 'alcohol' on the full list: K70 stays with liver",
   nrow(mb_extract_diagnosis(x31_k70, conditions = "alcohol", codes = x31_full,
                             verbose = FALSE)$alcohol) == 0)
ok("codes = mb_codelist(conditions = 'alcohol'): K70 counts as alcohol",
   identical(mb_extract_diagnosis(x31_k70, codes = x31_alone,
                                  verbose = FALSE)$alcohol$pnr, "k"))

## 31g. mb_merge_all() warns when a condition is missing one half ----
# A failed extract writes no file; the merge used to use the other half
# alone, in silence.
x31_mdx <- file.path(tempdir(), "x31_mdx"); unlink(x31_mdx, recursive = TRUE)
x31_mrx <- file.path(tempdir(), "x31_mrx"); unlink(x31_mrx, recursive = TRUE)
mb_extract_diagnosis(x31_lpr, codes = x31_both, outdir = x31_mdx, verbose = FALSE)
mb_extract_medication_batch(x31_lmdb, codes = x31_both, outdir = x31_mrx,
                            from = as.Date("1997-01-01"), verbose = FALSE)
ok("both halves on disk: mb_merge_all gives no warning",
   !length(x31_warnings(mb_merge_all(x31_mdx, x31_mrx, codes = x31_both,
                                     verbose = FALSE))))
unlink(file.path(x31_mdx, "dm.rds"))
x31_mw <- x31_warnings(mb_merge_all(x31_mdx, x31_mrx, codes = x31_both,
                                    verbose = FALSE))
ok("diagnosis file missing: mb_merge_all warns, naming the condition",
   length(x31_mw) == 1 && grepl("no file in diagnosis_dir: dm", x31_mw,
                                fixed = TRUE))
ok("merging one half on purpose (diagnosis_dir = NULL) gives no warning",
   !length(x31_warnings(mb_merge_all(NULL, x31_mrx, codes = x31_both,
                                     verbose = FALSE))))

## 31h. messages do not send users to notes that are not shipped ----
# DECISIONS.md, TODO.txt and ASSUMPTIONS_AND_LIMITATIONS.txt are not in the
# package, so an error pointing there is a dead end.
x31_no_from <- x31_err(mb_extract_medication_batch(x31_one,
                                                   codes = x31_rx_codes,
                                                   verbose = FALSE))
ok("the missing-`from` error points to the vignette, not unshipped notes",
   grepl("vignette", x31_no_from, fixed = TRUE) &&
     !grepl("DECISIONS|TODO\\.txt|ASSUMPTIONS", x31_no_from))


# 32. Exclusion engine review fixes (2026-10-18) ----
#
# Regressions for the 2026-10-18 review of R/exclusions.R and
# inst/extdata/exclusion_rules.csv. Relies only on ok() and `codes` from the
# harness; all data is synthetic and built inline.

cat("\n=== 32. exclusion engine review fixes ===\n")

# Runs an expression and keeps its value, messages, warnings and error, so a
# check can look at what the user would have seen.
x32_capture <- function(expr) {
  msgs <- character(0)
  warns <- character(0)
  value <- tryCatch(
    withCallingHandlers(expr,
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) structure(conditionMessage(e), class = "x32_error"))
  list(value = value, messages = msgs, warnings = warns,
       error = if (inherits(value, "x32_error")) unclass(value) else NULL)
}

x32_rules <- mb_exclusion_rules()

# One person-condition row as mb_merge_all() would give it.
x32_row <- function(pnr, condition, icd = NA, rx = NA) {
  icd <- as.Date(icd)
  rx <- as.Date(rx)
  data.frame(
    pnr = pnr, condition = condition,
    onset_date = if (is.na(icd)) rx else if (is.na(rx)) icd else min(icd, rx),
    icd_date = icd, rx_date = rx,
    source = if (is.na(icd)) "medication" else if (is.na(rx)) "diagnosis" else "both",
    stringsAsFactors = FALSE)
}

## 32.1 P03 is judged per dispensing, from birthdate ----

# Before the fix, age was taken once per person, at her first dispensing of
# ANY drug, and then every metformin dispensing was dropped. A woman who
# bought paracetamol at 37 lost metformin started at 60.
x32_p03_long <- rbind(
  x32_row("old", "diabetes", rx = "2020-03-01"),
  x32_row("young", "diabetes", rx = "2020-03-01"),
  x32_row("turns40", "diabetes", rx = "2020-09-01"))
x32_p03_disp <- data.frame(
  pnr = c("old", "old", "old",
          "young", "young",
          "turns40", "turns40", "turns40", "turns40"),
  atc = c("N02BE01", "A10BA02", "A10BA02",
          "A10BA02", "A10BA02",
          "A10BA02", "A10BA02", "A10BA02", "A10BA02"),
  eksd = as.Date(c("1997-05-01", "2020-01-01", "2020-03-01",
                   "2020-01-01", "2020-03-01",
                   "2020-06-01", "2020-09-01", "2021-04-01", "2021-06-01")),
  stringsAsFactors = FALSE)
x32_p03_person <- data.frame(
  pnr = c("old", "young", "turns40"), sex = 2L,
  birthdate = as.Date(c("1960-01-01", "1985-01-01", "1981-03-01")),
  stringsAsFactors = FALSE)
x32_p03 <- x32_capture(mb_apply_exclusions(
  x32_p03_long, dispensings = x32_p03_disp, person = x32_p03_person,
  rules = x32_rules[x32_rules$rule_id == "P03", ], codes = codes,
  quiet = TRUE))$value
ok("P03: metformin bought at 60 still counts, whatever else she bought at 37",
   identical(x32_p03$rx_date[x32_p03$pnr == "old"], as.Date("2020-03-01")))
ok("P03: metformin bought only before 40 no longer counts (rx-only row gone)",
   !"young" %in% x32_p03$pnr)
ok("P03: dispensings from the 40th birthday on still count, onset moves later",
   identical(x32_p03$rx_date[x32_p03$pnr == "turns40"],
             as.Date("2021-06-01")))

x32_age <- x32_capture(mb_apply_exclusions(
  x32_row("young", "diabetes", rx = "2020-03-01"),
  dispensings = x32_p03_disp[x32_p03_disp$pnr == "young", ],
  person = data.frame(pnr = "young", sex = 2L, age_at_dispensing = 35),
  rules = x32_rules[x32_rules$rule_id == "P03", ], codes = codes))
ok("P03: a per-person age_at_dispensing column warns and is not used",
   any(grepl("age_at_dispensing", x32_age$warnings, fixed = TRUE) &
         grepl("birthdate", x32_age$warnings, fixed = TRUE)) &&
   nrow(x32_age$value) == 1L &&
   any(grepl("P03.*birthdate", x32_age$messages)))

## 32.2 Drug rules on one target add up, in any order ----

# Before the fix each rule rebuilt the route from all dispensings, so E13
# (beta-blockers after AF) brought back the ACE inhibitors E10 (all
# antihypertensives after IHD) had removed.
x32_htn_long <- rbind(
  x32_row("p", "ihd", icd = "2010-01-01"),
  x32_row("p", "atrial_fibrillation", icd = "2012-01-01"),
  x32_row("p", "hypertension", icd = "2018-01-01", rx = "2011-02-01"))
x32_htn_disp <- data.frame(pnr = "p", atc = "C09AA02",
                           eksd = as.Date(c("2011-01-01", "2011-02-01")),
                           stringsAsFactors = FALSE)
x32_htn_rules <- x32_rules[x32_rules$rule_id %in% c("E10", "E13"), ]
x32_htn_a <- mb_apply_exclusions(x32_htn_long, dispensings = x32_htn_disp,
                                 rules = x32_htn_rules, codes = codes,
                                 quiet = TRUE)
x32_htn_b <- mb_apply_exclusions(x32_htn_long, dispensings = x32_htn_disp,
                                 rules = x32_htn_rules[2:1, ], codes = codes,
                                 quiet = TRUE)
x32_h <- x32_htn_a[x32_htn_a$condition == "hypertension", ]
ok("E10 + E13: ACE inhibitors after IHD stay ignored (diagnosis-only row)",
   nrow(x32_h) == 1L && is.na(x32_h$rx_date) &&
   identical(x32_h$onset_date, as.Date("2018-01-01")) &&
   identical(x32_h$source, "diagnosis"))
ok("E10 + E13: result does not depend on rule order",
   identical(x32_htn_a, x32_htn_b))

## 32.3 A drug rule only moves onset later, and never invents a route ----

# Route that started before IHD; the dispensings supplied begin after it.
# Before the fix the row was removed.
x32_pre <- x32_capture(mb_apply_exclusions(
  rbind(x32_row("d", "ihd", icd = "2010-01-01"),
        x32_row("d", "dyslipidemia", rx = "2009-06-01")),
  dispensings = data.frame(pnr = "d", atc = "C10AA01",
                           eksd = as.Date(c("2010-03-01", "2010-06-01"))),
  rules = x32_rules[x32_rules$rule_id == "E01", ], codes = codes,
  quiet = TRUE))$value
ok("E01 never touches a statin route that began before IHD",
   identical(x32_pre$rx_date[x32_pre$condition == "dyslipidemia"],
             as.Date("2009-06-01")))

# Diagnosis-only row; the dispensings before IHD would qualify. Before the
# fix E01 added a medication route and moved onset from 2015 to 2010.
x32_new <- mb_apply_exclusions(
  rbind(x32_row("n", "ihd", icd = "2012-01-01"),
        x32_row("n", "dyslipidemia", icd = "2015-01-01")),
  dispensings = data.frame(pnr = "n", atc = "C10AA01",
                           eksd = as.Date(c("2010-01-01", "2010-02-01",
                                            "2013-01-01"))),
  rules = x32_rules[x32_rules$rule_id == "E01", ], codes = codes,
  quiet = TRUE)
x32_n <- x32_new[x32_new$condition == "dyslipidemia", ]
ok("E01 never creates a medication route or moves onset earlier",
   is.na(x32_n$rx_date) && identical(x32_n$onset_date, as.Date("2015-01-01")))

# Dispensings that cannot reproduce rx_date: warn and leave the row alone.
x32_bad <- x32_capture(mb_apply_exclusions(
  rbind(x32_row("b", "ihd", icd = "2010-01-01"),
        x32_row("b", "dyslipidemia", rx = "2011-01-01")),
  dispensings = data.frame(pnr = "b", atc = "C10AA01",
                           eksd = as.Date(c("2010-02-01", "2010-05-01"))),
  rules = x32_rules[x32_rules$rule_id == "E01", ], codes = codes,
  quiet = TRUE))
ok("dispensings that do not reproduce rx_date: warning, row unchanged",
   any(grepl("do not reproduce", x32_bad$warnings, fixed = TRUE)) &&
   identical(x32_bad$value$rx_date[x32_bad$value$condition == "dyslipidemia"],
             as.Date("2011-01-01")))

# A person the rule applies to, with a medication route, but none of the
# target's dispensings supplied (here: only statins were collected). Before
# the fix the route was rebuilt from nothing and the row removed.
x32_none <- x32_capture(mb_apply_exclusions(
  rbind(x32_row("h", "ihd", icd = "2012-01-01"),
        x32_row("h", "hypertension", rx = "2013-01-01")),
  dispensings = data.frame(pnr = "h", atc = "C10AA01",
                           eksd = as.Date(c("2012-03-01", "2012-06-01"))),
  rules = x32_rules[x32_rules$rule_id == "E10", ], codes = codes,
  quiet = TRUE))
ok("no dispensings of the target for a person: warning, row unchanged",
   any(grepl("none of its dispensings", x32_none$warnings, fixed = TRUE)) &&
   identical(x32_none$value$rx_date[x32_none$value$condition ==
                                      "hypertension"],
             as.Date("2013-01-01")))

## 32.4 dedupe_same_day is the caller's, not forced TRUE ----

# rx_date 2011-01-01 came from two dispensings on one day, extracted with
# dedupe_same_day = FALSE. Both are after IHD, so E01 removes the route.
x32_dd_long <- rbind(x32_row("s", "ihd", icd = "2010-06-01"),
                     x32_row("s", "dyslipidemia", rx = "2011-01-01"))
x32_dd_disp <- data.frame(pnr = "s", atc = c("C10AA01", "C10AA05"),
                          eksd = as.Date(c("2011-01-01", "2011-01-01")))
x32_dd_f <- x32_capture(mb_apply_exclusions(
  x32_dd_long, dispensings = x32_dd_disp,
  rules = x32_rules[x32_rules$rule_id == "E01", ], codes = codes,
  dedupe_same_day = FALSE, quiet = TRUE))
x32_dd_t <- x32_capture(mb_apply_exclusions(
  x32_dd_long, dispensings = x32_dd_disp,
  rules = x32_rules[x32_rules$rule_id == "E01", ], codes = codes,
  quiet = TRUE))
ok("dedupe_same_day = FALSE is used: route reproduced and removed, no warning",
   is.null(x32_dd_f$error) && !length(x32_dd_f$warnings) &&
   !"dyslipidemia" %in% x32_dd_f$value$condition)
ok("default dedupe_same_day = TRUE on a FALSE extract: warning, row kept",
   any(grepl("dedupe_same_day", x32_dd_t$warnings, fixed = TRUE)) &&
   "dyslipidemia" %in% x32_dd_t$value$condition)

## 32.5 LPR-style excluder codes (DI634) match ----

x32_e02_long <- x32_row("st", "dyslipidemia", rx = "2011-02-01")
x32_e02_disp <- data.frame(pnr = "st", atc = "C10AA01",
                           eksd = as.Date(c("2011-01-01", "2011-02-01")))
for (x32_code in c("I634", "I63.4", "DI634", "DI63.4")) {
  x32_e02 <- mb_apply_exclusions(
    x32_e02_long, dispensings = x32_e02_disp,
    excluder_onsets = data.frame(pnr = "st", code_or_condition = x32_code,
                                 onset_date = as.Date("2010-01-01")),
    rules = x32_rules[x32_rules$rule_id == "E02", ], codes = codes,
    quiet = TRUE)
  ok(paste0("E02 fires on excluder code '", x32_code, "'"),
     nrow(x32_e02) == 0L)
}

## 32.6 The rule table is checked ----

x32_err <- function(expr) {
  res <- x32_capture(expr)
  if (is.null(res$error)) "" else res$error
}
x32_one <- x32_rules[x32_rules$rule_id == "H01", ]
x32_cf_long <- rbind(x32_row("c", "pulmonary", rx = "2015-01-01"),
                     x32_row("c", "cystic_fibrosis", icd = "2010-01-01"))

ok("misspelt status= is an error naming it",
   grepl("defualt", x32_err(mb_apply_exclusions(x32_cf_long,
                                               status = "defualt",
                                               quiet = TRUE)), fixed = TRUE))
x32_bad_timing <- x32_one
x32_bad_timing$timing <- "onset-order"
ok("unknown timing is an error naming the rule",
   grepl("H01", x32_err(mb_apply_exclusions(x32_cf_long,
                                           rules = x32_bad_timing,
                                           quiet = TRUE)), fixed = TRUE))
x32_bad_kind <- x32_one
x32_bad_kind$kind <- "hierachy"
ok("unknown kind is an error",
   grepl("kind", x32_err(mb_apply_exclusions(x32_cf_long,
                                            rules = x32_bad_kind,
                                            quiet = TRUE)), fixed = TRUE))
ok("duplicated rule_id is an error",
   grepl("not unique", x32_err(mb_apply_exclusions(
     x32_cf_long, rules = rbind(x32_one, x32_one), quiet = TRUE)),
     fixed = TRUE))
x32_min <- x32_one[, c("rule_id", "kind", "target", "action", "status",
                       "timing", "excluder_condition")]
x32_min_out <- x32_capture(mb_apply_exclusions(x32_cf_long, rules = x32_min,
                                               quiet = TRUE))
ok("a rules table without the optional columns works",
   is.null(x32_min_out$error) &&
   !"pulmonary" %in% x32_min_out$value$condition)

# H01 used to be special-cased by its rule_id: a typo in its excluder still
# dropped pulmonary, and the same rule under another id did not work.
x32_renamed <- x32_one
x32_renamed$rule_id <- "X01"
ok("H01's logic is in the CSV: the same row under another id still works",
   !"pulmonary" %in% mb_apply_exclusions(x32_cf_long, rules = x32_renamed,
                                         quiet = TRUE)$condition)
x32_typo <- x32_one
x32_typo$excluder_condition <- "cystic_fibrosiss"
x32_typo$excluder_icd <- NA
x32_typo_out <- x32_capture(mb_apply_exclusions(x32_cf_long, rules = x32_typo,
                                                quiet = TRUE))
ok("misspelt excluder key warns and does not fire",
   any(grepl("cystic_fibrosiss", x32_typo_out$warnings, fixed = TRUE)) &&
   "pulmonary" %in% x32_typo_out$value$condition)

## 32.7 Wide input: only Date columns are conditions ----

x32_wide <- data.frame(pnr = c("m", "w"),
                       prostate = as.Date(c("2012-01-01", "2012-01-01")),
                       age = c(50, 60), sex_txt = c("M", "F"),
                       index_date = as.Date(c("2015-01-01", "2015-01-01")),
                       stringsAsFactors = FALSE)
x32_w <- x32_capture(mb_apply_exclusions(
  x32_wide, person = data.frame(pnr = c("m", "w"), sex = c(1L, 2L)),
  rules = x32_rules[x32_rules$rule_id == "P01", ], quiet = TRUE))
ok("wide: numeric and character columns pass through untouched",
   is.null(x32_w$error) && identical(x32_w$value$age, c(50, 60)) &&
   identical(x32_w$value$sex_txt, c("M", "F")) &&
   identical(x32_w$value$index_date, x32_wide$index_date))
ok("wide: P01 still sets the woman's prostate date to NA",
   is.null(x32_w$error) && !is.na(x32_w$value$prostate[1]) &&
   is.na(x32_w$value$prostate[2]))

## 32.8 Statuses: P02 rejected, prior2016 is H03 only ----

ok("P02 has status rejected and its rationale says it is not applied",
   x32_rules$status[x32_rules$rule_id == "P02"] == "rejected" &&
   grepl("Not applied", x32_rules$rationale[x32_rules$rule_id == "P02"]))
ok("status 'rejected' cannot be applied",
   grepl("rejected", x32_err(mb_apply_exclusions(x32_cf_long,
                                                status = "rejected",
                                                quiet = TRUE)), fixed = TRUE))
ok("status prior2016 selects H03 only",
   identical(x32_rules$rule_id[x32_rules$status == "prior2016"], "H03"))
x32_both <- x32_capture(mb_apply_exclusions(
  rbind(x32_row("a", "ihd", icd = "2012-01-01"),
        x32_row("a", "dyslipidemia", rx = "2013-02-01")),
  dispensings = data.frame(pnr = "a", atc = "C10AA01",
                           eksd = as.Date(c("2013-01-01", "2013-02-01"))),
  status = c("default", "prior2016"), as_of = as.Date("2014-01-01"),
  codes = codes))
ok("default + prior2016: H03 replaces E01, with a message",
   any(grepl("E01 not applied: H03 replaces it", x32_both$messages,
             fixed = TRUE)) &&
   !any(grepl("rule E01: updated", x32_both$messages, fixed = TRUE)) &&
   !"dyslipidemia" %in% x32_both$value$condition)

## 32.9 P03 also acts on the diabetes_type2 subgroup ----

x32_t2_codes <- codes[codes$condition == "diabetes", ]
x32_t2_codes$condition <- "diabetes_type2"
x32_t2_long <- x32_row("young", "diabetes_type2", rx = "2020-03-01")
x32_t2 <- mb_apply_exclusions(
  x32_t2_long, dispensings = x32_p03_disp, person = x32_p03_person,
  rules = x32_rules[x32_rules$rule_id == "P03", ], codes = x32_t2_codes,
  quiet = TRUE)
ok("P03 applies when diabetes_type2 is loaded instead of diabetes",
   nrow(x32_t2) == 0L)

## 32.10 E03 uses I70, I73, I74, not aneurysms ----

x32_e03_long <- x32_row("pa", "dyslipidemia", rx = "2011-02-01")
x32_e03_disp <- data.frame(pnr = "pa", atc = "C10AA01",
                           eksd = as.Date(c("2011-01-01", "2011-02-01")))
x32_e03 <- function(code) {
  mb_apply_exclusions(
    x32_e03_long, dispensings = x32_e03_disp,
    excluder_onsets = data.frame(pnr = "pa", code_or_condition = code,
                                 onset_date = as.Date("2010-01-01")),
    rules = x32_rules[x32_rules$rule_id == "E03", ], codes = codes,
    quiet = TRUE)
}
ok("E03 fires after I70 (atherosclerosis)", nrow(x32_e03("DI702")) == 0L)
ok("E03 does not fire after I71 (aortic aneurysm)",
   nrow(x32_e03("DI714")) == 1L)

## 32.11 Excluders are read from the input, not after other rules ----

# A custom hierarchy rule whose excluder (prostate) is the target of P01.
# Schema 2.5: the excluder is used as extracted, so P01 removing it first
# must not switch the hierarchy rule off.
x32_chain <- rbind(
  x32_one,
  x32_rules[x32_rules$rule_id == "P01", names(x32_one)])
x32_chain[1, c("rule_id", "target", "excluder_condition", "excluder_icd")] <-
  list("H99", "ihd", "prostate", NA)
x32_chain_out <- mb_apply_exclusions(
  rbind(x32_row("w", "prostate", icd = "2010-01-01"),
        x32_row("w", "ihd", icd = "2012-01-01")),
  person = data.frame(pnr = "w", sex = 2L), rules = x32_chain, quiet = TRUE)
ok("an excluder removed by an earlier rule still counts as excluder",
   nrow(x32_chain_out) == 0L)

## 32.12 E17: pain drugs after musculoskeletal disease (sensitivity) ----

x32_pain_long <- rbind(x32_row("q", "osteoarthritis", icd = "2012-01-01"),
                       x32_row("q", "pain", rx = "2013-04-01"))
x32_pain_disp <- data.frame(pnr = "q", atc = "N02BE01",
                            eksd = as.Date(c("2013-01-01", "2013-02-01",
                                             "2013-03-01", "2013-04-01")))
ok("E17 is a sensitivity rule, not default",
   x32_rules$status[x32_rules$rule_id == "E17"] == "sensitivity")
ok("E17 is off by default",
   "pain" %in% mb_apply_exclusions(x32_pain_long,
                                   dispensings = x32_pain_disp,
                                   codes = codes, quiet = TRUE)$condition)
ok("E17 removes pain drugs dispensed after osteoarthritis",
   !"pain" %in% mb_apply_exclusions(x32_pain_long,
                                    dispensings = x32_pain_disp,
                                    status = "sensitivity",
                                    codes = codes, quiet = TRUE)$condition)

## 32.13 Scale: no per-person loop ----

# 5000 persons with 10 statin dispensings each, 100 days apart from
# 2005-01-01, so the route starts 2005-04-11. Half have IHD from 2005-03-01
# (route rebuilt and gone), half from 2006-01-01 (route began before IHD and
# is left alone). The per-person loop took about 10 ms per person (about a
# minute here); the grouped version takes under a second. The bound is
# generous so a slow server does not fail it.
x32_n <- 5000
x32_ids <- paste0("s", seq_len(x32_n))
x32_ihd <- as.Date(ifelse(seq_len(x32_n) %% 2 == 0, "2005-03-01",
                          "2006-01-01"))
x32_big_disp <- data.frame(
  pnr = rep(x32_ids, each = 10), atc = "C10AA01",
  eksd = as.Date("2005-01-01") + rep(seq(0, 900, by = 100), x32_n))
x32_big_long <- rbind(
  data.frame(pnr = x32_ids, condition = "ihd",
             onset_date = x32_ihd, icd_date = x32_ihd,
             rx_date = as.Date(NA), source = "diagnosis"),
  data.frame(pnr = x32_ids, condition = "dyslipidemia",
             onset_date = as.Date("2005-04-11"), icd_date = as.Date(NA),
             rx_date = as.Date("2005-04-11"), source = "medication"))
x32_time <- system.time(
  x32_big <- mb_apply_exclusions(x32_big_long, dispensings = x32_big_disp,
                                 rules = x32_rules[x32_rules$rule_id == "E01", ],
                                 codes = codes, quiet = TRUE))[["elapsed"]]
# The only wall-clock check in the suite. A loaded server, valgrind or a
# coverage run can be slow without any code change, so it can be switched off
# with REGMORBIDITY_SKIP_TIMING=true; the correctness check below still runs.
if (nzchar(Sys.getenv("REGMORBIDITY_SKIP_TIMING"))) {
  skip("REGMORBIDITY_SKIP_TIMING is set - the 20-second bound is not checked")
} else {
  ok("E01 on 5000 persons finishes in under 20 seconds",
     x32_time < 20)
}
x32_big_dys <- x32_big$pnr[x32_big$condition == "dyslipidemia"]
ok("E01 on 5000 persons: routes before IHD kept, routes after IHD gone",
   length(x32_big_dys) == x32_n / 2 &&
   all(x32_big_dys %in% x32_ids[x32_ihd == as.Date("2006-01-01")]))


# 33. Default exclusion rules: one test per kind of rule ----
# Sections 30 and 32 reach E01, E02, E03, E10, E13, E17, H01, P01 and P03.
# The kinds of rule they leave untested are covered here, one small
# synthetic case each: a partial drug list (E12, E13 on C08D, E14), two
# partial rules adding up on one target, an excluder window (E16), P03 at the
# 40th birthday and for men, H01 through excluder_onsets, and E02's TIA
# codes. These are the rules that move the hypertension, dyslipidemia and
# diabetes counts. 33.9 runs all the default rules together on everyone.
# x32_row() (one person-condition row) comes from section 32.

cat("\n=== 33. default exclusion rules, one test per kind ===\n")
x33_rules <- mb_exclusion_rules()
x33_pick <- function(ids) x33_rules[x33_rules$rule_id %in% ids, ]
x33_disp <- function(pnr, atc, eksd) {
  data.frame(pnr = pnr, atc = atc, eksd = as.Date(eksd),
             stringsAsFactors = FALSE)
}
x33_messages <- function(expr) {
  seen <- character(0)
  value <- withCallingHandlers(expr, message = function(m) {
    seen <<- c(seen, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, messages = seen)
}
x33_rx <- function(out, pnr, condition) {
  out$rx_date[out$pnr == pnr & out$condition == condition]
}

## 33.1 E12: after CKD only the diuretics C03 are ignored ----
# k1's route began with two diuretics after CKD; her ACE inhibitors still
# qualify a year later. k2 used only ACE inhibitors and is not touched.
x33_e12_long <- rbind(
  x32_row("k1", "ckd", icd = "2010-01-01"),
  x32_row("k1", "hypertension", rx = "2011-02-01"),
  x32_row("k2", "ckd", icd = "2010-01-01"),
  x32_row("k2", "hypertension", rx = "2011-02-01"))
x33_e12_disp <- rbind(
  x33_disp("k1", c("C03AA03", "C03AA03", "C09AA02", "C09AA02"),
           c("2011-01-01", "2011-02-01", "2012-01-01", "2012-02-01")),
  x33_disp("k2", "C09AA02", c("2011-01-01", "2011-02-01")))
x33_e12 <- mb_apply_exclusions(x33_e12_long, dispensings = x33_e12_disp,
                               rules = x33_pick("E12"), codes = codes,
                               quiet = TRUE)
ok("E12: diuretics after CKD are ignored, the ACE inhibitors still count",
   identical(x33_rx(x33_e12, "k1", "hypertension"), as.Date("2012-02-01")))
ok("E12: a person with no diuretics is left as extracted",
   identical(x33_rx(x33_e12, "k2", "hypertension"), as.Date("2011-02-01")))

## 33.2 E13: after AF, verapamil (C08D) is ignored, amlodipine (C08C) is not ----
x33_e13_long <- rbind(
  x32_row("v", "atrial_fibrillation", icd = "2010-01-01"),
  x32_row("v", "hypertension", rx = "2011-02-01"),
  x32_row("am", "atrial_fibrillation", icd = "2010-01-01"),
  x32_row("am", "hypertension", rx = "2011-02-01"))
x33_e13_disp <- rbind(
  x33_disp("v", "C08DA01", c("2011-01-01", "2011-02-01")),
  x33_disp("am", "C08CA01", c("2011-01-01", "2011-02-01")))
x33_e13 <- mb_apply_exclusions(x33_e13_long, dispensings = x33_e13_disp,
                               rules = x33_pick("E13"), codes = codes,
                               quiet = TRUE)
ok("E13: verapamil after AF does not make hypertension (rx-only row gone)",
   !"v" %in% x33_e13$pnr[x33_e13$condition == "hypertension"])
ok("E13: amlodipine after AF still does (C08D does not cover C08C)",
   identical(x33_rx(x33_e13, "am", "hypertension"), as.Date("2011-02-01")))

## 33.3 E14: after migraine, propranolol is ignored, bisoprolol is not ----
x33_e14_long <- rbind(
  x32_row("pr", "migraine", icd = "2010-01-01"),
  x32_row("pr", "hypertension", rx = "2011-02-01"),
  x32_row("bi", "migraine", icd = "2010-01-01"),
  x32_row("bi", "hypertension", rx = "2011-02-01"))
x33_e14_disp <- rbind(
  x33_disp("pr", "C07AA05", c("2011-01-01", "2011-02-01")),
  x33_disp("bi", "C07AB07", c("2011-01-01", "2011-02-01")))
x33_e14 <- mb_apply_exclusions(x33_e14_long, dispensings = x33_e14_disp,
                               rules = x33_pick("E14"), codes = codes,
                               quiet = TRUE)
ok("E14: propranolol after migraine is ignored, bisoprolol still counts",
   !"pr" %in% x33_e14$pnr[x33_e14$condition == "hypertension"] &&
     identical(x33_rx(x33_e14, "bi", "hypertension"), as.Date("2011-02-01")))

## 33.4 Two partial rules on one target add up (E12 + E13) ----
# u has CKD and AF. Her route began with a diuretic and a beta-blocker.
# Either rule alone leaves a qualifying pair (one of those plus the ACE
# inhibitor in June 2011, so onset 2011-06-01). Together they leave only the
# ACE inhibitors, which qualify in 2015. Under the old engine the second
# rule overwrote the first and gave 2011-06-01.
x33_u_long <- rbind(
  x32_row("u", "ckd", icd = "2010-01-01"),
  x32_row("u", "atrial_fibrillation", icd = "2010-01-01"),
  x32_row("u", "hypertension", rx = "2011-02-01"))
x33_u_disp <- x33_disp("u",
  c("C03AA03", "C07AB02", "C09AA02", "C09AA02", "C09AA02"),
  c("2011-01-01", "2011-02-01", "2011-06-01", "2015-01-01", "2015-03-01"))
x33_u_run <- function(ids) {
  x33_messages(mb_apply_exclusions(x33_u_long, dispensings = x33_u_disp,
                                   rules = x33_pick(ids), codes = codes))
}
x33_u12 <- x33_u_run("E12")$value
x33_u13 <- x33_u_run("E13")$value
x33_u_both <- x33_u_run(c("E12", "E13"))
ok("E12 alone and E13 alone each move u's onset to 2011-06-01",
   identical(x33_rx(x33_u12, "u", "hypertension"), as.Date("2011-06-01")) &&
     identical(x33_rx(x33_u13, "u", "hypertension"), as.Date("2011-06-01")))
ok("E12 + E13 together ignore both drug groups: onset 2015-03-01",
   identical(x33_rx(x33_u_both$value, "u", "hypertension"),
             as.Date("2015-03-01")))
ok("the message names both rules in one line",
   any(grepl("E12, E13", x33_u_both$messages, fixed = TRUE)))
ok("E13 + E12 in the other order gives the same table",
   identical(x33_u_both$value,
             mb_apply_exclusions(x33_u_long, dispensings = x33_u_disp,
                                 rules = x33_pick(c("E12", "E13"))[2:1, ],
                                 codes = codes, quiet = TRUE)))

## 33.5 E16: the excluder window (status sensitivity) ----
# E16 ignores pain drugs for 1825 days (5 years) after a cancer diagnosis.
# c5 had four in 2011, inside the window, and four in 2016, after it. The
# 2016 ones count, so the route moves to 2016 rather than disappearing.
x33_e16_long <- rbind(x32_row("c5", "cancer", icd = "2010-01-01"),
                      x32_row("c5", "pain", rx = "2011-04-01"))
x33_e16_disp <- x33_disp("c5", "N02BE01",
  c("2011-01-01", "2011-02-01", "2011-03-01", "2011-04-01",
    "2016-02-01", "2016-03-01", "2016-04-01", "2016-05-01"))
x33_e16 <- function(...) {
  mb_apply_exclusions(x33_e16_long, dispensings = x33_e16_disp,
                      codes = codes, quiet = TRUE, ...)
}
ok("E16 is not a default rule: pain left as extracted",
   identical(x33_rx(x33_e16(), "c5", "pain"), as.Date("2011-04-01")))
ok("E16 (status sensitivity): pain drugs inside the 5-year window ignored",
   identical(x33_rx(x33_e16(status = "sensitivity"), "c5", "pain"),
             as.Date("2016-05-01")))
x33_nowin <- x33_pick("E16")
x33_nowin$excluder_window_days <- NA
# status still filters a custom rules table, so it is needed here too.
ok("the same rule without a window ignores them for good: pain row gone",
   !"pain" %in% x33_e16(rules = x33_nowin, status = "sensitivity")$condition)

## 33.6 P03: the 40th birthday itself, men, and other diabetes drugs ----
# w turns 40 on 2020-05-10. Metformin the day before is ignored; on the
# birthday it counts. A man with the same dispensings, and a woman with no
# birthdate, are left as extracted. y2 is under 40, but only metformin
# (A10BA02) is ignored, not her sulfonylurea (A10BB01).
x33_p03_long <- rbind(
  x32_row("w", "diabetes", rx = "2020-05-10"),
  x32_row("m", "diabetes", rx = "2020-05-10"),
  x32_row("nb", "diabetes", rx = "2020-05-10"),
  x32_row("y2", "diabetes", rx = "2015-02-01"))
x33_p03_disp <- rbind(
  x33_disp(rep(c("w", "m", "nb"), each = 3), "A10BA02",
           rep(c("2020-05-09", "2020-05-10", "2020-08-01"), 3)),
  x33_disp("y2", c("A10BA02", "A10BB01", "A10BB01"),
           c("2015-01-01", "2015-02-01", "2015-03-01")))
x33_p03_person <- data.frame(
  pnr = c("w", "m", "nb", "y2"), sex = c(2L, 1L, 2L, 2L),
  birthdate = as.Date(c("1980-05-10", "1980-05-10", NA, "1990-01-01")),
  stringsAsFactors = FALSE)
x33_p03 <- mb_apply_exclusions(x33_p03_long, dispensings = x33_p03_disp,
                               person = x33_p03_person,
                               rules = x33_pick("P03"), codes = codes,
                               quiet = TRUE)
ok("P03: metformin on the 40th birthday counts, the day before does not",
   identical(x33_rx(x33_p03, "w", "diabetes"), as.Date("2020-08-01")))
ok("P03: a man with the same dispensings is left as extracted",
   identical(x33_rx(x33_p03, "m", "diabetes"), as.Date("2020-05-10")))
ok("P03: a woman with no birthdate is left as extracted",
   identical(x33_rx(x33_p03, "nb", "diabetes"), as.Date("2020-05-10")))
ok("P03: only metformin is ignored; a young woman's sulfonylurea counts",
   identical(x33_rx(x33_p03, "y2", "diabetes"), as.Date("2015-03-01")))

## 33.7 H01 through excluder_onsets (cystic_fibrosis not loaded) ----
# H01 drops pulmonary when cystic fibrosis came first. Without the
# cystic_fibrosis key in the data, the excluder is an E84 code in
# excluder_onsets, here in the LPR form DE840.
x33_h01_long <- rbind(x32_row("cf", "pulmonary", rx = "2015-01-01"),
                      x32_row("late", "pulmonary", rx = "2009-01-01"))
x33_h01 <- mb_apply_exclusions(
  x33_h01_long,
  excluder_onsets = data.frame(pnr = c("cf", "late"),
                               code_or_condition = "DE840",
                               onset_date = as.Date(c("2010-01-01",
                                                      "2012-01-01"))),
  rules = x33_pick("H01"), codes = codes, quiet = TRUE)
ok("H01: E84 in excluder_onsets before pulmonary drops pulmonary",
   !"cf" %in% x33_h01$pnr)
ok("H01: E84 after pulmonary leaves pulmonary in place",
   "late" %in% x33_h01$pnr)

## 33.8 E02: TIA counts as an excluder, transient global amnesia does not ----
# E02 lists G450-G453, G458 and G459, but not G454 (transient global
# amnesia), so a G45 prefix would be wrong.
x33_e02 <- function(code) {
  mb_apply_exclusions(
    x32_row("st", "dyslipidemia", rx = "2011-02-01"),
    dispensings = x33_disp("st", "C10AA01", c("2011-01-01", "2011-02-01")),
    excluder_onsets = data.frame(pnr = "st", code_or_condition = code,
                                 onset_date = as.Date("2010-01-01")),
    rules = x33_pick("E02"), codes = codes, quiet = TRUE)
}
ok("E02: statins after a TIA (DG459) are ignored", nrow(x33_e02("DG459")) == 0)
ok("E02: statins after transient global amnesia (DG454) still count",
   nrow(x33_e02("DG454")) == 1)

## 33.9 All default rules together ----
# Every person above at once, under status = "default", with all the inputs
# supplied. Rules acting on different people or targets must not disturb
# each other, so each person comes out as in the single-rule runs above.
x33_all_long <- rbind(x33_e12_long, x33_e13_long, x33_u_long,
                      x33_p03_long, x33_h01_long,
                      x32_row("st", "dyslipidemia", rx = "2011-02-01"))
x33_all_disp <- rbind(x33_e12_disp, x33_e13_disp, x33_u_disp, x33_p03_disp,
                      x33_disp("st", "C10AA01", c("2011-01-01", "2011-02-01")))
x33_all <- mb_apply_exclusions(
  x33_all_long, dispensings = x33_all_disp, person = x33_p03_person,
  excluder_onsets = data.frame(
    pnr = c("cf", "late", "st"), code_or_condition = c("DE840", "DE840", "DI634"),
    onset_date = as.Date(c("2010-01-01", "2012-01-01", "2010-01-01"))),
  codes = codes, quiet = TRUE)
x33_expect <- list(c("k1", "2012-02-01"), c("k2", "2011-02-01"),
                   c("am", "2011-02-01"), c("u", "2015-03-01"))
ok("all defaults together: each hypertension row as in its own test",
   all(vapply(x33_expect, function(e)
     identical(x33_rx(x33_all, e[1], "hypertension"), as.Date(e[2])),
     logical(1))) &&
     !"v" %in% x33_all$pnr[x33_all$condition == "hypertension"])
ok("all defaults together: P03, H01 and E02 as in their own tests",
   identical(x33_rx(x33_all, "w", "diabetes"), as.Date("2020-08-01")) &&
     identical(x33_rx(x33_all, "m", "diabetes"), as.Date("2020-05-10")) &&
     identical(x33_rx(x33_all, "y2", "diabetes"), as.Date("2015-03-01")) &&
     !"cf" %in% x33_all$pnr && "late" %in% x33_all$pnr &&
     !"st" %in% x33_all$pnr)


# 34. ICD-10 code shape (review core-02) ----

# The cl_* helpers below are shared by sections 34-45. Named cl_* so they
# cannot collide with the rest of the suite.
cl_error <- function(expr) {
  tryCatch({ suppressMessages(expr); "" },
           error = function(e) conditionMessage(e))
}
cl_warnings <- function(expr, class = "warning") {
  seen <- character(0)
  withCallingHandlers(suppressMessages(expr), warning = function(w) {
    if (inherits(w, class)) seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  seen
}
cl_messages <- function(expr) {
  seen <- character(0)
  withCallingHandlers(expr, message = function(m) {
    seen <<- c(seen, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  seen
}
cl_dir <- function(name) {
  d <- file.path(tempdir(), "cl_review", name)
  unlink(d, recursive = TRUE)
  dir.create(d, recursive = TRUE)
  d
}
cl_write <- function(df, dir, file) {
  utils::write.csv(df, file.path(dir, file), row.names = FALSE, na = "")
}

cat("\n=== 34. ICD-10 codes must be prefixes, not ranges or wildcards ===\n")
# E10* used to become the regex ^(E10*), which matches E11-E14; I10-I15
# matched nothing. Both loaded with "Code list OK".
# One condition per code, so the redundancy warning (E10 covers E10.9) does
# not fire on the "accepted forms" check.
icd_rule <- function(code) {
  key <- if (length(code) == 1L) "x" else paste0("x", seq_along(code))
  data.frame(condition = key, vocab_id = "ICD10", code = code,
             stringsAsFactors = FALSE)
}
e_wild  <- cl_error(mb_codelist(icd_rule("E10*")))
e_range <- cl_error(mb_codelist(icd_rule("I10-I15")))
ok("a wildcard ICD-10 code (E10*) is rejected (regression)",
   grepl("E10\\*", e_wild) && grepl("wildcards are not supported", e_wild))
ok("a range ICD-10 code (I10-I15) is rejected, naming its condition",
   grepl("I10-I15 (x)", e_range, fixed = TRUE))
ok("the message says what to write instead",
   grepl("list each prefix", e_range))
ok("WHO, Danish D, dotted and D-chapter forms are all accepted",
   !nzchar(cl_error(mb_codelist(icd_rule(c("E10", "DE109", "E10.9", "D86",
                                           "DD86"))))))
ok("every bundled ICD-10 code passes the shape check",
   !nzchar(cl_error(mb_codelist(CODES, subgroups = TRUE))))

# 35. Rule columns are read from ATC rows (review core-08) ----

cat("\n=== 35. min_prescriptions / window_days belong to ATC rows ===\n")
mixed_rule <- data.frame(condition = "dm", vocab_id = c("ATC", "ICD10"),
                         code = c("A10", "E10"),
                         min_prescriptions = c(2, NA),
                         window_days = c(365, NA), stringsAsFactors = FALSE)
ok("a blank ICD10 rule beside ATC 2/365 is not a conflict (regression)",
   !nzchar(cl_error(mb_codelist(mixed_rule))))
ok("the ATC rule is kept as written",
   suppressMessages(mb_codelist(mixed_rule))$min_prescriptions[1] == 2)

atc_conflict <- data.frame(condition = "dm", vocab_id = "ATC",
                           code = c("A10A", "A10B"),
                           min_prescriptions = c(2, 3), window_days = 365,
                           stringsAsFactors = FALSE)
ok("two different ATC rules for one condition are still an error",
   grepl("conflicting min_prescriptions on its ATC rows",
         cl_error(mb_codelist(atc_conflict))))

no_rule <- data.frame(condition = "dm", vocab_id = "ATC", code = "A10",
                      stringsAsFactors = FALSE)
w_rule <- cl_warnings(mb_codelist(no_rule), "mb_missing_rule_warning")
ok("an ATC condition with no min_prescriptions warns, naming it (regression)",
   length(w_rule) == 1 && grepl("'dm'", w_rule) &&
     grepl("no time window", w_rule))
ok("the warning gives the fix",
   grepl("min_prescriptions = 2", w_rule))
ok("the fallback itself is unchanged: one dispensing",
   suppressWarnings(suppressMessages(mb_codelist(no_rule)))$min_prescriptions == 1)
ok("the bundled lists never rely on the fallback",
   !length(cl_warnings(mb_codelist(CODES, subgroups = TRUE),
                       "mb_missing_rule_warning")))
ok("ICD-only conditions do not warn (the rule is not used there)",
   !length(cl_warnings(mb_codelist(icd_rule("E10")),
                       "mb_missing_rule_warning")))
ok("QA helpers do not repeat the warning (they never use the rule)",
   !length(cl_warnings(mb_lookup("A10BA02", no_rule),
                       "mb_missing_rule_warning")) &&
   !length(cl_warnings(mb_overlap(no_rule, verbose = FALSE),
                       "mb_missing_rule_warning")))

# 36. Unreadable cells stop the load (review CL-08) ----

cat("\n=== 36. malformed exclude / min_prescriptions / window_days ===\n")
d42 <- cl_dir("unreadable")
cl_write(data.frame(condition = "htn", vocab_id = "ATC",
                    code = c("C02", "C02CA"), exclude = c("", "x"),
                    min_prescriptions = 2, window_days = 365),
         d42, "htn.csv")
e_excl <- cl_error(mb_codelist(d42))
ok("an exclude cell of 'x' is an error, not an inclusion (regression)",
   grepl("exclude", e_excl) && grepl("'x'", e_excl))
ok("the error names the file and the spreadsheet line",
   grepl("htn.csv", e_excl) && grepl("line 3", e_excl))

d42b <- cl_dir("unreadable_numbers")
cl_write(data.frame(condition = "newcond", vocab_id = "ATC", code = "A10",
                    min_prescriptions = "two", window_days = 365),
         d42b, "newcond.csv")
ok("min_prescriptions 'two' is an error, not the default 1 (regression)",
   grepl("min_prescriptions.*'two'", cl_error(mb_codelist(d42b))))

cl_write(data.frame(condition = "newcond", vocab_id = "ATC", code = "A10",
                    min_prescriptions = 2, window_days = "365 days"),
         d42b, "newcond.csv")
ok("window_days '365 days' is an error, not 'no window' (regression)",
   grepl("window_days.*'365 days'", cl_error(mb_codelist(d42b))))

frac <- data.frame(condition = "f", vocab_id = "ATC", code = "A10",
                   min_prescriptions = 2.5, window_days = 365)
zero <- data.frame(condition = "f", vocab_id = "ATC", code = "A10",
                   min_prescriptions = 0, window_days = 365)
ok("a fraction or a zero is not a whole number of 1 or more",
   nzchar(cl_error(mb_codelist(frac))) && nzchar(cl_error(mb_codelist(zero))))

spelled <- data.frame(condition = "s", vocab_id = "ATC",
                      code = c("C02", "C02CA", "C03"),
                      exclude = c("no", "yes", NA),
                      min_prescriptions = c(" 2 ", "2", "2.0"),
                      window_days = 365, stringsAsFactors = FALSE)
spelled_out <- suppressMessages(mb_codelist(spelled))
ok("yes/no/blank and padded whole numbers are still read",
   identical(spelled_out$exclude, c(FALSE, TRUE, FALSE)) &&
     all(spelled_out$min_prescriptions == 2))

# 37. Blank condition cells (review CL-09) ----

cat("\n=== 37. a blank condition cell is filled or refused, never lost ===\n")
d43 <- cl_dir("blank_condition")
cl_write(data.frame(condition = c("htn", "", "htn"),
                    vocab_id = c("ATC", "ATC", "ICD10"),
                    code = c("C02", "C03", "I10"),
                    min_prescriptions = 2, window_days = 365),
         d43, "htn.csv")
m43 <- character(0)
filled <- withCallingHandlers(mb_codelist(d43), message = function(m) {
  m43 <<- c(m43, conditionMessage(m)); invokeRestart("muffleMessage")
})
ok("a blank cell in a one-condition file is filled with that condition (regression)",
   identical(sort(unique(filled$condition)), "htn") &&
     "C03" %in% filled$code[filled$condition == "htn"])
ok("the filling is reported, with the line",
   any(grepl("htn.csv.*line\\(s\\) 3.*'htn'", m43)))

cl_write(data.frame(condition = c("a", "", "b"), vocab_id = "ATC",
                    code = c("A10", "C03", "C09"),
                    min_prescriptions = 2, window_days = 365),
         d43, "htn.csv")
ok("a blank cell in a file naming two conditions is an error",
   grepl("cannot be assigned", cl_error(mb_codelist(d43))))

no_key <- data.frame(condition = c("dm", NA), vocab_id = "ATC",
                     code = c("A10", "C03"), min_prescriptions = 2,
                     window_days = 365, stringsAsFactors = FALSE)
ok("a data frame row with no condition key fails validation",
   grepl("no condition key", cl_error(mb_codelist(no_key))))

# 38. mb_check_codes() on the diagnosis register (review DOC-06) ----

cat("\n=== 38. mb_check_codes checks ICD-10 lists against LPR ===\n")
chk_codes <- data.frame(condition = c("dm", "dm", "dm", "hf", "ast"),
                        vocab_id = c("ICD10", "ICD10", "ATC", "ICD10",
                                     "ICD10"),
                        code = c("E10", "E11", "A10", "I50", "DJ45"),
                        min_prescriptions = 2, window_days = 365,
                        stringsAsFactors = FALSE)
chk_lpr <- data.frame(pnr = c("a", "b", "c"),
                      C_DIAG = c("DE119", "DI500", "DJ450"),
                      D_INDDTO = as.Date(c("2012-01-01", "2013-01-01",
                                           "2014-01-01")),
                      stringsAsFactors = FALSE)
chk_icd <- suppressMessages(mb_check_codes(chk_lpr, chk_codes,
                                           code_col = "C_DIAG",
                                           vocab = "ICD10"))
ok("ICD-10 codes are checked against LPR with the Danish D (regression)",
   chk_icd$found[chk_icd$code == "E11"] && chk_icd$found[chk_icd$code == "I50"])
ok("a list code written DJ45 matches the register's DJ450",
   chk_icd$found[chk_icd$code == "DJ45"])
ok("a code nobody has is reported as not found",
   !chk_icd$found[chk_icd$code == "E10"])
ok("only the ICD-10 half is checked", !"A10" %in% chk_icd$code)
ok("ATC on a diagnosis column stops and names the right vocab",
   grepl("vocab = \"ICD10\"",
         cl_error(mb_check_codes(chk_lpr, chk_codes, code_col = "C_DIAG"))))

chk_lmdb <- data.frame(pnr = "a", atc = c("A10BA02", "A10BA02"),
                       eksd = as.Date(c("2011-01-01", "2011-02-01")),
                       stringsAsFactors = FALSE)
chk_atc <- suppressMessages(mb_check_codes(chk_lmdb, chk_codes))
ok("the ATC default still works, n_dispensings kept as before",
   chk_atc$n_records[chk_atc$code == "A10"] == 2 &&
     identical(chk_atc$n_dispensings, chk_atc$n_records))
ok("ICD10 on an ATC column stops and names the right vocab",
   grepl("vocab = \"ATC\"",
         cl_error(mb_check_codes(chk_lmdb, chk_codes, code_col = "atc",
                                 vocab = "ICD10"))))

# 39. mb_lookup() keeps ATC and ICD-10 apart (review DOC-07, CL-12) ----

cat("\n=== 39. mb_lookup matches one vocabulary per code ===\n")
lk_codes <- data.frame(condition = c("hyp", "cancer"),
                       vocab_id = c("ATC", "ICD10"), code = c("C09", "C09"),
                       min_prescriptions = 2, window_days = 365,
                       stringsAsFactors = FALSE)
ok("an ACE inhibitor is not reported as cancer (regression)",
   identical(mb_lookup("C09AA02", lk_codes)$condition, "hyp"))
ok("a Danish diagnosis code is looked up as ICD-10 only",
   identical(mb_lookup("DC099", lk_codes)$condition, "cancer"))
ok("a three-character code is read as ICD-10 by default",
   identical(mb_lookup("C09", lk_codes)$condition, "cancer"))
ok("vocab = \"ATC\" looks it up as an ATC group instead",
   identical(mb_lookup("C09", lk_codes, vocab = "ATC")$condition, "hyp"))
ok("the documented example C02CA01 no longer claims cancer",
   !"cancer" %in% mb_lookup("C02CA01",
                            suppressMessages(mb_codelist(CODES)))$condition)

# 40. mb_overlap() respects the covering condition's exclusions (review CL-14) ----

cat("\n=== 40. an excluded code is not an overlap ===\n")
ov_settled <- data.frame(condition = c("hyp", "hyp", "pros"),
                         vocab_id = "ATC", code = c("C02C", "C02CA", "C02CA"),
                         exclude = c(FALSE, TRUE, FALSE),
                         min_prescriptions = 2, window_days = 365,
                         stringsAsFactors = FALSE)
ok("C02C vs C02CA is not reported when hyp excludes C02CA (regression)",
   nrow(mb_overlap(ov_settled, verbose = FALSE)) == 0)
ov_partial <- ov_settled
ov_partial$code[2] <- "C02CA01"
ok("an exclusion of only part of the code still leaves the overlap",
   nrow(mb_overlap(ov_partial, verbose = FALSE)) == 1)
ok("the bundled hypertension/prostate pair is no longer reported",
   !any(mb_overlap(suppressMessages(mb_codelist(CODES)),
                   verbose = FALSE)$code_b == "C02CA"))

# 41. mb_compare() also compares condition_groups.csv (review CL-15) ----

cat("\n=== 41. a groups-table change is a definition change ===\n")
cmp_csv <- function(dir, key, code) {
  cl_write(data.frame(condition = key, vocab_id = "ATC", code = code,
                      min_prescriptions = 2, window_days = 365),
           dir, paste0(key, ".csv"))
}
cmp_groups <- function(dir, b_level, b_of) {
  cl_write(data.frame(condition = c("a", "b"), level = c("group", b_level),
                      subgroup_of = c("", b_of)),
           dir, "condition_groups.csv")
}
cmp_old <- cl_dir("cmp_old"); cmp_new <- cl_dir("cmp_new")
for (d in c(cmp_old, cmp_new)) { cmp_csv(d, "a", "A10"); cmp_csv(d, "b", "A10A") }
cmp_groups(cmp_old, "group", "")
cmp_groups(cmp_new, "subgroup", "a")
cmp <- suppressMessages(mb_compare(cmp_old, cmp_new, verbose = FALSE))
ok("b turning into a subgroup of a is reported (regression)",
   any(cmp$change == "group changed" & cmp$condition == "b" &
         cmp$item == "level" & cmp$old == "group" & cmp$new == "subgroup"))
ok("so is its new subgroup_of and replaces_group",
   any(cmp$item == "subgroup_of" & cmp$new == "a") &&
     any(cmp$item == "replaces_group" & cmp$new == "true"))
ok("identical folders still report nothing",
   nrow(suppressMessages(mb_compare(cmp_old, cmp_old, verbose = FALSE))) == 0)

cmp_nogroups <- cl_dir("cmp_nogroups")
cmp_csv(cmp_nogroups, "a", "A10"); cmp_csv(cmp_nogroups, "b", "A10A")
ok("a groups table that only restates the default is not a change",
   nrow(suppressMessages(mb_compare(cmp_nogroups, cmp_old,
                                    verbose = FALSE))) == 0)

rule_old <- data.frame(condition = "dm", vocab_id = c("ATC", "ICD10"),
                       code = c("A10", "E10"), min_prescriptions = 2,
                       window_days = 365, stringsAsFactors = FALSE)
rule_new <- rule_old
rule_new$min_prescriptions[2] <- NA
rule_new$window_days[2] <- NA
ok("blanking the unused rule on an ICD10 row is not a rule change",
   nrow(mb_compare(rule_old, rule_new, verbose = FALSE)) == 0)

# 42. mb_count_conditions() refuses long input (review TST-6) ----

cat("\n=== 42. long output must be widened before counting ===\n")
long_one <- data.frame(pnr = "a", condition = "diabetes",
                       onset_date = as.Date("2010-01-01"),
                       icd_date = as.Date("2010-01-01"),
                       rx_date = as.Date(NA), stringsAsFactors = FALSE)
e_long <- cl_error(mb_count_conditions(long_one, verbose = FALSE))
ok("long output is an error, not n_conditions 2 for one condition (regression)",
   grepl("long output", e_long) && grepl("mb_to_wide", e_long))
ok("onset_date alone (no condition column) is also caught",
   nzchar(cl_error(mb_count_conditions(long_one[, c("pnr", "onset_date")],
                                       verbose = FALSE))))
ok("the widened table counts one condition",
   mb_count_conditions(mb_to_wide(long_one), verbose = FALSE)$n_conditions == 1)

# 43. A date column that is not a condition is flagged (review DOC-04) ----

cat("\n=== 43. index_date counted as a condition gives a warning ===\n")
doc4_long <- data.frame(pnr = c("a", "a"), condition = c("diabetes", "ihd"),
                        onset_date = as.Date(c("2009-04-02", "2018-01-01")),
                        stringsAsFactors = FALSE)
doc4_wide <- mb_to_wide(doc4_long)
doc4_cohort <- merge(data.frame(pnr = c("a", "b"),
                                index_date = as.Date(c("2011-01-01",
                                                       "2012-01-01"))),
                     doc4_wide, by = "pnr", all.x = TRUE)
w_doc4 <- cl_warnings(mb_count_conditions(doc4_cohort, as_of = "2015-01-01",
                                          verbose = FALSE))
ok("a literal as_of on the cohort table warns about index_date (regression)",
   length(w_doc4) == 1 && grepl("index_date", w_doc4))
doc4_fixed <- mb_count_conditions(doc4_cohort, as_of = "2015-01-01",
                                  conditions = setdiff(names(doc4_wide), "pnr"),
                                  verbose = FALSE)
ok("naming the columns (the README fix) counts a as 1, not 2",
   doc4_fixed$n_conditions[doc4_fixed$pnr == "a"] == 1 &&
     !doc4_fixed$multimorbid[doc4_fixed$pnr == "a"])
ok("an as_of column name is skipped, so no warning",
   !length(cl_warnings(mb_count_conditions(doc4_cohort, as_of = "index_date",
                                           verbose = FALSE))))

# 44. Shipped help points only at shipped documents (review DOC-10, TST-12) ----

cat("\n=== 44. help text does not cite unshipped notes ===\n")
# DECISIONS.md, TODO.txt and ASSUMPTIONS_AND_LIMITATIONS.txt are local notes,
# excluded from the build, so a help page citing them is a dead reference.
# Reads the roxygen in R/, which under R CMD check is the copy in 00_pkg_src.
if (!is.na(SRC_R_DIR)) {
  roxygen <- unlist(lapply(list.files(SRC_R_DIR, full.names = TRUE), function(f) {
    lines <- readLines(f, warn = FALSE)
    paste0(basename(f), ": ", lines[startsWith(lines, "#'")])
  }))
  dead <- roxygen[grepl("DECISIONS\\.md|TODO\\.txt|ASSUMPTIONS_AND_LIMITATIONS",
                        roxygen)]
  if (length(dead)) cat("   ", dead, sep = "\n    ")
  ok("no roxygen line cites DECISIONS.md, TODO.txt or ASSUMPTIONS",
     length(roxygen) > 0 && !length(dead))
} else {
  skip("R/ source folder not found - help-text check skipped")
}
# The same rule for the shipped CSVs: mb_exclusion_rules() hands the
# rationale column to users, and mb_codelist() the notes and sources. Before
# the second review of 2026-10-18 they cited DECISIONS.md, EXCLUSION_*.md and
# CODELIST_REVIEW, none of which ship.
x44_csv <- list.files(dirname(CODES), pattern = "\\.csv$", full.names = TRUE,
                      recursive = TRUE)
x44_text <- unlist(lapply(x44_csv, function(f) {
  paste0(basename(f), ": ", readLines(f, warn = FALSE))
}))
x44_dead <- x44_text[grepl(paste0("DECISIONS|TODO\\.txt|ASSUMPTIONS_AND_",
                                  "|EXCLUSION_[A-Z]|CODELIST_REVIEW"),
                           x44_text)]
if (length(x44_dead)) cat("   ", substr(x44_dead, 1, 120), sep = "\n    ")
ok("no shipped CSV cites an unshipped note (regression)",
   length(x44_text) > 0 && !length(x44_dead))

# 45. DESCRIPTION Suggests (review TST-11) ----

cat("\n=== 45. DESCRIPTION declares what the vignette uses ===\n")
# Read from the copy under test. packageDescription() could find a different,
# installed DESCRIPTION when the suite runs on the source tree.
suggests <- read.dcf(file.path(pkg_path, "DESCRIPTION"), fields = "Suggests")[1, 1]
ok("survival is in Suggests (the vignette uses it)",
   grepl("\\bsurvival\\b", suggests))
ok("duckplyr is not in Suggests (nothing uses it)",
   !grepl("duckplyr", suggests))
ok("pkgload is in Suggests (this suite loads the source tree with it)",
   grepl("\\bpkgload\\b", suggests))

# 46. Second review of 2026-10-18 ----
#
# Regressions for the second review of the exclusion engine and the
# extractors. Checks marked "(regression)" failed before their fix; the
# others are controls showing the right answer is still given. Data is
# synthetic and built inline; cl_* helpers come from section 34.

cat("\n=== 46. second review of 2026-10-18 ===\n")

x46_codes <- suppressMessages(mb_codelist(CODES))
x46_htn <- suppressMessages(mb_codelist(CODES, conditions = "hypertension"))
x46_warn <- function(expr) cl_warnings(expr)
# long as mb_merge_all() gives it: the hypertension row from a real batch
# extract (so n_rx is the extractor's own count), plus atrial fibrillation
# diagnosed 2010-01-01, which makes E13 ignore later beta-blockers.
x46_long <- function(lmdb, to = NULL) {
  rx <- mb_extract_medication_batch(lmdb, codes = x46_htn,
                                    from = as.Date("1997-01-01"), to = to,
                                    verbose = FALSE)
  rbind(mb_merge_conditions(NULL, rx$hypertension,
                            condition = "hypertension"),
        data.frame(pnr = "p", condition = "atrial_fibrillation",
                   source = "diagnosis",
                   onset_date = as.Date("2010-01-01"),
                   icd_date = as.Date("2010-01-01"), rx_date = as.Date(NA),
                   n_icd = 1L, n_rx = NA_integer_))
}

## 46.1 Dispensings after the extraction's `to` (review excl-01) ----
# Beta-blockers in 2010 (ignored by E13) and an ACE inhibitor pair in 2014,
# after to = 2012-12-31. Before the fix, the route was rebuilt from the 2014
# pair and hypertension survived with an onset outside the window.
x46_lm1 <- data.frame(pnr = "p",
                      atc = c("C07AB02", "C07AB02", "C09AA01", "C09AA01"),
                      eksd = as.Date(c("2010-02-01", "2010-03-01",
                                       "2014-01-01", "2014-02-01")))
x46_l1 <- x46_long(x46_lm1, to = as.Date("2012-12-31"))
x46_w1 <- x46_warn(x46_r1 <- mb_apply_exclusions(x46_l1, dispensings = x46_lm1,
                                                 codes = x46_codes,
                                                 quiet = TRUE))
ok("dispensings past `to`, no `to` given: row unchanged, with a warning (regression)",
   x46_r1$onset_date[x46_r1$condition == "hypertension"] == as.Date("2010-03-01") &&
     any(grepl("do not reproduce", x46_w1)))
x46_r1b <- mb_apply_exclusions(x46_l1, dispensings = x46_lm1, codes = x46_codes,
                               from = "1997-01-01", to = "2012-12-31",
                               quiet = TRUE)
ok("with the extraction's to=: no hypertension, not an onset after `to` (regression)",
   !"hypertension" %in% x46_r1b$condition)
x46_r1c <- mb_apply_exclusions(x46_l1[, setdiff(names(x46_l1), "n_rx")],
                               dispensings = x46_lm1, codes = x46_codes,
                               to = "2012-12-31", quiet = TRUE)
ok("to= also works on a long table without n_rx (regression)",
   !"hypertension" %in% x46_r1c$condition)
ok("from later than to is an error in mb_apply_exclusions (regression)",
   grepl("later than", cl_error(mb_apply_exclusions(
     x46_l1, from = "2013-01-01", to = "2012-01-01", quiet = TRUE))))

## 46.2 Dispensings with fewer codes (review excl-02) ----
# The complete route moves to the 2011 ACE inhibitor pair. Given only the
# beta-blockers, the rx_date check alone passed and the row was removed.
x46_lm2 <- data.frame(pnr = "p",
                      atc = c("C07AB02", "C07AB02", "C09AA01", "C09AA01"),
                      eksd = as.Date(c("2010-02-01", "2010-03-01",
                                       "2011-01-01", "2011-02-01")))
x46_l2 <- x46_long(x46_lm2)
x46_r2 <- mb_apply_exclusions(x46_l2, dispensings = x46_lm2,
                              codes = x46_codes, quiet = TRUE)
ok("complete dispensings: E13 moves the hypertension onset to 2011-02-01",
   x46_r2$onset_date[x46_r2$condition == "hypertension"] == as.Date("2011-02-01"))
x46_w2 <- x46_warn(x46_r2b <- mb_apply_exclusions(
  x46_l2, dispensings = x46_lm2[1:2, ], codes = x46_codes, quiet = TRUE))
ok("only the codes the rule targets: row kept unchanged, with a warning (regression)",
   x46_r2b$onset_date[x46_r2b$condition == "hypertension"] == as.Date("2010-03-01") &&
     any(grepl("differs from n_rx", x46_w2)))
x46_w2c <- x46_warn(x46_r2c <- mb_apply_exclusions(
  x46_l2, dispensings = x46_lm2[x46_lm2$eksd <= as.Date("2010-12-31"), ],
  codes = x46_codes, quiet = TRUE))
ok("dispensings that end early: row kept unchanged, with a warning (regression)",
   "hypertension" %in% x46_r2c$condition && length(x46_w2c) == 1)

## 46.3 A different dedupe_same_day (review excl-05) ----
# Two antihypertensives on one day in 2013. Extracted with de-duplication
# that is one dispensing; without it, two, and before the fix a single
# pharmacy visit made a new route with no warning.
x46_lm3 <- data.frame(pnr = "p",
                      atc = c("C07AB02", "C07AB02", "C09AA01", "C08CA01"),
                      eksd = as.Date(c("2010-02-01", "2010-03-01",
                                       "2013-01-01", "2013-01-01")))
x46_l3 <- x46_long(x46_lm3)
ok("same dedupe_same_day as the extraction: hypertension removed",
   !"hypertension" %in% mb_apply_exclusions(x46_l3, dispensings = x46_lm3,
                                            codes = x46_codes,
                                            quiet = TRUE)$condition)
x46_w3 <- x46_warn(x46_r3 <- mb_apply_exclusions(
  x46_l3, dispensings = x46_lm3, codes = x46_codes, dedupe_same_day = FALSE,
  quiet = TRUE))
ok("another dedupe_same_day: unchanged with a warning, not a one-visit route (regression)",
   x46_r3$onset_date[x46_r3$condition == "hypertension"] == as.Date("2010-03-01") &&
     length(x46_w3) == 1)

## 46.4 H03 without as_of does not switch E01 off (review excl-04) ----
x46_l4 <- data.frame(pnr = "q", condition = c("dyslipidemia", "ihd"),
                     onset_date = as.Date(c("2012-02-01", "2012-01-01")),
                     icd_date = as.Date(c(NA, "2012-01-01")),
                     rx_date = as.Date(c("2012-02-01", NA)),
                     source = c("medication", "diagnosis"),
                     stringsAsFactors = FALSE)
x46_d4 <- data.frame(pnr = "q", atc = "C10AA01",
                     eksd = as.Date(c("2012-01-01", "2012-02-01")))
x46_w4 <- x46_warn(x46_r4 <- mb_apply_exclusions(
  x46_l4, dispensings = x46_d4, codes = x46_codes,
  status = c("default", "prior2016"), quiet = TRUE))
ok("default + prior2016 without as_of: E01 still applied, with a warning (regression)",
   !"dyslipidemia" %in% x46_r4$condition &&
     any(grepl("H03 replaces E01", x46_w4)))
ok("default + prior2016 with as_of: H03 replaces E01, no warning",
   !length(x46_warn(mb_apply_exclusions(
     x46_l4, dispensings = x46_d4, codes = x46_codes,
     status = c("default", "prior2016"), as_of = "2015-01-01",
     quiet = TRUE))))

## 46.5 Drug rules respect AND logic (review excl-06) ----
# Under AND both routes are required. Before the fix the onset moved three
# years EARLIER to the diagnosis and the row survived without its
# medication half.
x46_c6 <- x46_codes
x46_c6$logic[x46_c6$condition == "dyslipidemia"] <- "AND"
x46_l6 <- data.frame(pnr = "r", condition = c("dyslipidemia", "ihd"),
                     onset_date = as.Date(c("2012-02-01", "2012-01-01")),
                     icd_date = as.Date(c("2009-01-01", "2012-01-01")),
                     rx_date = as.Date(c("2012-02-01", NA)),
                     source = c("both", "diagnosis"), stringsAsFactors = FALSE)
x46_d6 <- data.frame(pnr = "r", atc = "C10AA01",
                     eksd = as.Date(c("2012-01-10", "2012-02-01")))
ok("AND condition losing its medication route is removed (regression)",
   !"dyslipidemia" %in% mb_apply_exclusions(x46_l6, dispensings = x46_d6,
                                            codes = x46_c6,
                                            quiet = TRUE)$condition)
x46_r6 <- mb_apply_exclusions(x46_l6, dispensings = x46_d6,
                              codes = x46_codes, quiet = TRUE)
ok("the same row under OR keeps its diagnosis route",
   x46_r6$onset_date[x46_r6$condition == "dyslipidemia"] == as.Date("2009-01-01"))

## 46.6 P03 on a subgroup with the default codes (review excl-08) ----
x46_l8 <- data.frame(pnr = "w", condition = "diabetes_type2",
                     onset_date = as.Date("2019-06-01"),
                     icd_date = as.Date(NA), rx_date = as.Date("2019-06-01"),
                     source = "medication", stringsAsFactors = FALSE)
x46_d8 <- data.frame(pnr = "w", atc = "A10BA02",
                     eksd = as.Date(c("2019-01-01", "2019-06-01",
                                      "2026-01-01", "2026-02-01")))
x46_p8 <- data.frame(pnr = "w", sex = 2, birthdate = as.Date("1985-03-01"))
ok("P03 target with routes but no ATC rows in codes: a warning, not a hidden message (regression)",
   any(grepl("diabetes_type2", x46_warn(mb_apply_exclusions(
     x46_l8, dispensings = x46_d8, person = x46_p8, codes = x46_codes,
     quiet = TRUE)))))

## 46.7 data.table input and NA ids (review excl-09, excl-12) ----
x46_r9 <- mb_apply_exclusions(data.table::as.data.table(x46_l4),
                              dispensings = x46_d4, codes = x46_codes,
                              quiet = TRUE)
ok("data.table long input works and comes back as a data.table (regression)",
   inherits(x46_r9, "data.table") && !"dyslipidemia" %in% x46_r9$condition)
ok("NA person ids are an error, not one shared person (regression)",
   grepl("missing 'pnr'", cl_error(mb_apply_exclusions(
     data.frame(pnr = c(NA, NA), condition = c("pulmonary", "cystic_fibrosis"),
                onset_date = as.Date(c("2010-01-01", "2005-01-01"))),
     quiet = TRUE))))
ok("quiet = TRUE also silences the default code-list message (regression)",
   !length(cl_messages(mb_apply_exclusions(x46_l4, quiet = TRUE))))

## 46.8 P03 does not count women past 40 before `from` (review excl-10) ----
x46_l10 <- data.frame(pnr = "v", condition = "diabetes",
                      onset_date = as.Date("2015-06-01"),
                      icd_date = as.Date(NA), rx_date = as.Date("2015-06-01"),
                      source = "medication", stringsAsFactors = FALSE)
x46_d10 <- data.frame(pnr = "x", atc = "A10BA02",
                      eksd = as.Date("2015-01-01"))
x46_p10 <- data.frame(pnr = "v", sex = 2, birthdate = as.Date("1950-01-01"))
ok("woman 40 before `from`: not in the missing-dispensings warning (regression)",
   !length(x46_warn(mb_apply_exclusions(x46_l10, dispensings = x46_d10,
                                        person = x46_p10, codes = x46_codes,
                                        from = "1997-01-01", quiet = TRUE))))

## 46.9 An excluder that was never extracted (review excl-11) ----
x46_m11 <- cl_messages(mb_apply_exclusions(x46_l4[1, ], dispensings = x46_d4,
                                           codes = x46_codes))
ok("E01 with no ihd in the data says so, not just 'no matching onsets' (regression)",
   any(grepl("'ihd' is not in the data", x46_m11)))
ok("E01 with ihd not even in codes: a warning (regression)",
   any(grepl("not in `codes`", x46_warn(mb_apply_exclusions(
     x46_l4[1, ], dispensings = x46_d4,
     codes = x46_codes[x46_codes$condition != "ihd", ], quiet = TRUE)))))

## 46.10 Extractors (review extract-02 to extract-07) ----
x46_dl <- suppressMessages(mb_codelist(CODES, conditions = "dyslipidemia"))
ok("from later than to stops the medication extract (regression)",
   grepl("later than", cl_error(mb_extract_medication(
     data.frame(pnr = "a", atc = "C10AA01", eksd = as.Date("2015-01-01")),
     codes = x46_dl, from = "2018-01-01", to = "2010-01-01",
     prefilter_col = NULL, verbose = FALSE))))
ok("from later than to stops the diagnosis extract (regression)",
   grepl("later than", cl_error(mb_extract_diagnosis(
     data.frame(pnr = "a", C_DIAG = "DE780", D_INDDTO = as.Date("2015-01-01")),
     codes = x46_dl, from = "2018-01-01", to = "2010-01-01", verbose = FALSE))))

x46_dt <- data.table::data.table(pnr = c("p1", "p1"), atc = "C10AA01",
                                 eksd = as.Date(c("2015-01-01", "2015-03-01")))
x46_seq <- mb_extract_medication(x46_dt, codes = x46_dl, from = "1997-01-01",
                                 prefilter_col = NULL, verbose = FALSE)
ok("data.table LMDB: sequential medication extract finds the person (regression)",
   identical(attr(x46_seq, "summary")$status, "done") &&
     nrow(x46_seq$dyslipidemia) == 1)
x46_dxs <- mb_extract_diagnosis(
  data.table::data.table(pnr = "p1", C_DIAG = "DE780",
                         D_INDDTO = as.Date("2012-01-01")),
  codes = x46_dl, verbose = FALSE)
ok("data.table LPR: sequential diagnosis extract finds the person (regression)",
   identical(attr(x46_dxs, "summary")$status, "done") &&
     nrow(x46_dxs$dyslipidemia) == 1)

x46_dx_dir <- cl_dir("x46_dx")
x46_rx_dir <- cl_dir("x46_rx")
invisible(mb_extract_diagnosis(
  data.frame(pnr = c("a", "b"), C_DIAG = "DE780",
             D_INDDTO = as.Date(c("2010-01-01", "2011-01-01"))),
  codes = x46_dl, outdir = x46_dx_dir, verbose = FALSE))
invisible(mb_extract_medication_batch(
  data.frame(pnr = "c", atc = "C10AA01",
             eksd = as.Date(c("2010-01-01", "2010-03-01"))),
  codes = x46_dl, outdir = x46_rx_dir, from = "1997-01-01", verbose = FALSE))
ok("mb_merge_all with the same folder twice is an error (regression)",
   grepl("same folder", cl_error(mb_merge_all(x46_dx_dir, x46_dx_dir,
                                              codes = x46_dl,
                                              verbose = FALSE))))
ok("mb_merge_all with swapped folders is an error (regression)",
   grepl("swapped", cl_error(mb_merge_all(x46_rx_dir, x46_dx_dir,
                                          codes = x46_dl, verbose = FALSE))))
ok("mb_merge_all with the folders the right way round still works",
   nrow(mb_merge_all(x46_dx_dir, x46_rx_dir, codes = x46_dl,
                     verbose = FALSE)) == 3)

x46_cohort <- merge(
  data.frame(pnr = c("a", "b"), condition = "stroke",
             index_date = as.Date("2015-01-01"), stringsAsFactors = FALSE),
  mb_to_wide(data.frame(pnr = c("a", "b"), condition = c("diabetes", "ihd"),
                        onset_date = as.Date(c("2010-01-01", "2011-01-01")),
                        stringsAsFactors = FALSE)),
  by = "pnr")
ok("a wide cohort with a text `condition` column is counted, not refused (regression)",
   identical(mb_count_conditions(x46_cohort, as_of = "index_date",
                                 verbose = FALSE)$n_conditions, c(1, 1)))

x46_cc <- suppressMessages(mb_check_codes(
  data.frame(C_DIAG = c("de119", "DE11.9", "DE119 ", "DE109")),
  codes = suppressMessages(mb_codelist(CODES, conditions = "diabetes")),
  code_col = "C_DIAG", vocab = "ICD10"))
ok("mb_check_codes counts codes as stored: lower-case de119 not counted (regression)",
   x46_cc$n_records[x46_cc$code == "E11"] == 2)

ok("mb_lookup says a letter-digit-digit code was read as ICD-10 (regression)",
   any(grepl("Read as ICD-10", cl_messages(mb_lookup("C09", codes = x46_codes)))))

if (requireNamespace("DBI", quietly = TRUE) &&
    requireNamespace("duckdb", quietly = TRUE) &&
    requireNamespace("dbplyr", quietly = TRUE)) {
  # A failed as.Date() on DuckDB leaves every date NA. Before the fix the
  # extract finished as "done" with 0 persons.
  x46_con <- DBI::dbConnect(duckdb::duckdb())
  DBI::dbWriteTable(x46_con, "x46_na", data.frame(
    pnr = c("a", "a"), atc = "C10AA01", eksd = as.Date(c(NA, NA))))
  ok("lazy date column missing on every row stops the extract (regression)",
     grepl("Every value of column 'eksd' is missing", cl_error(
       mb_extract_medication_batch(dplyr::tbl(x46_con, "x46_na"),
                                   codes = x46_dl, from = "1997-01-01",
                                   verbose = FALSE))))
  DBI::dbWriteTable(x46_con, "x46_empty", data.frame(
    pnr = character(0), atc = character(0), eksd = as.Date(character(0))))
  ok("an empty lazy table is not mistaken for a failed conversion",
     identical(attr(mb_extract_medication_batch(
       dplyr::tbl(x46_con, "x46_empty"), codes = x46_dl, from = "1997-01-01",
       verbose = FALSE), "summary")$status, "done"))
  DBI::dbDisconnect(x46_con, shutdown = TRUE)
} else {
  skip("DBI/duckdb/dbplyr not installed - lazy all-NA date check skipped")
}

# 47. Third review of 2026-10-18 (inputs, counting, dates, code lists) ----

cat("\n=== 47. third review of 2026-10-18 ===\n")

## 47.1 data.table long and wide tables (review code-01) ----
# On a data.table, long[long$condition == condition, ] reads `condition` as
# the COLUMN, so every person got every condition, dated by their first row.
x47_long <- data.frame(
  pnr = c("a", "a", "b", "c"),
  condition = c("diabetes", "ihd", "ihd", "copd"),
  onset_date = as.Date(c("2010-01-01", "2018-01-01", "2012-01-01",
                         "2014-05-05")),
  stringsAsFactors = FALSE)
x47_wide <- mb_to_wide(x47_long)
ok("mb_to_wide on a data.table equals mb_to_wide on a data frame (regression)",
   identical(mb_to_wide(data.table::as.data.table(x47_long)), x47_wide))
x47_cnt_dt <- mb_count_conditions(data.table::as.data.table(x47_wide),
                                  verbose = FALSE)
ok("mb_count_conditions on a data.table counts as on a data frame (regression)",
   identical(x47_cnt_dt$n_conditions,
             mb_count_conditions(x47_wide, verbose = FALSE)$n_conditions) &&
     inherits(x47_cnt_dt, "data.table"))
x47_chain <- mb_count_conditions(mb_to_wide(mb_apply_exclusions(
  data.table::as.data.table(x47_long), quiet = TRUE)), verbose = FALSE)
ok("data.table through exclusions -> wide -> count: 2, 1, 1 (regression)",
   identical(x47_chain$n_conditions, c(2, 1, 1)))

## 47.2 A data.table code list (review code-02) ----
x47_codes <- suppressMessages(mb_codelist(
  CODES, conditions = c("diabetes", "epilepsy", "hypertension", "ihd")))
x47_codes_dt <- data.table::as.data.table(x47_codes)
ok("mb_condition_logic on a data.table: diabetes OR, epilepsy AND (regression)",
   identical(mb_condition_logic(x47_codes_dt, "diabetes"), "OR") &&
     identical(mb_condition_logic(x47_codes_dt, "epilepsy"), "AND"))

# diabetes: a by diagnosis only, c by medication only (OR). epilepsy: b has
# both halves, d medication only (AND, so only b counts).
x47_dx <- cl_dir("x47_dx")
x47_rx <- cl_dir("x47_rx")
invisible(mb_extract_diagnosis(
  data.frame(pnr = c("a", "b"), C_DIAG = c("DE110", "DG409"),
             D_INDDTO = as.Date("2010-05-01")),
  codes = x47_codes, conditions = c("diabetes", "epilepsy"),
  outdir = x47_dx, verbose = FALSE))
invisible(mb_extract_medication_batch(
  data.frame(pnr = rep(c("c", "b", "d"), each = 2),
             atc = rep(c("A10BA02", "N03AF01", "N03AF01"), each = 2),
             eksd = as.Date(rep(c("2011-01-10", "2011-04-02"), 3))),
  codes = x47_codes, conditions = c("diabetes", "epilepsy"),
  outdir = x47_rx, from = "1997-01-01", verbose = FALSE))
x47_ref <- mb_merge_all(x47_dx, x47_rx, codes = x47_codes, verbose = FALSE)
ok("merge reference: diabetes OR (a, c), epilepsy AND (b only)",
   setequal(x47_ref$pnr[x47_ref$condition == "diabetes"], c("a", "c")) &&
     identical(x47_ref$pnr[x47_ref$condition == "epilepsy"], "b"))
ok("mb_merge_all with a data.table code list = with a data frame (regression)",
   identical(mb_merge_all(x47_dx, x47_rx, codes = x47_codes_dt,
                          verbose = FALSE), x47_ref))

# Hypertension (an OR condition) by diagnosis 2012 and medication 2009, IHD
# from 2008: E10 removes the medication route and the diagnosis route stays.
x47_disp <- data.frame(pnr = "p", atc = "C09AA01",
                       eksd = as.Date(c("2009-01-01", "2009-03-01")))
x47_long2 <- data.frame(
  pnr = "p", condition = c("hypertension", "ihd"),
  source = c("both", "diagnosis"),
  onset_date = as.Date(c("2009-03-01", "2008-01-01")),
  icd_date = as.Date(c("2012-01-01", "2008-01-01")),
  rx_date = as.Date(c("2009-03-01", NA)), n_icd = 1L, n_rx = c(2L, NA),
  stringsAsFactors = FALSE)
x47_ex <- function(codes) mb_apply_exclusions(
  x47_long2, dispensings = x47_disp, codes = codes, from = "1997-01-01",
  quiet = TRUE)
x47_ex_df <- x47_ex(x47_codes)
ok("exclusion reference: hypertension kept by its diagnosis route",
   identical(x47_ex_df$source[x47_ex_df$condition == "hypertension"],
             "diagnosis"))
ok("exclusions with a data.table code list = with a data frame (regression)",
   isTRUE(all.equal(x47_ex(x47_codes_dt), x47_ex_df)))

## 47.3 codes = a folder path (review code-03) ----
x47_w <- cl_warnings(x47_path <- mb_merge_all(x47_dx, x47_rx, codes = CODES,
                                              verbose = FALSE))
ok("mb_merge_all with codes = a folder keeps epilepsy AND, no OR fallback (regression)",
   identical(x47_path, x47_ref) && !any(grepl("Merged with OR", x47_w)))
ok("mb_apply_exclusions with codes = a folder runs as with a data frame (regression)",
   isTRUE(all.equal(x47_ex(CODES), x47_ex_df)))

## 47.4 0/1, TRUE/FALSE and count columns (review code-04) ----
# as.Date(0) is 1970-01-01, not NA, so every 0 used to count as a condition.
x47_ind <- data.frame(pnr = c("a", "b", "c"), diabetes = c(1L, 0L, 0L),
                      ihd = c(0L, 0L, 1L))
x47_n <- function(x, ...) mb_count_conditions(
  x, conditions = c("diabetes", "ihd"), verbose = FALSE, ...)$n_conditions
ok("0/1 columns: a 0 is not a condition (regression)",
   identical(x47_n(x47_ind), c(1, 0, 1)))
ok("TRUE/FALSE columns count the TRUEs (regression)",
   identical(x47_n(data.frame(pnr = c("a", "b", "c"),
                              diabetes = c(TRUE, FALSE, NA),
                              ihd = c(FALSE, FALSE, TRUE))), c(1, 0, 1)))
ok("count columns from value = 'n_records': NA and 0 are absent",
   identical(x47_n(data.frame(pnr = c("a", "b", "c"),
                              diabetes = c(3L, NA, 0L),
                              ihd = c(NA, NA, 2L))), c(1, 0, 1)))
x47_rt <- mb_count_conditions(x47_wide, as_of = "2015-01-01",
                              indicators = TRUE, verbose = FALSE)
ok("recounting the indicators = TRUE output gives the same counts (regression)",
   identical(mb_count_conditions(x47_rt[, c("pnr", "copd", "diabetes", "ihd")],
                                 conditions = c("copd", "diabetes", "ihd"),
                                 verbose = FALSE)$n_conditions,
             x47_rt$n_conditions))
ok("0/1 columns with as_of are an error: they hold no date",
   grepl("needs onset dates", cl_error(x47_n(x47_ind, as_of = "2015-01-01"))))
ok("a text condition column is an error naming it",
   grepl("Cannot count these columns: diabetes", cl_error(
     mb_count_conditions(data.frame(pnr = "a", diabetes = "yes"),
                         conditions = "diabetes", verbose = FALSE))))
ok("the no-date-columns error explains how 0/1 columns are counted",
   grepl("0, FALSE and NA do not", cl_error(mb_count_conditions(x47_ind))))

## 47.5 as_of: numbers, misspelt columns, date-times (review code-05) ----
ok("as_of = 2015 is an error, not 1975 (regression)",
   grepl("holds numbers", cl_error(mb_count_conditions(
     x47_wide, as_of = 2015, verbose = FALSE))))
ok("a misspelt as_of column is named as such (regression)",
   grepl("neither a column", cl_error(mb_count_conditions(
     cbind(x47_wide, index_date = as.Date("2015-01-01")),
     as_of = "index_dat", verbose = FALSE))))
x47_tz <- data.frame(pnr = c("a", "b"),
                     diabetes = as.Date(c("2010-01-01", NA)),
                     ihd = as.Date(c("2011-01-01", "2011-01-01")))
x47_tz$idx <- as.POSIXct("2011-01-01 00:30", tz = "Europe/Copenhagen")
ok("a date-time as_of column is read in its own zone, not UTC (regression)",
   identical(mb_count_conditions(x47_tz, as_of = "idx", include_same_day = TRUE,
                                 verbose = FALSE)$n_conditions, c(2, 1)))
x47_h03 <- data.frame(pnr = "a", condition = c("dyslipidemia", "ihd"),
                      onset_date = as.Date(c("2005-01-01", "2009-01-01")),
                      stringsAsFactors = FALSE)
ok("mb_apply_exclusions refuses as_of = 2015 (regression)",
   grepl("not the number", cl_error(mb_apply_exclusions(
     x47_h03, status = "prior2016", as_of = 2015, quiet = TRUE))))
ok("mb_apply_exclusions reads a date-time as_of in its own zone: H03 fires (regression)",
   !"dyslipidemia" %in% mb_apply_exclusions(
     x47_h03, status = "prior2016",
     as_of = as.POSIXct("2009-01-01 00:30", tz = "Europe/Copenhagen"),
     quiet = TRUE)$condition)

## 47.6 Text dates in the registers (review code-07) ----
# '01/02/2010' was read as the year 1 and the run finished "done", 0 persons.
x47_dm <- suppressMessages(mb_codelist(CODES, conditions = "diabetes"))
x47_rx_txt <- function(dates) data.frame(pnr = "a", atc = "A10BA02",
                                         eksd = dates,
                                         stringsAsFactors = FALSE)
x47_day_first <- x47_rx_txt(c("01/02/2010", "15/03/2010"))
ok("day-first text dates stop the sequential medication extract (regression)",
   grepl("not a date written YYYY-MM-DD", cl_error(mb_extract_medication(
     x47_day_first, codes = x47_dm, from = "1997-01-01",
     prefilter_col = NULL, verbose = FALSE))))
ok("day-first text dates stop the batch medication extract (regression)",
   grepl("not a date written YYYY-MM-DD", cl_error(mb_extract_medication_batch(
     x47_day_first, codes = x47_dm, from = "1997-01-01", verbose = FALSE))))
ok("compact 20100101 text dates stop with the same message (regression)",
   grepl("not a date written YYYY-MM-DD", cl_error(mb_extract_medication(
     x47_rx_txt(c("20100101", "20100301")), codes = x47_dm,
     from = "1997-01-01", prefilter_col = NULL, verbose = FALSE))))
ok("day-first text dates stop the diagnosis extract (regression)",
   grepl("not a date written YYYY-MM-DD", cl_error(mb_extract_diagnosis(
     data.frame(pnr = "a", C_DIAG = "DE110", D_INDDTO = "01/02/2010"),
     codes = x47_dm, verbose = FALSE))))
x47_iso <- x47_rx_txt(c("2010-02-01", "2010-03-15"))
ok("ISO text dates work in both medication paths (batch used to fail)",
   identical(attr(mb_extract_medication(
     x47_iso, codes = x47_dm, from = "1997-01-01", prefilter_col = NULL,
     verbose = FALSE), "summary")$n_persons, 1L) &&
     identical(attr(mb_extract_medication_batch(
       x47_iso, codes = x47_dm, from = "1997-01-01", verbose = FALSE),
       "summary")$n_persons, 1L))

## 47.7 Same-day tie with dedupe_same_day = FALSE (review code-09) ----
x47_tie <- data.frame(pnr = "a", atc = c("A10C", "A10B", "A10A"),
                      eksd = as.Date("2011-01-01"))
x47_tie_codes <- data.frame(condition = "x", vocab_id = "ATC", code = "A10",
                            min_prescriptions = 2, window_days = 365)
x47_tie_seq <- suppressMessages(mb_extract_medication(
  x47_tie, codes = x47_tie_codes, dedupe_same_day = FALSE,
  from = "1997-01-01", prefilter_col = NULL, verbose = FALSE))$x
x47_tie_bat <- suppressMessages(mb_extract_medication_batch(
  x47_tie, codes = x47_tie_codes, dedupe_same_day = FALSE,
  from = "1997-01-01", verbose = FALSE))$x
ok("same-day tie: sequential and batch report the same onset_code (regression)",
   identical(x47_tie_seq$onset_code, x47_tie_bat$onset_code) &&
     identical(x47_tie_seq$onset_code, "A10B"))
ok("same-day tie: the input order does not change onset_code (regression)",
   identical(suppressMessages(mb_extract_medication(
     x47_tie[3:1, ], codes = x47_tie_codes, dedupe_same_day = FALSE,
     from = "1997-01-01", prefilter_col = NULL, verbose = FALSE))$x$onset_code,
     "A10B"))

## 47.8 A copied folder without the groups table (review code-06) ----
x47_copy <- cl_dir("x47_copy")
invisible(file.copy(list.files(CODES, full.names = TRUE), x47_copy))
ok("a copied folder without condition_groups.csv warns about group + subgroups (regression)",
   any(grepl("diabetes with diabetes_type1, diabetes_type2",
             cl_warnings(mb_codelist(x47_copy)))))
invisible(file.copy(file.path(dirname(CODES), "condition_groups.csv"),
                    x47_copy))
ok("... and is silent once the groups table is copied in",
   !any(grepl("no condition_groups.csv", cl_warnings(mb_codelist(x47_copy)))))

## 47.9 A semicolon-separated CSV (review code-08) ----
x47_semi <- cl_dir("x47_semi")
utils::write.table(data.frame(condition = "x", vocab_id = "ATC", code = "A10"),
                   file.path(x47_semi, "x.csv"), sep = ";", row.names = FALSE,
                   quote = FALSE)
ok("a semicolon-separated code list says so (regression)",
   grepl("semicolon-separated", cl_error(mb_codelist(x47_semi))))

## 47.10 Validation (review code-10) ----
x47_val <- function(code, exclude = FALSE, vocab = "ATC") {
  mb_codelist(data.frame(
    condition = "x", vocab_id = vocab, code = code, exclude = exclude,
    min_prescriptions = 2, window_days = 365, stringsAsFactors = FALSE))
}
ok("a broader exclude covering every include is an error (regression)",
   grepl("can never", cl_error(x47_val(c("C09AA", "C09"), c(FALSE, TRUE)))))
ok("the same code as include and exclude is an error (regression)",
   grepl("can never", cl_error(x47_val(c("C09", "C09"), c(FALSE, TRUE)))))
ok("a narrower exclude next to its include is still fine",
   identical(cl_error(x47_val(c("C09", "C09AA"), c(FALSE, TRUE))), ""))
ok("DE10 and E10 are reported as one code written two ways (regression)",
   any(grepl("written two ways",
             cl_warnings(x47_val(c("DE10", "E10"), vocab = "ICD10")))))
ok("an ICD-10 code does not 'cover' an ATC code (regression)",
   !any(grepl("already covers", cl_warnings(
     x47_val(c("A1", "A10"), vocab = c("ICD10", "ATC"))))))

## 47.11 mb_compare() normalises before comparing (review code-11) ----
ok("mb_compare: blank logic vs OR is no change (regression)",
   nrow(mb_compare(data.frame(condition = "x", vocab_id = "ICD10", code = "E10"),
                   data.frame(condition = "x", vocab_id = "ICD10", code = "E10",
                              logic = "OR"), verbose = FALSE)) == 0)
ok("mb_compare: DE10 vs E10 is no change (regression)",
   nrow(mb_compare(data.frame(condition = "x", vocab_id = "ICD10", code = "DE10"),
                   data.frame(condition = "x", vocab_id = "ICD10", code = "E10"),
                   verbose = FALSE)) == 0)
ok("mb_compare: a real logic change is still reported",
   nrow(mb_compare(data.frame(condition = "x", vocab_id = "ICD10", code = "E10"),
                   data.frame(condition = "x", vocab_id = "ICD10", code = "E10",
                              logic = "AND"), verbose = FALSE)) == 1)

## 47.12 Messages that say what happened (review code-12) ----
ok("mb_to_wide(NULL) says nobody met any condition (regression)",
   grepl("nobody met any condition", cl_error(mb_to_wide(NULL))))
ok("mb_count_conditions(NULL) says nobody met any condition (regression)",
   grepl("nobody met any condition", cl_error(mb_count_conditions(NULL))))
ok("a missing id column names the half and id_col (regression)",
   grepl("diagnosis half.*id_col", cl_error(mb_merge_conditions(
     data.frame(id = "a", condition = "x", onset_date = Sys.Date()), NULL))))
ok("mb_apply_exclusions: a missing id column points to id_col (regression)",
   grepl("id_col", cl_error(mb_apply_exclusions(
     data.frame(id = "a", condition = "x", onset_date = Sys.Date())))))
ok("asking the medication extract for cancer says it has no ATC rows (regression)",
   grepl("No ATC rows for: cancer.*mb_extract_diagnosis", cl_error(
     mb_extract_medication(x47_iso, codes = mb_codelist(CODES),
                           conditions = "cancer", from = "1997-01-01",
                           prefilter_col = NULL, verbose = FALSE))))
ok("mb_check_codes: an unknown key is called unknown, not a vocab problem (regression)",
   grepl("Not in the code list: diabetis", cl_error(mb_check_codes(
     data.frame(atc = "A10BA02"), codes = x47_dm, conditions = "diabetis"))))
ok("numeric pnr with text ids stops once, before the loop (regression)",
   grepl("cannot be matched", cl_error(mb_extract_medication(
     data.frame(pnr = 1:2, atc = "A10BA02",
                eksd = as.Date(c("2010-01-01", "2010-02-01"))),
     codes = x47_dm, ids = "1", from = "1997-01-01", prefilter_col = NULL,
     verbose = FALSE))))
ok("empty ids stops instead of reporting 0 persons (regression)",
   grepl("`ids` is empty", cl_error(mb_extract_diagnosis(
     data.frame(pnr = "a", C_DIAG = "DE110", D_INDDTO = as.Date("2010-01-01")),
     codes = x47_dm, ids = character(0), verbose = FALSE))))

## 47.13 Shipped code-list data (review data-01, 03, 05, 12, 13) ----
x47_raw <- mb_codelist_raw(CODES)
x47_row <- function(cond, code) x47_raw[x47_raw$condition == cond &
                                          x47_raw$code == code, ]
ok("cancer has no unused ICD-10 categories (C27 C28 C29 C35 C36 C42 C59 C87 C89)",
   !any(c("C27", "C28", "C29", "C35", "C36", "C42", "C59", "C87", "C89") %in%
          x47_raw$code[x47_raw$condition == "cancer"]))
ok("drug routes Prior's final r_ variables leave out are not sourced Prior2016",
   !any(grepl("Prior2016", c(x47_row("gout", "M04AA")$source,
                             x47_row("vision", "S01E")$source,
                             x47_raw$source[x47_raw$condition == "alcohol" &
                                              grepl("^N07BB", x47_raw$code)]))))
ok("pulmonary notes no longer say R03-only matches Anders Prior's ruling",
   all(grepl("departs from Anders Prior",
             x47_raw$note[x47_raw$condition == "pulmonary"])))
ok("no shipped note points to review items (R1-R9) or to a nonexistent alias",
   !any(grepl("R[0-9]\\)|, R[0-9]$|eating_disorder", x47_raw$note)))


# 48. Research-draft exclusion rules (2026-10-18) ----
#
# The proposals of the exclusion research draft that the package's data can
# support, added as rules E18, E19, H04-H06 and P05-P11 when Sara asked for
# "all relevant exclusion rules" (DECISIONS 5.18-5.20). Each rule gets a
# check that it acts, and one that it leaves alone what it should. The new
# action drop_dx_codes (age on the diagnosis date) gets its own checks of
# the reproduce guard, AND logic and the from/to window. Data is synthetic.
# x32_row() comes from section 32, cl_* from section 34.

cat("\n=== 48. research-draft exclusion rules ===\n")

x48_rules <- mb_exclusion_rules()
x48_pick <- function(ids) x48_rules[x48_rules$rule_id %in% ids, ]
x48_sub <- suppressMessages(mb_codelist(CODES, subgroups = c("asthma", "copd")))
x48_dx <- function(pnr, code, date) {
  data.frame(pnr = pnr, C_DIAG = code, D_INDDTO = as.Date(date),
             stringsAsFactors = FALSE)
}
x48_disp <- function(pnr, atc, eksd) {
  data.frame(pnr = pnr, atc = atc, eksd = as.Date(eksd),
             stringsAsFactors = FALSE)
}
x48_born <- function(pnr, birthdate, sex = 1L) {
  data.frame(pnr = pnr, sex = sex, birthdate = as.Date(birthdate),
             stringsAsFactors = FALSE)
}
x48_get <- function(out, pnr, condition, col = "onset_date") {
  out[[col]][out$pnr == pnr & out$condition == condition]
}

## 48.1 The rule table ----
# H05, P08 and P09 were rejected on 2026-12-17 (DECISIONS 6.27, section 51).
x48_expect <- c(E18 = "option", E19 = "option", H04 = "sensitivity",
                H05 = "rejected", H06 = "option", P05 = "option",
                P06 = "default", P07 = "default", P08 = "rejected",
                P09 = "rejected", P10 = "sensitivity", P11 = "sensitivity")
ok("the twelve new rules carry the status decided for them",
   identical(x48_rules$status[match(names(x48_expect), x48_rules$rule_id)],
             unname(x48_expect)))
x48_new_default <- x48_rules[x48_rules$rule_id %in% names(x48_expect) &
                               x48_rules$status == "default", ]
ok("the new default rules act only on the opt-in copd and asthma subgroups",
   all(x48_new_default$target %in% c("copd", "asthma")))
ok("person_rule grammar: sex == male, age alone, and both joined by AND",
   identical(mb_exclusion_parse_person_rule("sex == male")$sex, "male") &&
     identical(mb_exclusion_parse_person_rule("age_at_diagnosis < 30")$age_event,
               "diagnosis") &&
     identical(mb_exclusion_parse_person_rule(
       "sex == female AND age_at_dispensing < 40")$age_below, 40L) &&
     is.null(mb_exclusion_parse_person_rule("sex == female AND sex == male")) &&
     is.null(mb_exclusion_parse_person_rule("pregnant")))
x48_bad <- x48_pick("P06")
x48_bad$action <- "drop_rx_codes"
ok("an age on the diagnosis date on a drug rule is a validation error",
   grepl("age_at_diagnosis.*drop_dx_codes",
         cl_error(mb_exclusion_validate_rules(x48_bad))))
x48_bad2 <- x48_pick("P07")
x48_bad2$action <- "drop_dx_codes"
ok("drop_dx_codes with an age on the dispensing date is a validation error",
   grepl("drop_dx_codes", cl_error(mb_exclusion_validate_rules(x48_bad2))))

## 48.2 E18: allopurinol shortly after a haematological cancer (option) ----
# g1 starts allopurinol 10 days after acute leukaemia (DC910): both fills
# fall in the 90-day window and are ignored. g2 starts it a year later: gout.
x48_e18_long <- rbind(x32_row("g1", "gout", rx = "2010-02-11"),
                      x32_row("g2", "gout", rx = "2011-02-01"))
x48_e18_disp <- rbind(
  x48_disp("g1", "M04AA01", c("2010-01-11", "2010-02-11")),
  x48_disp("g2", "M04AA01", c("2011-01-01", "2011-02-01")))
x48_e18_eo <- data.frame(pnr = c("g1", "g2"), code_or_condition = "DC910",
                         onset_date = as.Date("2010-01-01"))
x48_e18 <- function(status) {
  mb_apply_exclusions(x48_e18_long, dispensings = x48_e18_disp,
                      excluder_onsets = x48_e18_eo, status = status,
                      codes = codes, quiet = TRUE)
}
ok("E18 is off by default",
   all(c("g1", "g2") %in% x48_e18("default")$pnr))
ok("E18: allopurinol within 90 days of leukaemia does not make gout",
   !"g1" %in% x48_e18("option")$pnr)
ok("E18: allopurinol a year after leukaemia still does",
   identical(x48_get(x48_e18("option"), "g2", "gout"), as.Date("2011-02-01")))

## 48.3 E19: methylphenidate after narcolepsy (option) ----
x48_e19_long <- rbind(x32_row("n1", "adhd", rx = "2012-02-01"),
                      x32_row("n2", "adhd", rx = "2012-02-01"))
x48_e19_disp <- rbind(
  x48_disp("n1", "N06BA04", c("2012-01-01", "2012-02-01")),
  x48_disp("n2", "N06BA09", c("2012-01-01", "2012-02-01")))
x48_e19 <- mb_apply_exclusions(
  x48_e19_long, dispensings = x48_e19_disp, status = "option",
  excluder_onsets = data.frame(pnr = c("n1", "n2"), code_or_condition = "DG474",
                               onset_date = as.Date("2011-06-01")),
  codes = codes, quiet = TRUE)
ok("E19: methylphenidate after narcolepsy does not make ADHD",
   !"n1" %in% x48_e19$pnr)
ok("E19: atomoxetine after narcolepsy still does",
   "n2" %in% x48_e19$pnr)

## 48.4 P05: endometriosis in men (option) ----
x48_p05_long <- rbind(x32_row("m", "endometriosis", icd = "2010-01-01"),
                      x32_row("f", "endometriosis", icd = "2010-01-01"),
                      x32_row("u", "endometriosis", icd = "2010-01-01"))
x48_p05_person <- data.frame(pnr = c("m", "f", "u"), sex = c(1L, 2L, NA))
x48_p05 <- mb_apply_exclusions(x48_p05_long, person = x48_p05_person,
                               status = "option", codes = codes, quiet = TRUE)
ok("P05: endometriosis removed in a man (KOEN 1)",
   !"m" %in% x48_p05$pnr)
ok("P05: kept in a woman, and when sex is missing (never read as male)",
   all(c("f", "u") %in% x48_p05$pnr))
ok("P05 is off by default",
   nrow(mb_apply_exclusions(x48_p05_long, person = x48_p05_person,
                            codes = codes, quiet = TRUE)) == 3)

## 48.5 H04: neuropathy after diabetes (sensitivity) ----
x48_h04_long <- rbind(x32_row("d1", "diabetes", icd = "2008-01-01"),
                      x32_row("d1", "neuropathy", icd = "2012-01-01"),
                      x32_row("d2", "diabetes_type2", icd = "2008-01-01"),
                      x32_row("d2", "neuropathy", icd = "2012-01-01"),
                      x32_row("d3", "neuropathy", icd = "2005-01-01"),
                      x32_row("d3", "diabetes", icd = "2008-01-01"))
x48_h04 <- mb_apply_exclusions(x48_h04_long, status = "sensitivity",
                               codes = codes, quiet = TRUE)
ok("H04: neuropathy after diabetes is removed (group or type 2 subgroup)",
   !any(c("d1", "d2") %in% x48_h04$pnr[x48_h04$condition == "neuropathy"]))
ok("H04: neuropathy that came before diabetes is kept",
   "d3" %in% x48_h04$pnr[x48_h04$condition == "neuropathy"])

## 48.6 H05: mood_anxiety after bipolar (option) ----
x48_h05_long <- rbind(x32_row("b1", "bipolar", icd = "2010-01-01"),
                      x32_row("b1", "mood_anxiety", icd = "2011-01-01"),
                      x32_row("b2", "mood_anxiety", icd = "2009-01-01"),
                      x32_row("b2", "bipolar", icd = "2010-01-01"))
# Rejected on 2026-12-17: status = "option" no longer selects it, so both
# keep mood_anxiety. The rule itself still works when a table selects it.
x48_h05 <- mb_apply_exclusions(x48_h05_long, status = "option",
                               codes = codes, quiet = TRUE)
ok("H05 (rejected): option no longer removes mood_anxiety after bipolar",
   all(c("b1", "b2") %in% x48_h05$pnr[x48_h05$condition == "mood_anxiety"]))
x48_h05_rule <- x48_rules[x48_rules$rule_id == "H05", ]
x48_h05_rule$status <- "option"
x48_h05b <- mb_apply_exclusions(x48_h05_long, rules = x48_h05_rule,
                                status = "option", codes = codes, quiet = TRUE)
ok("H05 as written: mood_anxiety after bipolar is removed; before it is kept",
   !"b1" %in% x48_h05b$pnr[x48_h05b$condition == "mood_anxiety"] &&
     "b2" %in% x48_h05b$pnr[x48_h05b$condition == "mood_anxiety"])

## 48.7 H06: anaemia after MDS (D46, option) ----
x48_h06_long <- rbind(x32_row("a1", "anemia", icd = "2012-01-01"),
                      x32_row("a2", "anemia", icd = "2009-01-01"))
x48_h06_eo <- data.frame(pnr = c("a1", "a2"), code_or_condition = "DD461",
                         onset_date = as.Date("2010-01-01"))
x48_h06 <- mb_apply_exclusions(x48_h06_long, excluder_onsets = x48_h06_eo,
                               status = "option", codes = codes, quiet = TRUE)
ok("H06: anaemia after D46 (LPR form DD461) is removed; before it, kept",
   !"a1" %in% x48_h06$pnr && "a2" %in% x48_h06$pnr)
x48_h06_msg <- cl_messages(mb_apply_exclusions(
  x48_h06_long, rules = x48_pick("H06"), status = "option", codes = codes))
ok("H06 without excluder_onsets is skipped with a message, nothing removed",
   any(grepl("H06.*excluder_onsets", x48_h06_msg)))

## 48.8 P06: COPD diagnoses before 30 (drop_dx_codes, default) ----
# All three born 1980-01-01, so the cut is 2010-01-01. c1 was first coded at
# 25 and again at 35: onset moves to the later record. c2 only at 25: the
# row goes. c3 first at 32: never touched. Codes in LPR form.
# copd is AND (R03 and a diagnosis): each row has both routes, and its
# onset is the later of the two, as mb_merge_all() writes it.
x48_and_row <- function(pnr, condition, icd, rx) {
  r <- x32_row(pnr, condition, icd = icd, rx = rx)
  r$onset_date <- max(r$icd_date, r$rx_date)
  r
}
x48_p06_long <- rbind(
  cbind(x48_and_row("c1", "copd", "2005-01-01", "2011-01-01"), n_icd = 2L),
  cbind(x48_and_row("c2", "copd", "2005-01-01", "2011-01-01"), n_icd = 1L),
  cbind(x48_and_row("c3", "copd", "2012-01-01", "2011-01-01"), n_icd = 1L))
x48_p06_dx <- rbind(x48_dx("c1", c("DJ449", "DJ441"),
                           c("2005-01-01", "2015-06-01")),
                    x48_dx("c2", "DJ449", "2005-01-01"),
                    x48_dx("c3", "DJ449", "2012-01-01"))
x48_p06_person <- x48_born(c("c1", "c2", "c3"), "1980-01-01")
x48_p06 <- mb_apply_exclusions(x48_p06_long, diagnoses = x48_p06_dx,
                               person = x48_p06_person, codes = x48_sub,
                               quiet = TRUE)
ok("P06: a COPD diagnosis at 25 is ignored; onset moves to the one at 35",
   identical(x48_get(x48_p06, "c1", "copd"), as.Date("2015-06-01")) &&
     identical(x48_get(x48_p06, "c1", "copd", "icd_date"),
               as.Date("2015-06-01")))
ok("P06: COPD coded only before 30 is removed (AND needs the diagnosis)",
   !"c2" %in% x48_p06$pnr)
ok("P06: a first COPD diagnosis at 32 is left as extracted",
   identical(x48_get(x48_p06, "c3", "copd"), as.Date("2012-01-01")))
x48_p06_msg <- cl_messages(mb_apply_exclusions(
  x48_p06_long, person = x48_p06_person, codes = x48_sub))
ok("P06 without diagnoses is skipped with a message; nothing changes",
   any(grepl("P06.*diagnoses not supplied", x48_p06_msg)))
x48_p06_w <- cl_warnings(x48_p06_m <- mb_apply_exclusions(
  x48_p06_long, diagnoses = x48_p06_dx[x48_p06_dx$pnr != "c2", ],
  person = x48_p06_person, codes = x48_sub, quiet = TRUE))
ok("P06: a person with none of her diagnoses supplied is unchanged, with a warning",
   identical(x48_get(x48_p06_m, "c2", "copd"), as.Date("2011-01-01")) &&
     any(grepl("diagnoses you supplied do not reproduce", x48_p06_w)))
x48_p06_w2 <- cl_warnings(x48_p06_m2 <- mb_apply_exclusions(
  x48_p06_long, diagnoses = x48_p06_dx[-2, ], person = x48_p06_person,
  codes = x48_sub, quiet = TRUE))
ok("P06: diagnoses fewer than n_icd leave the row unchanged, with a warning",
   identical(x48_get(x48_p06_m2, "c1", "copd"), as.Date("2011-01-01")) &&
     any(grepl("differs from n_icd", x48_p06_w2)))
ok("P06: a diagnosis after `to` is left out, so the row goes, not moves past to",
   !"c1" %in% mb_apply_exclusions(
     x48_p06_long[, setdiff(names(x48_p06_long), "n_icd")],
     diagnoses = x48_p06_dx, person = x48_p06_person, codes = x48_sub,
     to = "2014-12-31", quiet = TRUE)$pnr)

## 48.9 P07: COPD dispensings before 30 (default, no sex needed) ----
x48_p07_long <- rbind(x48_and_row("r1", "copd", "2012-01-01", "2009-02-01"))
x48_p07_disp <- x48_disp("r1", "R03BB07",
                         c("2009-01-01", "2009-02-01", "2011-01-01",
                           "2011-03-01"))
x48_p07 <- mb_apply_exclusions(
  x48_p07_long, dispensings = x48_p07_disp,
  person = data.frame(pnr = "r1", birthdate = as.Date("1980-01-01")),
  codes = x48_sub, quiet = TRUE)
ok("P07: COPD inhalers before 30 are ignored; the route starts at 31",
   identical(x48_get(x48_p07, "r1", "copd", "rx_date"), as.Date("2011-03-01")))

## 48.10 P08 and P09: asthma before 6 (rejected 2026-12-17, see 51) ----
# The rules still work when a table selects them; the default no longer
# does. k1 (born 2010) has asthma records only before her 6th birthday:
# gone. k2 also has a diagnosis at 8, which becomes the onset.
x48_p08_rules <- x48_rules[x48_rules$rule_id %in% c("P08", "P09"), ]
x48_p08_rules$status <- "default"
x48_p08_long <- rbind(x48_and_row("k1", "asthma", "2013-01-01", "2014-02-01"),
                      x48_and_row("k2", "asthma", "2013-01-01", "2017-02-01"))
x48_p08_dx <- rbind(x48_dx("k1", "DJ459", "2013-01-01"),
                    x48_dx("k2", c("DJ459", "DJ450"),
                           c("2013-01-01", "2018-05-01")))
x48_p08_disp <- rbind(x48_disp("k1", "R03DC03", c("2014-01-01", "2014-02-01")),
                      x48_disp("k2", "R03AC02", c("2017-01-01", "2017-02-01")))
x48_p08 <- mb_apply_exclusions(
  x48_p08_long, diagnoses = x48_p08_dx, dispensings = x48_p08_disp,
  person = x48_born(c("k1", "k2"), "2010-01-01", sex = 2L), codes = x48_sub,
  rules = x48_p08_rules, quiet = TRUE)
ok("P08/P09: a child with asthma records only before 6 is removed",
   !"k1" %in% x48_p08$pnr)
ok("P08: a child with a diagnosis at 8 keeps asthma, onset at 8",
   identical(x48_get(x48_p08, "k2", "asthma"), as.Date("2018-05-01")))

## 48.11 P10 and P11: dementia before 60, osteoporosis before 50 (sensitivity) ----
# e1 (born 1950) got a dementia diagnosis at 55 and anti-dementia drugs at
# 66: the diagnosis route goes, the drug route stays. o1 (born 1970) has an
# osteoporosis diagnosis at 45 only.
x48_p10_long <- rbind(x32_row("e1", "dementia", icd = "2005-01-01",
                              rx = "2016-02-01"),
                      x32_row("o1", "osteoporosis", icd = "2015-01-01"))
x48_p10_dx <- rbind(x48_dx("e1", "DF039", "2005-01-01"),
                    x48_dx("o1", "DM819", "2015-01-01"))
x48_p10_person <- x48_born(c("e1", "o1"), c("1950-01-01", "1970-01-01"))
x48_p10 <- function(status) {
  mb_apply_exclusions(x48_p10_long, diagnoses = x48_p10_dx,
                      person = x48_p10_person, status = status,
                      codes = codes, quiet = TRUE)
}
ok("P10 and P11 are off by default",
   nrow(x48_p10("default")) == 2)
ok("P10: a dementia diagnosis at 55 is ignored; the N06D route still counts",
   identical(x48_get(x48_p10("sensitivity"), "e1", "dementia"),
             as.Date("2016-02-01")) &&
     identical(x48_get(x48_p10("sensitivity"), "e1", "dementia", "source"),
               "medication"))
ok("P11: osteoporosis coded only at 45 is removed",
   !"o1" %in% x48_p10("sensitivity")$pnr)

## 48.12 drop_dx_codes respects AND logic ----
# epilepsy needs a diagnosis AND a drug. A home-made age rule that removes
# the only diagnosis must remove the row, not leave it on the drug alone.
x48_and <- x48_pick("P10")
x48_and[, c("rule_id", "target")] <- list("P99", "epilepsy")
x48_and_out <- mb_apply_exclusions(
  x32_row("ep", "epilepsy", icd = "2005-01-01", rx = "2006-01-01"),
  diagnoses = x48_dx("ep", "DG409", "2005-01-01"),
  person = x48_born("ep", "1950-01-01"), rules = x48_and,
  status = "sensitivity", codes = codes, quiet = TRUE)
ok("drop_dx_codes on an AND condition: losing the diagnosis removes the row",
   nrow(x48_and_out) == 0)

# 49. References and citation (publication items, 2026-10-18) ----
#
# A source key in a shipped CSV is only useful if a user can look it up.
# Before this section, JoC2016 (thyroid subgroups) expanded to "the full
# reference is still to be completed", Sundboll2016 (cited in E01) expanded
# nowhere, and the autism notes said "citation to be checked". The checks
# below keep every key expandable as new rows and rules are added.

cat("\n=== 49. references and citation ===\n")

# The vignette is the reference list users read. From a source tree it is
# SRC_ROOT/vignettes; under R CMD check, the copy in 00_pkg_src; an installed
# package keeps the .Rmd in doc/.
x49_rmd <- c(if (!is.na(SRC_ROOT)) file.path(SRC_ROOT, "vignettes", "regmorbidity.Rmd"),
             file.path("..", "00_pkg_src", "regmorbidity", "vignettes",
                       "regmorbidity.Rmd"),
             file.path(pkg_path, "doc", "regmorbidity.Rmd"))
x49_rmd <- c(x49_rmd[file.exists(x49_rmd)], NA_character_)[1]

# Every key in a code list's source column and in the rules' sources column.
# Keys are separated by "; " (vignette, "Citing the code lists").
x49_keys <- function(x) unique(trimws(unlist(strsplit(x, ";", fixed = TRUE))))
x49_cl_keys <- x49_keys(suppressMessages(mb_codelist(CODES))$source)
x49_all_lists <- unlist(lapply(
  list.files(CODES, pattern = "\\.csv$", full.names = TRUE),
  function(f) utils::read.csv(f, stringsAsFactors = FALSE)$source))
x49_keys_all <- unique(c(x49_cl_keys, x49_keys(x49_all_lists),
                         x49_keys(mb_exclusion_rules()$sources), "Sundboll2016"))
x49_keys_all <- x49_keys_all[nzchar(x49_keys_all)]

if (is.na(x49_rmd)) {
  skip("vignette source not found - reference-key checks skipped")
} else {
  x49_text <- paste(readLines(x49_rmd, warn = FALSE, encoding = "UTF-8"),
                    collapse = "\n")
  # A key counts as expanded when the reference list has an entry "- **KEY**:".
  x49_missing <- x49_keys_all[!vapply(
    x49_keys_all,
    function(k) grepl(paste0("- **", k, "**:"), x49_text, fixed = TRUE),
    logical(1))]
  if (length(x49_missing)) cat("     not expanded:", x49_missing, "\n")
  ok(paste0("every source key in the shipped CSVs has a reference entry (",
            length(x49_keys_all), " keys, regression)"),
     length(x49_keys_all) > 10 && !length(x49_missing))
  ok("no reference entry is left 'still to be completed' (regression)",
     !grepl("still to be completed", x49_text, fixed = TRUE))
  # esundhed.dk timed out (R CMD check --as-cran NOTE); the same file is
  # served from cdn.sundhedsdatastyrelsen.dk (DECISIONS 10.10).
  ok("the RUKS reference no longer points at esundhed.dk (regression)",
     !grepl("esundhed.dk", x49_text, fixed = TRUE))
}

# The thyroid key was named JoC2016, but the paper is from 2018, and it was
# also on E00 and E02, which the paper does not list (it gives E03 and E05).
x49_thy <- suppressMessages(mb_codelist(
  CODES, subgroups = c("hypothyroidism", "hyperthyroidism")))
x49_thy <- x49_thy[x49_thy$condition %in% c("hypothyroidism", "hyperthyroidism"), ]
ok("no shipped code list uses the old key JoC2016 (regression)",
   !any(grepl("JoC2016", x49_all_lists, fixed = TRUE)))
ok("Willadsen2018 is cited for exactly E03 and E05 (regression)",
   identical(sort(x49_thy$code[grepl("Willadsen2018", x49_thy$source)]),
             c("E03", "E05")))

x49_aut <- suppressMessages(mb_codelist(CODES, conditions = "autism"))
x49_aut <- x49_aut[x49_aut$code %in% c("F848", "F849"), ]
ok("autism F84.8/F84.9 cite iPSYCH2018 and no longer say 'to be checked' (regression)",
   nrow(x49_aut) == 2L && all(grepl("iPSYCH2018", x49_aut$source)) &&
     !any(grepl("to be checked", x49_aut$note, fixed = TRUE)))

# DESCRIPTION and CITATION, read from the copy under test (see section 45).
x49_desc <- read.dcf(file.path(pkg_path, "DESCRIPTION"),
                     fields = c("URL", "BugReports", "Version"))
ok("DESCRIPTION has URL and BugReports (regression)",
   !anyNA(x49_desc[1, c("URL", "BugReports")]) &&
     grepl("^https://github.com/", x49_desc[1, "BugReports"]))
# A source tree keeps CITATION in inst/; an installed package at its root.
x49_cit_file <- c(file.path(pkg_path, "CITATION"),
                  file.path(pkg_path, "inst", "CITATION"))
x49_cit_file <- c(x49_cit_file[file.exists(x49_cit_file)], NA_character_)[1]
x49_cit <- if (is.na(x49_cit_file)) NULL else tryCatch(
  utils::readCitationFile(x49_cit_file,
                          meta = as.list(read.dcf(file.path(pkg_path,
                                                            "DESCRIPTION"))[1, ])),
  error = function(e) e)
ok("CITATION exists and parses (regression)",
   inherits(x49_cit, "bibentry"))
ok("CITATION names both authors and the package version",
   inherits(x49_cit, "bibentry") &&
     identical(sort(unlist(lapply(x49_cit$author, function(p) p$family))),
               c("Schwartz", "Zhang")) &&
     grepl(x49_desc[1, "Version"], x49_cit$note, fixed = TRUE))

# 50. Decisions of 2026-11-21 (DECISIONS 6.24, 6.25) ----

## 50.1 Exclude rows: C10AC, C03DA05, laryngomalacia and stridor ----
x50_dx <- function(cond, codes_in) {
  lpr <- data.frame(pnr = paste0("p", seq_along(codes_in)), C_DIAG = codes_in,
                    D_INDDTO = as.Date("2010-01-01"), stringsAsFactors = FALSE)
  out <- mb_extract_diagnosis(lpr, codes = mb_codelist(CODES, conditions = cond),
                              verbose = FALSE)[[cond]]
  out$pnr
}
ok("congenital_other: DQ318H, DQ318G and DQ314 do not count; DQ318A and DQ310 do",
   identical(sort(x50_dx("congenital_other",
                         c("DQ318H", "DQ318G", "DQ314", "DQ318A", "DQ310"))),
             c("p4", "p5")))
ok("dementia: DG318 and DG318E count; DG318A-D (childhood disorders) do not",
   identical(sort(x50_dx("dementia",
                         c("DG318", "DG318E", "DG318A", "DG318B", "DG318C",
                           "DG318D", "DG310A"))),
             c("p1", "p2", "p7")))
x50_rx <- function(cond, atc) {
  lmdb <- data.frame(pnr = "p1", atc = atc,
                     eksd = as.Date(c("2010-01-01", "2010-02-01")),
                     stringsAsFactors = FALSE)
  out <- suppressMessages(mb_extract_medication(
    lmdb, codes = mb_codelist(CODES, conditions = cond),
    from = as.Date("1997-01-01"), verbose = FALSE))[[cond]]
  nrow(out)
}
ok("dyslipidemia: two bile acid sequestrant dispensings (C10AC01) do not count",
   x50_rx("dyslipidemia", "C10AC01") == 0L &&
     x50_rx("dyslipidemia", "C10AA01") == 1L)
ok("hypertension: two finerenone dispensings (C03DA05) do not count",
   x50_rx("hypertension", "C03DA05") == 0L &&
     x50_rx("hypertension", "C03DA01") == 1L)

## 50.2 E03 excluders: no Raynaud's, only limb-artery embolism ----
ok("E03 does not fire after I73.0 (Raynaud's syndrome)",
   nrow(x32_e03("DI730")) == 1L)
ok("E03 fires after I73.9 (peripheral vascular disease, unspecified)",
   nrow(x32_e03("DI739")) == 0L)
ok("E03 does not fire after I74.0 (embolism of the abdominal aorta)",
   nrow(x32_e03("DI740")) == 1L)
ok("E03 fires after I74.3 (embolism of the lower limb arteries)",
   nrow(x32_e03("DI743")) == 0L)

## 50.3 H01 acts on the asthma and copd subgroups ----
x50_h01 <- mb_apply_exclusions(
  rbind(x32_row("c", "asthma", icd = "2015-01-01", rx = "2015-03-01"),
        x32_row("c", "copd", icd = "2016-01-01", rx = "2016-03-01"),
        x32_row("c", "cystic_fibrosis", icd = "2010-01-01")),
  rules = x32_rules[x32_rules$rule_id == "H01", ], quiet = TRUE)
ok("H01 removes asthma and copd after cystic fibrosis",
   identical(x50_h01$condition, "cystic_fibrosis"))

## 50.4 P04 (pregnancy, never implemented) is gone ----
ok("P04 is not in the bundled rule table",
   !"P04" %in% x32_rules$rule_id)

## 50.5 One subgroup without its sibling warns ----
x50_w <- cl_warnings(mb_codelist(CODES, subgroups = "hyperthyroidism"))
ok("loading hyperthyroidism alone warns, naming hypothyroidism and the fix",
   any(grepl("hypothyroidism", x50_w) & grepl("Fix:", x50_w)))
ok("subgroups = TRUE does not warn about missing siblings",
   !length(cl_warnings(mb_codelist(CODES, subgroups = TRUE))))
ok("a subgroup named alone in conditions = does not warn",
   !length(cl_warnings(mb_codelist(CODES, conditions = "diabetes_type1"))))

# 51. Decisions of 2026-12-17 (DECISIONS 6.27) ----

## 51.1 The rule table ----
x51_rules <- mb_exclusion_rules()
x51_status <- setNames(x51_rules$status, x51_rules$rule_id)
ok("H05, P08 and P09 are rejected; H04 stays sensitivity; P06, P07 default",
   all(x51_status[c("H05", "P08", "P09")] == "rejected") &&
     x51_status[["H04"]] == "sensitivity" &&
     all(x51_status[c("P06", "P07")] == "default"))
ok("P12 is a default person rule on asthma: age at the last record < 6",
   x51_status[["P12"]] == "default" &&
     identical(x51_rules$target[x51_rules$rule_id == "P12"], "asthma") &&
     identical(mb_exclusion_parse_person_rule(
       x51_rules$person_rule[x51_rules$rule_id == "P12"])$age_event,
       "last_record"))
x51_bad <- x51_rules[x51_rules$rule_id == "P12", ]
x51_bad$action <- "drop_rx_codes"
ok("age_at_last_record on another action than drop_condition is refused",
   inherits(tryCatch(mb_exclusion_validate_rules(x51_bad),
                     error = function(e) e), "error"))

## 51.2 P12: asthma is dropped only when every record is before 6 ----
# All born 2010-01-01, so the 6th birthday is 2016-01-01. asthma is AND:
# onset is the later of the diagnosis and the second R03 dispensing.
# k1: every record before 6 - dropped.
# k2: diagnosis and route before 6, one more R03 dispensing at 8 - kept,
#     with the onset as extracted (before 6), as RUKS would keep her.
# k3: route before 6, a second hospital diagnosis at 7 - kept.
# k4: onset at 7 - never a candidate.
# k5: no birthdate - kept.
x51_long <- rbind(
  cbind(x48_and_row("k1", "asthma", "2013-01-01", "2014-02-01"),
        n_icd = 1L, n_rx = 2L),
  cbind(x48_and_row("k2", "asthma", "2013-01-01", "2014-02-01"),
        n_icd = 1L, n_rx = 3L),
  cbind(x48_and_row("k3", "asthma", "2013-01-01", "2014-02-01"),
        n_icd = 2L, n_rx = 2L),
  cbind(x48_and_row("k4", "asthma", "2017-01-01", "2017-03-01"),
        n_icd = 1L, n_rx = 2L),
  cbind(x48_and_row("k5", "asthma", "2013-01-01", "2014-02-01"),
        n_icd = 1L, n_rx = 2L))
x51_dx <- rbind(x48_dx("k1", "DJ459", "2013-01-01"),
                x48_dx("k2", "DJ459", "2013-01-01"),
                x48_dx("k3", c("DJ459", "DJ450"),
                       c("2013-01-01", "2017-05-01")),
                x48_dx("k4", "DJ459", "2017-01-01"),
                x48_dx("k5", "DJ459", "2013-01-01"))
x51_disp <- rbind(
  x48_disp("k1", "R03AC02", c("2014-01-01", "2014-02-01")),
  x48_disp("k2", "R03AC02", c("2014-01-01", "2014-02-01", "2018-06-01")),
  x48_disp("k3", "R03AC02", c("2014-01-01", "2014-02-01")),
  x48_disp("k4", "R03AC02", c("2017-02-01", "2017-03-01")),
  x48_disp("k5", "R03AC02", c("2014-01-01", "2014-02-01")))
x51_person <- data.frame(
  pnr = paste0("k", 1:5),
  birthdate = as.Date(c(rep("2010-01-01", 4), NA)))
x51 <- mb_apply_exclusions(x51_long, diagnoses = x51_dx,
                           dispensings = x51_disp, person = x51_person,
                           codes = x48_sub, quiet = TRUE)
ok("P12: a child with every asthma record before 6 loses asthma",
   !"k1" %in% x51$pnr)
ok("P12: one R03 dispensing at 8 keeps asthma, onset unchanged (before 6)",
   identical(x48_get(x51, "k2", "asthma"), as.Date("2014-02-01")))
ok("P12: a hospital diagnosis at 7 keeps asthma, onset unchanged",
   identical(x48_get(x51, "k3", "asthma"), as.Date("2014-02-01")))
ok("P12: onset after 6, and a missing birthdate, are left alone",
   identical(x48_get(x51, "k4", "asthma"), as.Date("2017-03-01")) &&
     identical(x48_get(x51, "k5", "asthma"), as.Date("2014-02-01")))

## 51.3 P12 never removes on missing input ----
x51_msg <- cl_messages(x51_m <- mb_apply_exclusions(
  x51_long, dispensings = x51_disp, person = x51_person, codes = x48_sub))
ok("P12 without diagnoses is skipped with a message; nobody is removed",
   any(grepl("P12.*needs diagnoses", x51_msg)) && "k1" %in% x51_m$pnr)
x51_w <- cl_warnings(x51_m2 <- mb_apply_exclusions(
  x51_long, diagnoses = x51_dx,
  dispensings = x51_disp[!(x51_disp$pnr == "k2" &
                             x51_disp$eksd == as.Date("2018-06-01")), ],
  person = x51_person, codes = x48_sub, quiet = TRUE))
ok("P12: dispensings fewer than n_rx leave the child as extracted, with a warning",
   "k2" %in% x51_m2$pnr &&
     any(grepl("P12", x51_w) & grepl("do not reproduce", x51_w)))
x51_w3 <- cl_warnings(x51_m3 <- mb_apply_exclusions(
  x51_long, diagnoses = x51_dx[x51_dx$pnr != "k1", ], dispensings = x51_disp,
  person = x51_person, codes = x48_sub, quiet = TRUE))
ok("P12: a child with none of her diagnoses supplied is kept, with a warning",
   "k1" %in% x51_m3$pnr && any(grepl("do not reproduce", x51_w3)))
x51_out <- mb_apply_exclusions(x51_long, diagnoses = x51_dx,
                               dispensings = x51_disp, person = x51_person,
                               codes = x48_sub, quiet = TRUE)
ok("P12 does not change n_icd, n_rx or icd_date of the children it keeps",
   identical(x48_get(x51_out, "k3", "asthma", "n_icd"), 2L) &&
     identical(x48_get(x51_out, "k3", "asthma", "icd_date"),
               as.Date("2013-01-01")))

## 51.4 depression and anxiety: subgroups of mood_anxiety that do not replace it ----
x51_def <- suppressMessages(mb_codelist(CODES))
x51_sub <- suppressMessages(mb_codelist(CODES,
                                        subgroups = c("depression", "anxiety")))
x51_codes <- function(x, k) sort(x$code[x$condition == k])
ok("default load: mood_anxiety keeps F32-F33 and F40-F41, no subgroup keys",
   all(c("F32", "F33", "F40", "F41") %in% x51_codes(x51_def, "mood_anxiety")) &&
     !any(c("depression", "anxiety") %in% x51_def$condition))
ok("subgroups loaded: F32-F33 count in depression, F40-F41 in anxiety only",
   identical(x51_codes(x51_sub, "depression"), c("F32", "F33")) &&
     identical(x51_codes(x51_sub, "anxiety"), c("F40", "F41")) &&
     identical(x51_codes(x51_sub, "mood_anxiety"),
               c("F34", "F42", "F43", "F44", "F45", "F48")))
ok("loading depression alone neither drops mood_anxiety nor warns",
   !length(cl_warnings(x51_dep <- suppressMessages(
     mb_codelist(CODES, subgroups = "depression")))) &&
     "mood_anxiety" %in% x51_dep$condition &&
     all(c("F40", "F41") %in% x51_codes(x51_dep, "mood_anxiety")))

# The end ----

cat("\nTested", UNDER_TEST, "\n")
cat(n_passed, "PASS,", n_failed, "FAIL,", n_skipped, "SKIP\n")
# The run got to the end, so the "stopped early" handler from 0.2 no longer
# applies. Without this, the stop() below would also print it.
options(error = NULL)
if (n_failed > 0L) {
  stop(n_failed, " test(s) failed - search the output above for FAIL.",
       call. = FALSE)
}
cat("Done. All tests passed.\n")
