# .............................................................................
# test_regmorbidity.R - the whole test suite
#
# PURPOSE
#   Prove that the rules the package claims to apply are the rules it actually
#   applies. Every check below corresponds to a decision documented in
#   ASSUMPTIONS_AND_LIMITATIONS.txt; if a check fails, either the code changed
#   or that document is now wrong.
#
# RUN     Rscript tests/test_regmorbidity.R
# INPUT   the bundled code lists; all patient data here is synthetic
# OUTPUT  PASS/FAIL lines on stdout. Nothing is written outside tempdir().
#
# WHAT THESE TESTS DO NOT COVER
#   Nothing here has touched real register data. Behaviour on the full LMDB -
#   especially memory during collect() for pain and hypertension - is unverified.
#   See TODO.txt section 5.
#
# WHY SO MUCH ATTENTION TO EMPTY RESULTS
#   The failure mode that matters in this package is silent: a wrong column, a
#   truncated code, an unanchored pattern all produce an empty result rather
#   than an error, and an empty result reads as a finding. Several tests below
#   exist only to prove that a specific wrong answer is NOT returned quietly.
#
# CONTENTS
#   1. Setup
#   1. Code lists
#   1b. Overlap column
#   1c. Groups and subgroups
#   1d. congenital_other
#   2. Validation
#   3. One CSV per disease
#   4. The prescription rule
#   5. Two-stage matching
#   6. Anchoring
#   7. Checkpoint and resume
#   8. Error handling
#   9. Combining output
#   10. flag_users()
#   11. Missing prefilter column
#   12. Short codes
#   13. mb_check_codes()
#   14. Provenance
#   15. from/to date window
# .............................................................................

suppressMessages({library(dplyr); library(data.table); library(rlang)})
# 1. Setup ----

# Works both from an installed package and straight from the source tree, so the
# suite can be run before the package is installable.
if (requireNamespace("regmorbidity", quietly = TRUE)) {
  library(regmorbidity)
  # Internals the suite reaches into. They are not public on purpose, so they
  # have to be fetched explicitly here - and R CMD check runs against the
  # INSTALLED package, which is the configuration that catches a missing one.
  for (nm in c("MB_CODELIST_COLS", "mb_run_conditions", "mb_restrict_ids",
               "mb_rule_batches", "mb_batch_query",
               "mb_is_lazy", "mb_add_who_code", "mb_diagnosis_batch_query",
               # demoted from export (DECISIONS.md 1.3); suite still covers them.
               # mb_overlap / mb_lookup are public again (2026-09-28) - not listed here.
               "mb_validate_codelist", "mb_condition_logic", "mb_normalize_icd10",
               "mb_flag_users", "mb_compare",
               # groups/subgroups layer (2026-10-06): raw folder read
               "mb_codelist_raw")) {
    assign(nm, get(nm, envir = asNamespace("regmorbidity")))
  }
  CODES <- system.file("extdata", "codelists", package = "regmorbidity")
} else {
  pkg <- if (dir.exists("../R")) ".." else "."
  for (f in list.files(file.path(pkg, "R"), full.names = TRUE)) source(f)
  CODES <- file.path(pkg, "inst", "extdata", "codelists")
}
stopifnot(dir.exists(CODES))

#' Report one check. Deliberately minimal - no testthat dependency, so the suite
#' runs anywhere R does, including a locked-down analysis server.
#'
#' Failures are also counted, so the script can end with an error (see the end
#' of the file). Without that, R CMD check reports the tests as OK even when a
#' line says FAIL, because it only looks at whether the script errored.
n_failed <- 0L
ok <- function(label, cond) {
  if (!isTRUE(cond)) n_failed <<- n_failed + 1L
  cat(if (isTRUE(cond)) "  PASS  " else "  FAIL  ", label, "\n")
}
# 1. Code lists ----

cat("\n=== 1. code list loads and validates ===\n")
codes <- mb_codelist(CODES)
# 66 bundled CSVs. The default load is group-level keys only (59): the seven
# subgroups (diabetes_type1, diabetes_type2, asthma, copd, rheumatoid_arthritis,
# hypothyroidism, hyperthyroidism) are opt-in through subgroups=
# (condition_groups.csv, Sara 2026-10-06 / thyroid subgroups 2026-10-07).
# 59 = 58 (2026-10-06) + adhd (Sara 2026-10-07).
# Rows: raw default 600; resolve_overlaps (on by default) drops the 4 alcohol
# overlap rows K70/K860/G621/I426 because liver, chronic_pancreatitis,
# neuropathy and heart_failure are all loaded -> 596.
ok("59 group-level conditions by default (distress archived)",
   length(unique(codes$condition)) == 59)
ok("596 rows after default overlap resolution (600 minus 4)",
   nrow(codes) == 596)
ok("default load with resolve_overlaps=FALSE is 600 rows",
   nrow(mb_codelist(CODES, resolve_overlaps = FALSE)) == 600)
raw_all <- mb_codelist_raw(CODES)
ok("raw folder read: 66 condition keys, 645 rows",
   length(unique(raw_all$condition)) == 66 && nrow(raw_all) == 645)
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
SUBGROUPS <- c("diabetes_type1", "diabetes_type2", "asthma", "copd",
               "rheumatoid_arthritis", "hypothyroidism", "hyperthyroidism")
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
sub_all <- mb_codelist(CODES, subgroups = TRUE)
ok("subgroups=TRUE: 63 conditions, 598 rows",
   length(unique(sub_all$condition)) == 63 && nrow(sub_all) == 598)
ok("subgroups=TRUE loads all seven subgroups",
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
ok("asthma is J45, J46, R03DC03, R03AL12",
   identical(fcodes("asthma"), c("J45", "J46", "R03AL12", "R03DC03")))
ok("copd has J40-J44 and roflumilast, no shared tiotropium R03BB04",
   all(c("J40", "J41", "J42", "J43", "J44", "R03DX07") %in% fcodes("copd")) &&
   !"R03BB04" %in% fcodes("copd"))
ok("no R03 code is in both asthma and copd",
   !length(intersect(fcodes("asthma"), fcodes("copd"))))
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
ok("groups unchanged: thyroid still has full Prior list",
   identical(sort(unique(codes$code[codes$condition == "thyroid"])),
             c("E00", "E01", "E02", "E03", "E04", "E05",
               "E061", "E062", "E063", "E064", "E065", "E066", "E067", "E068", "E069",
               "E07", "H03A", "H03B", "H03C")))
ok("groups unchanged: pulmonary still R03A-R03D + J40-J46",
   identical(sort(unique(codes$code[codes$condition == "pulmonary"])),
             c("J40", "J41", "J42", "J43", "J44", "J45", "J46",
               "R03A", "R03B", "R03C", "R03D")))

# condition_groups.csv itself.
grp <- mb_condition_groups(CODES)
ok("mb_condition_groups() returns the table",
   is.data.frame(grp) && nrow(grp) > 0)
ok("condition_groups.csv level is group or subgroup",
   all(grp$level %in% c("group", "subgroup")))
ok("every built row has a CSV; planned rows may not",
   all(grp$available[grp$status == "built"]))
ok("the seven subgroups are level = subgroup",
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
ok("congenital_other loads (84 include + 83 exclude rows)",
   nrow(cong) == 167 && sum(!cong$exclude) == 84 && sum(cong$exclude) == 83)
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
lmdb_bad$eksd <- "not-a-date"   # both conditions now match, both fail to parse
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
ok("as_of of the wrong length is an error",
   inherits(tryCatch(mb_count_conditions(idx_wide,
                                         as_of = as.Date(c("2015-01-01",
                                                           "2016-01-01")),
                                         verbose = FALSE),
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

cat("\nDone.\n")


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
  cat("  SKIP   duckdb/dbplyr not installed - lazy diag_types check skipped\n")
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
  cat("  SKIP   duckdb/dbplyr not installed - lazy diagnosis batch checks skipped\n")
}

## outdir, resume and merge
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
pkg_root <- if (dir.exists("../R")) ".." else if (dir.exists("R")) "." else NA

if (is.na(pkg_root)) {
  cat("  SKIP   source tree not found (running from an installed package)\n")
} else {
  ns_lines <- readLines(file.path(pkg_root, "NAMESPACE"), warn = FALSE)
  ok("NAMESPACE is generated, not hand-edited",
     any(grepl("^# Generated by roxygen2", ns_lines)))

  declared <- sort(unlist(lapply(parse(file.path(pkg_root, "NAMESPACE")),
    function(e) if (is.call(e) && identical(e[[1]], as.name("export")))
                  as.character(e[[2]]) else NULL)))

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
}

cat("\nDone.\n")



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

# the package must stay ASCII-clean or R CMD check warns
src <- if (dir.exists("../R")) "../R" else "R"
non_ascii <- unlist(lapply(list.files(src, pattern = "\\.R$", full.names = TRUE),
  function(f) grep("[^\x01-\x7F]", readLines(f, warn = FALSE), value = TRUE)))
ok("no non-ASCII characters in R/", length(non_ascii) == 0)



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

## 26b. against a real lazy backend, not just a data frame - confirms the
##      restriction is an actual JOIN in the generated SQL, not a silent
##      fallback to collecting everyone and filtering in R afterward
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
  cat("  SKIP   duckdb/dbplyr not installed - lazy-backend check skipped\n")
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

## 28a. matches mb_extract_medication() exactly, on the same data
mb28_new <- mb_extract_medication_batch(mb28_lmdb, codes = mb28_codes,
                                        outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
mb28_old <- mb_extract_medication(mb28_lmdb, codes = mb28_codes,
                                  outdir = NULL, verbose = FALSE,
                           from = as.Date("1990-01-01"))
for (cond in c("dm", "htn", "pain")) {
  a <- mb28_new[[cond]][order(mb28_new[[cond]]$pnr), ]
  b <- mb28_old[[cond]][order(mb28_old[[cond]]$pnr), ]
  ok(paste(cond, "- batch output columns match mb_extract_medication()'s"),
     identical(names(a), names(b)))
  ok(paste(cond, "- batch output agrees with mb_extract_medication()"),
     setequal(a$pnr, b$pnr) && isTRUE(all.equal(a$onset_date, b$onset_date)))
}

## 28b. exclusion codes (existing per-row exclude = TRUE mechanism)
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

## 28c. a condition matching nothing gets a correctly-shaped, empty result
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

## 28d. window_days = NA - any distance apart still qualifies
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

## 28e. from is applied upstream, not as a post-hoc filter on onset -
##      the mechanism behind the bipolar anomaly found on real DST data,
##      2026-09-26 (TODO.txt section 5)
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

## 28f. resume is batch-granular: skip only when EVERY condition sharing a
##      rule already has its .rds; otherwise the whole batch reruns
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

## 28g. interop: mb_load_conditions()/mb_merge_all() work unchanged on a mix
##      of mb_extract_medication() and mb_extract_medication_batch() output
##      in the same outdir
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

## 28h. against a real lazy backend - confirms push-down (LAG/OVER/
##      PARTITION BY), not a silent fallback to collecting everyone first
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
  cat("  SKIP   duckdb/dbplyr not installed - lazy-backend check skipped\n")
}

if (n_failed > 0L) {
  stop(n_failed, " test(s) failed - search the output above for FAIL.",
       call. = FALSE)
}
cat("\nDone. All tests passed.\n")
