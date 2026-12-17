# regmorbidity

Condition indicators, with dates, from Danish register data - defined in
**editable CSV code lists** rather than in code. For researchers with a
project at Statistics Denmark (DST) that holds the National Patient Register
(LPR) and the National Prescription Register (LMDB).

**What it does.** For each person and each condition in your code lists, it
finds the date the condition's rule was first met: the first hospital
diagnosis in LPR, or the dispensing in LMDB that completes the rule (usually
the 2nd within a year). It merges the two halves and counts conditions per
person at a date you choose.

**What it does not do.** It computes no score, and it is not an
implementation of the Danish Multimorbidity Index or of any other published
index. The bundled lists take their starting point in Prior et al. (2016) and
are working drafts to revise, not an instrument to cite.

**Morbidity, not comorbidity.** The package reports which conditions a person
has, and since when. Whether you then call them *comorbidity* (conditions
comorbid to an index condition you chose) or *multimorbidity* (two or more
conditions, none privileged) is a choice your study makes, not the package.

Authors: Jie Zhang, Sara Schwartz (saras@clin.au.dk)

## How far it has been tested

- **Medication:** only a prototype of the batched design ran on DST (on
  2026-09-26, the first 3000 matching people per condition, the 15 ATC lists
  of that date); its onsets matched Jie Zhang's `flag_users()` exactly. The
  package functions, and the current lists, have not yet run on DST.
- **Diagnoses:** tested on **synthetic data only**. No diagnosis onset from
  this package has been checked against real LPR. Run step 1b below first.
- **Exclusion rules** (optional): tested on synthetic data only.

## Install

```r
# install.packages("remotes")   # once
remotes::install_github("sara-schwartz/regmorbidity", build_vignettes = TRUE)
library(regmorbidity)
vignette("regmorbidity")        # the tutorial; needs build_vignettes = TRUE
```

It installs with **dplyr**, **data.table** and **rlang**. Reading parquet on
DST also needs **DBI**, **duckdb** and **dbplyr** (install them yourself).

**On DST**, which cannot install from GitHub: build a source tarball outside
DST (`R CMD build regmorbidity`, which also builds the vignette), bring the
`.tar.gz` in through DST's file transfer, and run
`install.packages("regmorbidity_0.1.0.tar.gz", repos = NULL, type = "source")`.
Ask your project's DST contact whether the packages above are available.

## What you supply

1. **LPR** - one diagnosis table with person id, ICD-10 code and contact
   date (default names `pnr`, `C_DIAG`, `D_INDDTO`), codes as LPR stores
   them (`DE119`). The package does not join LPR2, LPR3 and psychiatry for
   you; the vignette, *Building the LPR table on DST*, has the query.
2. **LMDB** - person id, full ATC code and dispensing date (`pnr`, `atc`,
   `eksd`). Use `from = as.Date("1997-01-01")`: until 1996 children's
   prescriptions were often recorded under the mother's CPR number
   (Pottegard et al. 2016).
3. **Code lists** - `mb_codelist()` loads the bundled CSVs (59 conditions;
   `unique(mb_codelist()$condition)` lists them, and 7 finer subgroups are
   opt-in). Your own folder, CSV or data frame works too.
4. **Your cohort** - one row per person with `pnr` and, if each person has
   one, an `index_date` (a `Date`). The package only finds people *with*
   conditions; everyone else comes from your cohort.

## Open the registers on DST

Open them as **parquet** through DuckDB, all on the **same** connection (the
LPR tables are joined to each other). Edit the folder path; leave out
registers you do not have.

```r
library(DBI); library(duckdb); library(dplyr)
con <- dbConnect(duckdb())
register_folder <- "E:/workdata/YOUR_PROJECT/cleaned-data/parquet-registers"

for (register in c("lmdb", "lpr_adm", "lpr_diag", "lpr_a_kontakt",
                   "lpr_a_diagnose", "psyk_adm", "psyk_diag")) {
  dbExecute(con, paste0(
    "CREATE VIEW ", register, " AS SELECT * FROM read_parquet('",
    register_folder, "/", register, "/**/*.parquet')"   # every file below
  ))
}
# Lazy tables: nothing is loaded into R yet.
lmdb <- tbl(con, "lmdb") %>% rename_with(tolower)
# lpr: build it from the LPR views as in the vignette.
```

## A first run

```r
library(regmorbidity)

# 1. Code lists: the 59 default conditions (a subset:
#    mb_codelist(conditions = c("hypertension", "diabetes"))).
codes <- mb_codelist()

# 1b. Check every code against YOUR registers. A code with 0 matches is a
#     typo or a code not in use. Do this before trusting a diagnosis onset.
chk_icd <- mb_check_codes(lpr, codes, code_col = "C_DIAG", vocab = "ICD10")
chk_atc <- mb_check_codes(lmdb, codes, code_col = "atc")

# 2. Diagnoses: one .rds per condition in data/dx/. A lazy lpr re-runs its
#    joins once per condition (56 times by default); on full LPR see the
#    vignette for mb_extract_diagnosis_batch(), one query (synthetic data
#    only so far).
dx_summary <- mb_extract_diagnosis(lpr, codes = codes, outdir = "data/dx",
                                   from = as.Date("1995-01-01"),
                                   to   = as.Date("2018-12-31"))

# 3. Medications, all conditions in one query: data/rx/. Own outdir per half.
rx_summary <- mb_extract_medication_batch(lmdb, codes = codes, outdir = "data/rx",
                                          from = as.Date("1997-01-01"),
                                          to   = as.Date("2018-12-31"))
# A failed condition only warns. Stop rather than merge half a condition.
stopifnot(!any(dx_summary$status == "error"), !any(rx_summary$status == "error"))

# 4. Merge the halves: `long`, one row per person per condition.
long <- mb_merge_all("data/dx", "data/rx", codes = codes)

# 5. Reshape: `wide`, one onset-date column per condition. Only people with
#    at least one condition are rows.
wide <- mb_to_wide(long)

# 6. Join onto YOUR cohort (people with no conditions count 0) and count the
#    conditions that started before each person's index date.
cohort_with_conditions <- dplyr::left_join(cohort, wide, by = "pnr")
cohort_with_conditions <- mb_count_conditions(cohort_with_conditions,
                                              as_of = "index_date")
```

The dates are placeholders: use your study window. Use a **fresh** `outdir`
for every new run, because a rerun skips conditions whose file exists.

## What you get

`cohort_with_conditions`: your cohort, one onset-date column per condition
(`NA` = not present), and the count. Made-up example:

| pnr | index_date | diabetes | heart_failure | n_conditions | multimorbid |
|---|---|---|---|---|---|
| a | 2011-01-01 | 2009-04-02 | NA | 1 | FALSE |
| b | 2015-01-01 | NA | 2014-02-01 | 1 | FALSE |
| d | 2016-01-01 | NA | NA | 0 | FALSE |

`multimorbid` is `TRUE` from 2 conditions. A condition that starts *on* the
index date is not counted (`include_same_day = TRUE` counts it), and
`indicators = TRUE` gives 0/1 columns for a regression. The vignette shows
`long` and `wide` and every column.

## Before you report a number

- **The count is ever-after.** Once a condition's rule is met, it counts at
  every later date, with no recovery. Prior's algorithm lets some conditions
  lapse, so for medication-defined and some diagnosis-defined conditions this
  count is higher than his. Vignette, *What the count is*.
- **The registers see dispensings and hospital contacts only.** A
  dispensing is not a disease, and drugs often have several indications.
  General practice, over-the-counter drugs and hospital-administered drugs
  are not in LPR or LMDB. Vignette, *Before you start*.
- **Diagnosis onsets start in 1994.** LPR used ICD-8 before that, and
  outpatient and psychiatric records start in 1995. The onset is the first
  record, not the start of the disease.
- **Some codes count for two conditions on purpose.** For the alcohol codes
  (K70 in alcohol and liver, for example) the code list gives the code to one
  condition when both are loaded. Hypertensive heart and kidney disease
  (I11.0, I12.0, I13.0-I13.2) counts as hypertension and also as heart
  failure and/or CKD. `mb_overlap()` lists every code that can still count twice.
  An earlier README said one diagnosis was never two conditions; that was
  wrong for these codes. Vignette, *Codes shared between conditions
  (overlap)*.
- **Pulmonary is ATC R03 only** (no diagnosis arm), as in Prior's Web Table 1
  and his Stata. Anders Prior's written comments for this package (16
  September 2026) recommended including the asthma and COPD diagnoses as
  well; the default does not. The vignette shows how to add J40-J46.
- **Point-in-time prevalence** is a second extract with `from`/`to` set to
  the window, into fresh outdirs. Vignette, *Point-in-time prevalence*.
- **Cross-condition exclusion rules** (for example, a statin started after
  IHD is not evidence of dyslipidaemia) are optional and off unless you call
  `mb_apply_exclusions()`. Vignette, *Optional: cross-condition exclusion
  rules*.

## More

- `vignette("regmorbidity")` - the tutorial: the LPR query, every step and
  what it produces, prevalence and trends, groups and subgroups, shared
  codes, exclusion rules, editing code lists, checks, and the references for
  the code lists.
- `?regmorbidity` - every exported function, grouped by step.
- `NEWS.md` - what earlier versions of the README, vignette and help pages
  said wrongly, and what they say now.
- `citation("regmorbidity")` - how to cite the package. The sources behind
  the codes are in the vignette, *Citing the code lists*.
- Problems and questions:
  <https://github.com/sara-schwartz/regmorbidity/issues>.
