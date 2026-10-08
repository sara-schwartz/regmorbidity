# regmorbidity

Condition indicators, with dates, from Danish register data - defined in
**editable CSV code lists** rather than in code.

**What it is:** load your lists, extract onset dates from LPR (diagnoses) and
LMDB (medications), merge the halves, and summarise ever-after counts or
point-in-time prevalence (a second extract on the window).

**What it is not:** it computes no score and is not an implementation of the
Danish Multimorbidity Index or of any other published index. The bundled lists
take their starting point in Prior et al. (2016) and are a starting point to
revise, not an instrument to cite.

Authors: Jie Zhang, Sara Schwartz (saras@clin.au.dk)

## Install

```r
# Install from GitHub (needs the remotes package once):
#   install.packages("remotes")
remotes::install_github("sara-schwartz/regmorbidity")
library(regmorbidity)
```

On Statistics Denmark (DST), the parquet + DuckDB path also needs **DBI**,
**duckdb**, and **dplyr** (listed under Suggests; install them if missing).

## What you supply

1. **LPR** - **one** combined diagnosis table with person id, ICD code,
   contact date (defaults: `pnr`, `C_DIAG`, `D_INDDTO`). The package does
   not merge LPR2 / LPR3 / psychiatric tables for you, but a lazy query
   over the separate files is enough - see
   [One diagnosis table from the four LPR files](#one-diagnosis-table-from-the-four-lpr-files).
2. **LMDB** - person id, **full** ATC, dispensing date (defaults: `pnr`,
   `atc`, `eksd`). Medication extractors **require** `from` (a `Date`).
   There is no silent floor: you must pass it yourself.

   **Why we recommend `from = as.Date("1997-01-01")` on LMDB.** Until 1996,
   children's prescriptions were often recorded under the mother's CPR/PNR;
   from 1997 they are recorded under the child's own (Pottegard et al. 2016,
   NPR data-resource profile). Keeping pre-1997 rows can therefore attribute
   some child dispensings to the mother. Pass an earlier `from` only if your
   study needs 1995-96 *and* you have handled the mother-CPR issue another
   way. LMDB itself begins in 1995.

3. **Code lists** - call `mb_codelist()` (bundled), or pass your own folder /
   CSV / data frame.

### Bundled code lists (59 conditions by default, 66 CSV files)

The package ships **66 CSV files** under `inst/extdata/codelists/` (one file
per condition key). `mb_codelist()` loads the **59 group-level keys** by
default:

addisons, adhd, alcohol, allergy, anemia, anorexia_bulimia, atrial_fibrillation,
autism, back_disease, bipolar, cancer, cerebral_palsy, chronic_pancreatitis,
ckd, coeliac, congenital_other, connective_tissue, cystic_fibrosis, dementia,
diabetes, diverticular, down_syndrome, dyslipidemia, endometriosis, epilepsy,
gout, hearing, heart_failure, heart_valve, hiv, hypertension, ibd, ihd,
immunodeficiency, intellectual_disability, liver, migraine, mood_anxiety,
motor_neurone, multiple_sclerosis, myasthenia, neuropathy, osteoarthritis,
osteoporosis, pad, pain, parkinson, prostate, psoriasis, pulmonary,
pulmonary_hypertension, schizophrenia, sleep_apnoea, spondyloarthritis,
stroke, substance_abuse, thyroid, ulcer, vision.

The other 7 files are **subgroups**, loaded only when you ask:
diabetes_type1, diabetes_type2, asthma, copd, rheumatoid_arthritis,
hypothyroidism, hyperthyroidism.

Typical columns: `condition`, `condition_label`, `category`, `vocab_id`
(`ATC` or `ICD10`), `code`, `exclude`, `overlap`, `min_prescriptions`,
`window_days`, `note`, `source` (where each code comes from; references in
the vignette). Content is **first-pass ICD + ATC**; psychological distress is
archived out of the default set. You usually load everything once with
`codes <- mb_codelist()`; diagnosis and medication extractors then keep the
vocabulary they need (ICD vs ATC) internally. Optional filters:
`conditions = c("hypertension", "diabetes")` to keep named conditions only.

**Groups and subgroups.** Some conditions come at two levels: a group
(`diabetes`, `pulmonary`, `thyroid`, `connective_tissue`) and finer
subgroups (`diabetes_type1` / `diabetes_type2`, `asthma` / `copd`,
`hypothyroidism` / `hyperthyroidism`, `rheumatoid_arthritis`). A person is
counted under the group **or** under its subgroups, never both, so the
default load is groups only and `subgroups =` swaps subgroups in. Diabetes,
pulmonary and thyroid are replaced by their subgroups; `connective_tissue`
stays and only hands M05/M06 over to `rheumatoid_arthritis`. The table behind this is
`inst/extdata/condition_groups.csv` (see `mb_condition_groups()`); a folder
of your own CSVs without that file simply loads every CSV. Validated
phenotypes, such as [osdc](https://github.com/steno-aarhus/osdc) for
diabetes type, are out of scope: these are plain code lists.

```r
# Default: the 59 group-level keys only (diabetes, pulmonary, thyroid,
# adhd, ... ; no subgroups). The package reads its bundled CSVs for you.
codes <- mb_codelist()

# All subgroups instead of their groups (63 keys):
#   diabetes  -> diabetes_type1 + diabetes_type2
#   pulmonary -> asthma + copd
#   thyroid   -> hypothyroidism + hyperthyroidism
#   connective_tissue stays, minus M05/M06, which go to rheumatoid_arthritis
codes <- mb_codelist(subgroups = TRUE)

# Only the diabetes split; every other group stays as it is.
codes <- mb_codelist(subgroups = c("diabetes_type1", "diabetes_type2"))

# Only the thyroid split.
codes <- mb_codelist(subgroups = c("hypothyroidism", "hyperthyroidism"))

# Which keys are groups and which are subgroups?
mb_condition_groups()
```

Some codes belong to more than one condition. The `overlap` column names the
condition that owns the code when both are loaded. Example: K70 (alcoholic
liver disease) sits in alcohol with `overlap = liver`. Load alcohol alone and
K70 counts as alcohol; load alcohol and liver and it counts only as liver, so
one diagnosis is never two conditions. Set `resolve_overlaps = FALSE` to keep
every overlap row (useful when alcohol is the exposure). This is not the same
as `exclude`, which always removes matching register rows.

```r
# Default: alcohol alone keeps K70; alcohol + liver drops K70 from alcohol
mb_codelist(conditions = "alcohol")
mb_codelist(conditions = c("alcohol", "liver"))
# Alcohol-as-exposure study that also loads liver: keep both copies
mb_codelist(conditions = c("alcohol", "liver"), resolve_overlaps = FALSE)
```

## On DST: parquet + DuckDB

On Statistics Denmark (DST), registers should be **parquet**, opened through
raw DuckDB + DBI + `dbplyr` - not loaded as SAS into R's memory. Medication
batch needs a `dbplyr` `tbl_lazy` from a plain
`DBI::dbConnect(duckdb::duckdb())` connection.

Replace the folder path below with **your** LMDB parquet folder on the project
drive (ask a colleague if unsure). The `**` is a DuckDB glob, not something you
fill in by hand: it means "this folder and every subfolder". `*.parquet` means
"every file ending in `.parquet`". Together, `'.../lmdb/**/*.parquet'` reads all
parquet files under that LMDB folder (typical when years are split into
subfolders). If everything sits in one flat folder with no subfolders, you can
use `'.../lmdb/*.parquet'` instead.

All registers must be opened on the **same** connection, because the LPR
tables are joined to each other below, and a join only works inside one
connection.

```r
library(DBI)
library(duckdb)
library(dplyr)

# 1. Open an empty DuckDB database in memory
con <- dbConnect(duckdb())

# 2. Point DuckDB at each register's parquet files (edit the folder path only)
#    **  = this folder and every subfolder
#    *.parquet = every file ending in .parquet
register_folder <- "E:/workdata/YOUR_PROJECT/cleaned-data/parquet-registers"

for (register in c("lmdb", "lpr_adm", "lpr_diag", "lpr_a_kontakt", "lpr_a_diagnose")) {
  dbExecute(con, paste0(
    "CREATE VIEW ", register, " AS SELECT * FROM read_parquet('",
    register_folder, "/", register, "/**/*.parquet')"
  ))
}

# 3. Get lazy dplyr tables - nothing is loaded into R yet.
#    rename_with(tolower): column names differ in case between deliveries.
lmdb           <- tbl(con, "lmdb")           %>% rename_with(tolower)
lpr_adm        <- tbl(con, "lpr_adm")        %>% rename_with(tolower)
lpr_diag       <- tbl(con, "lpr_diag")       %>% rename_with(tolower)
lpr_a_kontakt  <- tbl(con, "lpr_a_kontakt")  %>% rename_with(tolower)
lpr_a_diagnose <- tbl(con, "lpr_a_diagnose") %>% rename_with(tolower)

# When finished:
# dbDisconnect(con, shutdown = TRUE)
```

### One diagnosis table from the four LPR files

LPR comes as four files (LPR2 and LPR3, each split into contacts and
diagnoses), but the package needs one table with person, code and date. You
do **not** have to save a combined file: a lazy query that joins and stacks
the four is enough. The code, and what to check before relying on it
(psychiatry, the LPR2/LPR3 cutover, datetime dates), is in the vignette:
`vignette("regmorbidity")`, section *Building the LPR table on DST*.

Do **not** feed medication extractors with `duckplyr::read_parquet_duckdb()` or
`fastreg::read_register()`. `fastreg` is still useful for SAS->parquet setup on
DST: [fastreg](https://dp-next.github.io/fastreg/).

## Recommended workflow

The usual study run is: load lists -> extract diagnoses -> extract medications
(prefer batch) -> merge -> reshape -> count. Point-in-time prevalence is
optional and separate: re-run batch, and the diagnosis extract, with `from`
and `to` set to that window, in a fresh outdir. How many *conditions* you
get depends on your CSV code lists, not on the package API.

**What the onset date is (qualifying event).** Diagnosis: date of the **first**
matching LPR diagnosis. Medication: date of the dispensing that meets the
rule in the code list (`min_prescriptions` within `window_days`). For most
bundled ATC conditions that is the **2nd** dispensing within 365 days. For
**pain** it is the **4th** dispensing within 365 days. Same-day dispensings
are de-duplicated by default before counting.

Dates such as `1995-01-01`, `1997-01-01`, `2015-01-01`, and `2018-12-31` in
the examples below are **placeholders**. Replace them with your study window.

**Your study population: `cohort`.** Some steps below use a data frame called
`cohort`. The package does not make it: it is **your own** study population,
built however your study defines it (for example from BEF), with one row per
person and at least a `pnr` column. If each person has an index date
(diagnosis, surgery, inclusion), it also has an `index_date` column (a
`Date`). Any name works; the examples call it `cohort`.

```r
library(regmorbidity)

# ---------------------------------------------------------------------------
# 0. Registers (you supply these)
#    On DST: `lmdb` comes from the section above. `lpr` is the combined
#    diagnosis table built in the vignette, section "Building the LPR table
#    on DST". Below we assume both already exist.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 1. Load code lists
#    Bundled lists live under inst/extdata/codelists/ (66 CSVs). You do NOT
#    pass file paths here unless you have your own edited copies.
#
#    Default: load the 59 group-level conditions (ATC + first-pass ICD); the
#    7 subgroups stay out unless you pass subgroups = (see "Groups and
#    subgroups" above). Diagnosis and medication extractors then keep the
#    vocabulary they need themselves.
#
#    To run every bundled condition:
codes <- mb_codelist()
#
#    To run a named subset instead (same CSVs, filtered after load):
# codes <- mb_codelist(conditions = c("hypertension", "diabetes"))
#
#    Own lists instead of bundled? Point at a folder of CSVs or one big CSV:
# codes <- mb_codelist("path/to/my_codelists/")
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 2. Extract diagnoses from LPR
#    Onset = date of the first matching diagnosis. One onset .rds per
#    condition into outdir (here: data/dx/).
#    Tip: use a fresh outdir, or clear old .rds first. Resume skips files that
#    already exist, so a dirty folder of leftover results can silently leave
#    stale onsets in place.
# ---------------------------------------------------------------------------
mb_extract_diagnosis(
  lpr,
  codes  = codes,
  outdir = "data/dx",
  from   = as.Date("1995-01-01"),  # inclusive start; REPLACE with your study
  to     = as.Date("2018-12-31")   # optional inclusive end; omit to leave open
)

# ---------------------------------------------------------------------------
# 3. Extract medications from LMDB - prefer batch
#    Onset = date of the qualifying dispensing (usually the 2nd within 365
#    days; pain = 4th within 365 days - see code list). One SQL pass, low
#    RAM, one onset .rds per ATC condition into data/rx/.
#    `from` is required (1997 recommended on DST - mother-CPR; see above).
#    `to` is optional - omit for no upper date bound.
# ---------------------------------------------------------------------------
mb_extract_medication_batch(
  lmdb,
  codes  = codes,
  outdir = "data/rx",
  from   = as.Date("1997-01-01"),  # required on LMDB; REPLACE if your study differs
  to     = as.Date("2018-12-31")   # optional; not required
)

# ---------------------------------------------------------------------------
# 4. Merge diagnosis + medication halves into one data frame, `long`:
#    one row per person per condition. Pass the same `codes`: they say which
#    conditions need both a diagnosis AND a medication (epilepsy).
# ---------------------------------------------------------------------------
long <- mb_merge_all("data/dx", "data/rx", codes = codes)

# Optional, between steps 4 and 5: cross-condition exclusion rules (for
# example "a statin started after IHD is not evidence of dyslipidaemia").
# Nothing is excluded unless you call this. Two inputs come from YOU:
#   my_dispensings = LMDB rows collected into R (pnr, atc, eksd)
#   my_persons     = one row per person with pnr and sex (BEF KOEN 1/2
#                    works as it is; so do "M"/"F")
# See "Additional functions" below and the vignette for what each rule needs.
# long <- mb_apply_exclusions(long, dispensings = my_dispensings,
#                             person = my_persons)

# ---------------------------------------------------------------------------
# 5. One row per person, one column per condition (the onset date): `wide`.
#    Only people with at least one condition are in it.
# ---------------------------------------------------------------------------
wide <- mb_to_wide(long)

# ---------------------------------------------------------------------------
# 6. Join onto YOUR study population and count conditions.
#    left_join keeps everyone in `cohort`; people with no conditions get NA
#    dates and count 0. `cohort_with_conditions` is just the name of the
#    result: your cohort plus one column per condition.
# ---------------------------------------------------------------------------
cohort_with_conditions <- dplyr::left_join(cohort, wide, by = "pnr")

# Conditions that started before each person's own index date:
cohort_with_conditions <- mb_count_conditions(cohort_with_conditions,
                                              as_of = "index_date")

# Or the same date for everyone:
# mb_count_conditions(cohort_with_conditions, as_of = "2015-01-01")
```

**Restricting to a cohort (`ids`).** For a study cohort rather than everyone
in the register, pass `ids` on the extract call. That is a join against the
lazy connection, not a written-out id list dumped to disk. The same argument
works on `mb_extract_diagnosis()`.

```r
# On DST: lmdb is your LMDB connection. cohort is your study population.
mb_extract_medication_batch(
  lmdb,
  codes  = codes,
  outdir = "data/rx",
  from   = as.Date("1997-01-01"),  # required on LMDB
  to     = as.Date("2018-12-31"),  # optional; not required
  ids    = cohort$pnr
)
```

**What the count is.** `mb_count_conditions(as_of = )` is ever-after onset:
once the rule is met, the condition counts at every later date. There is no
recovery. Prior's algorithm uses time-varying spells with recovery windows
(two years for most diagnoses, five for cancer, one year for medication). A
count from this package is a different estimand. At a given date it is higher
than a spell-based figure, and the gap grows with follow-up. State that
wherever you report the number.

**Point-in-time prevalence (optional).** Re-run the extract with `from` and
`to` set to the window, in a **fresh** `outdir`. A person in that onset file
met the rule using only records inside the window. The code list still
supplies `min_prescriptions` and `window_days`. `from` / `to` do not replace
them. Dispensings before `from` do not count, including one that would have
completed a pair whose later half falls inside the window. This is the same
`from` rule as a study start. It is still not Prior's spells. Ever-after
(`mb_count_conditions`) on the long extract will be higher, and the gap
grows with follow-up. Say which figure you reported.

There is no lookback column on the code list. One year is a window of 365
days, two years 730, five years 1825. A different window is a different
extract. `onset_date` here is the first date the rule is met inside the
window, not the person's first-ever onset.

```r
# One-year prevalence at 2015-01-01. Fresh outdir: resume would otherwise
# keep the ever-after files from steps 2-3. `from` is required on LMDB.
mb_extract_medication_batch(
  lmdb,
  codes  = codes,
  outdir = "data/rx_prev_2015",
  from   = as.Date("2014-01-01"),
  to     = as.Date("2015-01-01")
)
# Diagnoses: mb_extract_diagnosis() with the same from and to.
# A person in hypertension.rds met the bundled rule (2 within 365 days)
# on dispensings inside this window.
```

Danish register ICD codes often carry a leading **D** (`DI10` in the register
vs `I10` in published lists). The package normalises both forms before
matching.

## What you get

Small made-up example: three people with conditions, and person `d` in the
cohort with none.

**After steps 2-3**, one `.rds` file per condition in each `outdir`, one row
per person who has the condition. `data/dx/diabetes.rds`:

| pnr | condition | source | onset_date | onset_code | n_records | first_date | last_date |
|---|---|---|---|---|---|---|---|
| a | diabetes | diagnosis | 2010-05-01 | E110 | 2 | 2010-05-01 | 2012-03-01 |

`onset_code` is the ICD-10 or ATC code that triggered the onset. `n_records`
counts the matching days over the whole period.

**After step 4**, `long`: one row per person per condition, both halves
side by side. `source` says where the onset came from.

| pnr | condition | source | onset_date | icd_date | rx_date | n_icd | n_rx |
|---|---|---|---|---|---|---|---|
| a | diabetes | both | 2009-04-02 | 2010-05-01 | 2009-04-02 | 2 | 2 |
| c | dyslipidemia | medication | 2013-05-01 | NA | 2013-05-01 | NA | 2 |
| b | heart_failure | diagnosis | 2014-02-01 | 2014-02-01 | NA | 1 | NA |

**After step 5**, `wide`: one row per person, one column per condition,
named after the condition, holding the onset date. `NA` means the person
does not have it. Person `d` is not here: no conditions.

| pnr | diabetes | dyslipidemia | heart_failure |
|---|---|---|---|
| a | 2009-04-02 | NA | NA |
| b | NA | NA | 2014-02-01 |
| c | NA | 2013-05-01 | NA |

**After step 6**, `cohort_with_conditions`: your cohort, now with person `d`,
plus the count of conditions that started **before** each person's index
date. The function prints which columns it counted as conditions; check that
no other date column (an entry or death date, say) is among them, or name
them with `conditions = c(...)`.

| pnr | index_date | diabetes | dyslipidemia | heart_failure | n_conditions | multimorbid |
|---|---|---|---|---|---|---|
| a | 2011-01-01 | 2009-04-02 | NA | NA | 1 | FALSE |
| b | 2015-01-01 | NA | NA | 2014-02-01 | 1 | FALSE |
| c | 2016-01-01 | NA | 2013-05-01 | NA | 1 | FALSE |
| d | 2016-01-01 | NA | NA | NA | 0 | FALSE |

With `indicators = TRUE`, each condition column becomes 1 (present before
the index date) or 0, ready to use as covariates in a model. A condition
that starts ON the index date is not counted; `include_same_day = TRUE`
counts it too. `multimorbid` is `TRUE` when `n_conditions` is 2 or more.

## Batch vs sequential methods

### Medication

Two medication extractors exist on purpose. Prefer **batch** for onset
studies; keep **sequential** when you need raw events or per-condition
checkpoints.

| | `mb_extract_medication_batch` (prefer) | `mb_extract_medication` (sequential) |
|---|---|---|
| How it runs | One SQL pass over the register | Loops conditions one by one |
| RAM | Low - DuckDB returns onsets only | Higher if you keep events |
| Onset `.rds` | Same shape | Same shape |
| Raw events | No | Yes, with `keep_events = TRUE` |
| Checkpoints | Per rule-batch (coarser) | Per condition (finer resume) |

**Why both exist.** Batch does the filtering and onset logic in the lazy
DuckDB connection *before* `collect()`, so only a small result enters R. That
is fast and keeps RAM low (on DST, a heavy collect can force the session to
close). Sequential runs **one condition at a time** when you want
per-condition checkpoints, or the raw matching rows (`keep_events = TRUE`)
for debugging. Expect more time (and more RAM) if you extract all dispensings
rather than onset only. Both write the same onset `.rds` shape, so merge /
wide / count stay the same either way. Point-in-time prevalence does not
need those raw rows: it is batch with `from` / `to` set to the window.

### Diagnoses (option, new)

`mb_extract_diagnosis_batch()` is the same idea for diagnoses: same
arguments and the same result as `mb_extract_diagnosis()`, from one query
for all conditions, with only one row per person and condition loaded into
R. It is new and **has not yet been run on DST**, so the recommended
workflow above still uses `mb_extract_diagnosis()`. Details in the vignette,
section *Option: all diagnosis conditions in one query*.

## Additional functions

- **`mb_extract_medication`** - sequential backup; use for per-condition disk
  checkpoints, or `keep_events = TRUE` when you need to inspect the raw
  matching rows (see batch vs sequential above).
- **`mb_extract_diagnosis_batch`** - option: all diagnosis conditions in one
  DuckDB query (see above). Not yet run on DST.
- **`mb_load_conditions`** - load one extract outdir to long (skips
  `*_all_events.rds`); use for medication-only studies.

- **`mb_exclusion_rules`** - the bundled cross-condition exclusion rules as a
  data frame (one row per rule, with its `status` and its source).

- **`mb_apply_exclusions`** - optional stage 2 on `long` (or `wide`). Applies
  the rules whose `status` you ask for (`"default"` unless you say
  otherwise). Medication rules need your dispensing rows (`dispensings =`),
  person rules need a `person` table with `sex`, and ICD-only excluders need
  `excluder_onsets =`. A rule whose input is missing is skipped with a
  message; it never drops a whole condition. Details and runnable examples:
  vignette, section *Optional: cross-condition exclusion rules*.

## More detail

`vignette("regmorbidity")` - deepening only (assumes you read this README
first). Use it for directory-form extract, sequential extract
and `keep_events`, windowed prevalence, exclusion rules, code-list QA,
medication rules, and merge logic (OR / AND). Register chunks there are not
executed; they assume your DST connections and `mb_codelist()`.

`?regmorbidity` - package help for every exported function.

`ASSUMPTIONS_AND_LIMITATIONS.txt`, `DECISIONS.md`, and `METHODS.md` are
**local working-tree notes** (often gitignored). They are not part of a
normal GitHub install. If you installed from GitHub, use this README, the
vignette, and `?help`.
