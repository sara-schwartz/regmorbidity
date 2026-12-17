# regmorbidity 0.1.0 (development)

## Changes to the bundled definitions

These change who is counted. Compare with an earlier run before mixing
results.

* **Chronic pulmonary disease** is ATC R03 dispensings only (two within 365
  days), as in Prior's published Web Table 1 and his Stata code. A hospital
  J40-J46 diagnosis without R03 no longer counts. This departs from Anders
  Prior's recommendation for this package, which was to include the asthma
  and COPD diagnoses in the main category as well; the question is open with
  the authors. The diagnosis arm is an opt-in recipe in the vignette.
* **back_disease** is M47, M50 and M51. The symptom codes M53 and M54 were
  removed: with one contact counting for life, one emergency visit for low
  back pain made a lifelong case.
* **autism** adds F84.8 and F84.9, which Danish child psychiatry uses for
  much autism spectrum disorder.
* **asthma and copd** (opt-in subgroups of `pulmonary`) need two R03
  dispensings within 365 days AND a diagnosis (J45-J46 for asthma, J40-J44
  for COPD), as Prior's Stata defines his subcategories; the onset is the
  later of the two dates. They used to count a diagnosis OR the drugs that
  only the Danish register algorithms (RUKS) assign to one of the two.
* **Codes no longer counted:** bile acid sequestrants (C10AC) for
  `dyslipidemia`; finerenone (C03DA05) for `hypertension`; DG318A-DG318D
  (Alpers' disease, cortical degeneration, subacute necrotising
  encephalopathy, Leigh's disease) for `dementia`, which keeps DG318 and
  DG318E (Lewy body dementia); congenital laryngomalacia (DQ318G, DQ318H)
  and congenital laryngeal stridor (DQ314) for `congenital_other`.
* **depression** (F32-F33) and **anxiety** (F40-F41) are new opt-in
  subgroups of `mood_anxiety`, Prior's subcategories. They do not replace
  it: when they are loaded their codes move out of `mood_anxiety`, which
  keeps F34 and F42-F48. The default load is unchanged.
* **Exclusion rules.** `mb_apply_exclusions()` with no `status` runs the
  default rules P01, P03, E01-E03, E10-E15, H01, P06, P07 and P12. These are the
  package's rules, not a replication of Prior's; see
  `vignette("regmorbidity")`. Jie Zhang has agreed to the rule set as it
  stood before the twelve rules below were added.
* **Twelve new exclusion rules** from the package's research notes:
  - default, acting only on the opt-in subgroups `copd` and `asthma`: P06
    and P07 ignore COPD diagnoses and dispensings before the 30th birthday,
    and P08 and P09 ignore asthma diagnoses and dispensings before the 6th
    birthday. The default load (`pulmonary`) gives the same counts as
    before. With the subgroups loaded, `person` with `birthdate`, and the
    new `diagnoses` input or `dispensings` supplied, copd and asthma
    counts fall and some onsets move later. P08 and P09 were later
    rejected and replaced by P12 (below);
  - `sensitivity`: H04 (neuropathy removed when diabetes came first), P10
    (dementia diagnoses before 60 ignored) and P11 (osteoporosis diagnoses
    before 50 ignored);
  - `option`: E18 (gout drugs within 90 days after a haematological
    cancer), E19 (methylphenidate after narcolepsy, for ADHD), H05
    (mood_anxiety removed when bipolar disorder came first), H06 (anaemia
    removed when myelodysplastic syndrome came first) and P05
    (endometriosis in men). H05 was later rejected (below).
* **P12 replaces P08 and P09** (default, asthma subgroup only). P08 and
  P09 ignored asthma records before the 6th birthday; with asthma needing a
  diagnosis AND R03, that removed asthma from a child whose hospital
  contacts were all before 6 even with R03 use later. P12 follows RUKS: it
  removes asthma only when every asthma diagnosis and dispensing is before
  the 6th birthday, and moves no onset.
* **H05 is rejected** (mood_anxiety removed after bipolar disorder): it
  removed anxiety too, with no published source.
* **H01** (cystic fibrosis) also acts on the `asthma` and `copd` subgroups.
  **E03** (lipid drugs after peripheral artery disease) takes I70, I73.1,
  I73.8, I73.9 and I74.3-I74.5 as excluders, not Raynaud's syndrome (I73.0)
  or the rest of I74. The never-implemented pregnancy rule P04 is removed.
* **cancer** no longer lists C27, C28, C29, C35, C36, C42, C59, C87 and C89.
  They are not ICD-10 codes in use, matched nothing, and no count changes.
* **Sources in the code lists.** The medication routes for gout (M04AA),
  vision (S01E) and alcohol (N07BB01, N07BB03, N07BB05) cited Prior et al.
  2016 as their source. Prior's algorithm defines all three by diagnosis
  only, so the source column now names Hvidberg et al. 2016 and the package
  itself. The routes are unchanged.

## Changes in behaviour

* **`mb_apply_exclusions(diagnoses = )`** is a new input: the LPR rows (id,
  code, date; columns `C_DIAG` and `D_INDDTO` by default, other names via
  `dx_code_col` and `dx_date_col`) for the age rules on diagnoses. They
  are checked against the extraction the same way as `dispensings`: a
  person whose diagnoses do not give back `icd_date` (and `n_icd`) is left
  unchanged with a warning. The rule table has a new action,
  `drop_dx_codes`, and `person_rule` also reads `sex == male` and an age
  clause on its own (`age_at_diagnosis < 30`). An age clause on the wrong
  action is a validation error.

* **`mb_count_conditions()`** counts a 0/1, TRUE/FALSE or count column named
  in `conditions =` when it is greater than 0 or TRUE; 0, FALSE and NA do
  not count. Before, every 0 counted as a condition. `as_of` cannot be used
  with such columns, and text or factor columns are an error. A data.table
  comes back as a data.table. `mb_to_wide()` always returns a data frame;
  before, a data.table input gave every person every condition.
* **`as_of`** in `mb_count_conditions()` and `mb_apply_exclusions()` must be
  a date, a date-time or "YYYY-MM-DD" text, or (in the counting function) a
  column name. A number is refused (`as_of = 2015` would mean 1975), a
  date-time is read in its own time zone, and a misspelt column name is
  reported as such.
* **Text dates must be written YYYY-MM-DD** in all four extractors and in
  the inputs of `mb_apply_exclusions()`. Other formats (01/02/2010,
  20100101) stop with the column name and an `as.Date(format = )` fix.
  Before, a day-first date was read as year 1 and its rows were silently
  lost. `mb_extract_medication_batch()` now accepts ISO text dates.
* **`codes =` in `mb_merge_all()` and `mb_apply_exclusions()`** accepts a
  folder or a file, as the extractors do, and a data.table. Before, a path
  merged every condition with OR (so epilepsy counted on one half), and a
  data.table code list was merged with AND.
* **`onset_code` on a same-day tie** (with `dedupe_same_day = FALSE`) is the
  n-th dispensing in (date, code) order, in both medication extractors and
  on every backend. Before, the batch extractor took same-day rows in
  database order. Onset dates were never affected.
* **`ids = character(0)`** is an error, and numeric ids against a text id
  column (or the reverse) stop before any condition runs.
* **Loading code lists.** A semicolon-separated CSV (Danish Excel's default)
  stops with the cause and a one-line fix. A vocabulary whose include codes
  are all excluded is an error; it used to load and extract nobody. One code
  written in Danish and WHO form (DE10 and E10) is a warning. A copied folder
  without `condition_groups.csv` warns when a group and a subgroup that
  replaces it both load.
* **Messages.** Passing NULL to `mb_to_wide()`, `mb_count_conditions()` or
  `mb_apply_exclusions()` says that nobody met any condition. A missing id
  column names the half and points to `id_col`. Asking an extractor for a
  condition it has no codes for names the other extractor.
* **Loading one subgroup without its sibling warns.** `mb_codelist(subgroups
  = "hyperthyroidism")` drops `thyroid`, so hypothyroidism would be counted
  nowhere; a warning now says so and how to load both, or neither.
* **`mb_extract_diagnosis_batch()` reads a lazy LPR once.** The filtered
  base is saved as a temporary DuckDB table with `compute()` before the
  per-condition branches are built. Before, the source was read once per
  condition, although the help page said once.

## Corrections to earlier versions

Some things earlier versions of the README, the vignette, the help pages and
the code-list notes said were wrong. They are corrected in place; this list
says what was wrong, so that a reader of an earlier version can tell.

* **Thyroid subgroup sources.** The source key `JoC2016` on the
  hypothyroidism and hyperthyroidism rows had the wrong year and no full
  reference. The paper is Willadsen et al. 2018 (*J Comorb*), now key
  `Willadsen2018` with a DOI. It lists hypothyroidism as E03 and
  hyperthyroidism as E05 only, so the E00 and E02 rows, which also carried
  the key, are now marked `regmorbidity` (the package's own addition). No
  code changed, so no count changes.

* **Autism citation.** The autism notes said the five-code definition
  (F84.0, F84.1, F84.5, F84.8, F84.9) was still "to be checked" against the
  iPSYCH paper. It is now checked: Pedersen et al. 2018, Table 1, gives
  exactly these codes.

* **Reference list.** The vignette's reference list now expands every
  source key the code lists and exclusion rules use, with DOIs where they
  exist. The RUKS document link moved from esundhed.dk, which no longer
  answered, to the same file on cdn.sundhedsdatastyrelsen.dk.
  `citation("regmorbidity")` now gives a citation for the package itself.

* **Prior's time frames.** The README said Prior's algorithm uses "two years
  for most diagnoses, five for cancer". Two years applies to nine diagnosis
  conditions; most are kept for ever. Five years for cancer is in Prior's
  Web Table 1, but his Stata code counts cancer for ever.

* **What has been run on Statistics Denmark (DST).** The README said that
  `mb_extract_diagnosis_batch()` "has not yet been run on DST", which implied
  that `mb_extract_diagnosis()` had been. Neither diagnosis extractor has.
  The package help said the medication half "has been run" on DST. Only a
  prototype script of the batched medication design ran there, on
  2026-09-26, on the first 3000 matching people per condition; the package
  functions themselves have not yet run on DST.

* **Chronic pulmonary disease.** From 2026-09-28 the bundled `pulmonary.csv`
  carried the diagnosis codes J40-J44, and from 2026-10-02 also J45-J46, as
  ordinary rows, until 2026-10-18, while `?mb_codelist` said the group-level
  key was the one Prior counted. (This entry said "J40-J46 from 2026-09-28";
  J45-J46 came later.) The default is now R03 only. The notes and
  `?mb_codelist` then said that this matched Anders Prior's ruling; it
  matches Web Table 1 and his Stata, and departs from his recommendation for
  this package.

* **Neuropathy.** The code-list notes said Prigge et al. leave out G50-G59.
  They leave out only G50-G55 and G56.0 (carpal tunnel), and include
  G56.1-G59. The package's G60-G64 is a clinical choice.

* **Converting a date-time column on DuckDB.** The error message for a
  date-time column, and the vignette, advised `as.Date()`. On DuckDB that
  gives `NA` on every row for a column stored with a time zone, and the
  extract then reported 0 persons. Use
  `CAST(CAST(x AS TIMESTAMP) AS DATE)`; a date column that is missing on
  every row now stops the run.

* **The check in `mb_apply_exclusions()`.** The help page and the vignette
  said that dispensings which do not match the extraction (fewer codes,
  another period, another `dedupe_same_day`) are always caught, and that
  incomplete dispensings can only under-apply the rules. They were caught
  only when the difference fell before the medication onset; otherwise a
  condition could be removed, or moved outside the window, with no warning.
  The check now also compares the number of dispensings with `n_rx`, and
  the function takes the extraction's `from` and `to`.

* **The vignette's recipe for the exclusion inputs** filtered dispensings
  only by `eksd >= from`, so dispensings after the extract's `to` were
  passed in, and took the excluder codes only for people with a drug-rule
  target, so cystic fibrosis (E84) never reached H01. Both are fixed.
