# .............................................................................
# codelist.R - reading and checking condition code lists
#
# PURPOSE
#   A code list says which register codes define which condition, and under what
#   rule. Keeping that in editable CSV rather than in R code is the whole point
#   of this package: a clinician can review one file per disease without reading
#   any code, and a reviewer can diff the definitions between two studies.
#
# INPUT   .csv files (one combined table, or one file per condition), or a
#         data frame the caller built themselves.
# OUTPUT  A validated code list data frame, used by mb_extract_medication().
#
# THE FORMAT
#   One row = one code prefix belonging to one condition.
#
#     condition          key, e.g. "hypertension". Must be identical across
#                        vocabularies, because it is what joins the ATC and
#                        ICD-10 halves of the same disease.
#     condition_label    human-readable name. Defaults to `condition`.
#     category           optional grouping, e.g. "Circulatory".
#     vocab_id           "ATC" or "ICD10".
#     code               code PREFIX. "C09" matches C09AA05, C09DB01, ...
#     exclude            TRUE = remove matches of this code. Default FALSE.
#     overlap            partner condition key that "owns" this code when both
#                        conditions are in the same run (e.g. alcohol K70 with
#                        overlap=liver). Blank = normal row. Not the same as
#                        exclude: exclude always drops matching register rows;
#                        overlap only drops the code-list row when the partner
#                        is among the loaded conditions (see resolve_overlaps).
#     min_prescriptions  dispensings required before the condition counts.
#                        Read from ATC rows only; meaningless for a diagnosis,
#                        so an ICD10 row may repeat it or leave it blank.
#     window_days        they must fall within this many days. NA = no window.
#     logic              how the diagnosis and medication halves combine:
#                        "OR" (either is enough) or "AND" (both required).
#                        Blank means OR. Prior uses AND only for epilepsy.
#     note               free text.
#     source             where the code comes from, as a short key that the
#                        vignette's reference list expands (e.g. "Prior2016",
#                        "Prigge2025", "RUKS2024"). Kept so a study can cite
#                        the origin of every code it used.
#
#   ATC and ICD-10 rows sit side by side in the same table so the diagnosis half
#   can be added later without changing this file or the format collaborators
#   have already learned.
#
# WHY min_prescriptions AND window_days LIVE ON EVERY ROW
#   They describe the CONDITION, not the individual code, so they are repeated
#   on every ATC row and must agree there. Storing them per row keeps one
#   condition in one file with no second lookup table to maintain - at the cost
#   of a consistency check, which mb_validate_codelist() performs on the ATC
#   rows. The bundled lists also repeat them on ICD10 rows, which is harmless:
#   those values are never read.
#
# GROUPS AND SUBGROUPS
#   A few conditions exist at two levels: a group-level key (e.g. diabetes)
#   and finer subgroups (diabetes_type1, diabetes_type2). Count the group OR
#   its subgroups, never both. Which keys are subgroups is not written in the
#   code-list CSVs but in one small table, condition_groups.csv, which sits
#   next to the codelists/ folder (bundled: inst/extdata/condition_groups.csv)
#   or inside a user's own folder. Its columns:
#
#     group            grouping label. Two kinds, told apart by group_type:
#     group_type       "coarse" = an optional one-count grouping over separate
#                      default keys (heart, gut, musculoskeletal, neurology,
#                      congenital). Only a label: members such as ihd and
#                      atrial_fibrillation stay separate keys and the default
#                      count does not change. "key" = the group is one
#                      condition key itself (diabetes, cancer, ...), possibly
#                      with subgroups.
#     group_label      readable name of the group.
#     condition        the condition key (= the CSV basename).
#     level            "group" (loaded by default) or "subgroup" (opt-in).
#     subgroup_of      for a subgroup: the group-level key it belongs to.
#     replaces_group   for a subgroup: TRUE = loading it drops subgroup_of
#                      (diabetes, pulmonary, thyroid). FALSE = the group
#                      stays and only the shared codes move, via the overlap
#                      column
#                      (rheumatoid_arthritis inside connective_tissue,
#                      depression and anxiety inside mood_anxiety).
#     status           "built" or "planned". Informational; a row whose CSV
#                      does not exist is ignored either way.
#     note             free text.
#
#   A folder without condition_groups.csv loads every condition, as before.
#
# SEE ALSO
#   ASSUMPTIONS_AND_LIMITATIONS.txt sections 1 and 3 for where the bundled
#   values come from and which of them are decisions rather than transcriptions.
#
# CONTENTS
#   1. Constants
#   2. Loading
#   2b. Groups and subgroups
#   2c. Overlaps
#   3. Normalising
#   4. Validating
#        4.0 Every row names a condition
#        4.1 Vocabulary
#        4.1b Overlap partner keys
#        4.2 ATC code shape
#        4.2b ICD-10 code shape
#        4.3 One rule per condition
#        4.4 Duplicates
#        4.5 Redundancy (warning, not an error)
# .............................................................................
# 1. Constants ----

#' Columns a code list is written out with, in order.
#' @keywords internal
MB_CODELIST_COLS <- c("condition", "condition_label", "category", "vocab_id",
                      "code", "exclude", "overlap", "min_prescriptions",
                      "window_days", "logic", "note", "source")

# The codebook writes its rule as a word ("last_year") rather than a number.
# Named here so the translation is visible and editable in one place.
MB_TIME_FRAME_DAYS <- c(last_year = 365L, "1y" = 365L, "365" = 365L)

# What an ATC row with a blank min_prescriptions falls back to: one dispensing,
# i.e. everyone who ever filled a single prescription counts. That is almost
# never what a study means, so mb_normalize_codelist() warns, naming the
# condition, whenever it uses this value. It is kept at 1 rather than raised to
# 2 because 1 is the only value that does not invent a rule nobody wrote; the
# warning is what stops it from being silent. ICD10 rows also get this value,
# but on a diagnosis row it is never read.
MB_DEFAULT_MIN_PRESCRIPTIONS <- 1L

# The words accepted in an `exclude` cell (and in replaces_group). Anything
# else is an error, because reading an unknown word as FALSE would turn an
# exclusion into an inclusion without a sound.
MB_TRUE_WORDS  <- c("true", "t", "yes", "y", "1")
MB_FALSE_WORDS <- c("false", "f", "no", "n", "0")

# A diagnosis code after the dots and the Danish D are removed: a letter, a
# digit, then digits or letters (E10, E109, J450, Danish extensions such as
# a trailing letter). Anything else - E10*, I10-I15, J4x - is not a code but
# a notation the matcher does not understand. E10* would even match E11-E14,
# because the * is read as regex; a range matches nothing at all.
MB_ICD10_SHAPE <- "^[A-Z][0-9][0-9A-Z]*$"

# An ATC code is 1-7 characters (WHO ATC levels 1-5). Anything outside that is a
# typo, not a code. See ASSUMPTIONS_AND_LIMITATIONS section 6.
MB_ATC_MIN_NCHAR <- 1L
MB_ATC_MAX_NCHAR <- 7L

# The table that says which condition keys are subgroups. Read from next to
# (or inside) the code-list folder, never as a code list itself.
MB_GROUPS_FILE <- "condition_groups.csv"

# The two levels a condition can have. Older files wrote a `role` column
# instead; those words are translated here so an old table still loads.
MB_LEVELS <- c("group", "subgroup")
MB_LEVEL_SYNONYMS <- c(group = "group", self = "group", member = "group",
                       parent = "group", subgroup = "subgroup",
                       fine_child = "subgroup", fine = "subgroup",
                       child = "subgroup")
# 2. Loading ----

#' Load a code list
#'
#' @param x One of:
#'   * `NULL` - the code lists bundled with the package. A starting point,
#'     not an authority: revise them for your own study.
#'   * a data frame - used as-is (no groups or subgroups are applied).
#'   * a path to a `.csv` file - one table holding every condition.
#'   * a path to a directory - every `.csv` in it is read and stacked. Use this
#'     to keep one file per disease. If a file has no `condition` column, or
#'     every `condition` cell is blank, the file name is used as the condition
#'     (`hypertension.csv` -> "hypertension"). If only some cells are blank,
#'     they are filled with the one condition the rest of the file names (with
#'     a message); a file that names two or more conditions and also has blank
#'     cells is an error, because the blank rows could belong to either.
#'     A `condition_groups.csv` inside the folder, or next to it, is read as
#'     the groups table (see Details), never as a code list.
#' @param vocab Optionally keep only one vocabulary, e.g. `"ATC"`.
#' @param conditions Optional character vector of condition keys to keep
#'   after load. `NULL` = the default set: every group-level key, no
#'   subgroups (see Details). Unknown names are an error. If you name a
#'   subgroup together with the group it replaces, for example
#'   `c("diabetes", "diabetes_type2")`, the group is dropped with a message,
#'   so one person is never counted twice.
#' @param subgroups Which subgroups to load.
#'   * `FALSE` (default) - none. Only group-level keys are loaded.
#'   * `TRUE` - every subgroup. The group keys they replace are dropped
#'     (`diabetes` for `diabetes_type1` / `diabetes_type2`, `pulmonary` for
#'     `asthma` / `copd`, `thyroid` for `hypothyroidism` /
#'     `hyperthyroidism`).
#'   * a character vector, e.g. `c("diabetes_type1", "diabetes_type2")` -
#'     just those subgroups, again dropping the group they replace.
#'
#'   When `conditions` is also given, `TRUE` swaps each group named in
#'   `conditions` for its subgroups, and a character vector is added to
#'   `conditions`. Ignored, with a warning, when there is no groups table.
#' @param resolve_overlaps If `TRUE` (default), drop any row whose `overlap`
#'   partner is among the conditions loaded in this call. Keeps the row when
#'   the partner is not loaded, so alcohol alone still carries K70 / K86.0 /
#'   G62.1 / I42.6. Set `FALSE` to keep every row (e.g. alcohol-as-exposure
#'   studies that also load liver). This is not the same as `exclude = TRUE`,
#'   which always removes matching register rows.
#' @param validate Run [mb_validate_codelist()] before returning. Leave on
#'   unless you are deliberately inspecting a broken list.
#' @details
#' **Groups and subgroups.** Some conditions exist at two levels. The
#' group-level key is the default and sits at the level Prior counted
#' (`diabetes`, `pulmonary`, `thyroid`, `connective_tissue`, `mood_anxiety`);
#' the subgroups are finer keys (`diabetes_type1`, `diabetes_type2`,
#' `asthma`, `copd`, `hypothyroidism`, `hyperthyroidism`,
#' `rheumatoid_arthritis`, `depression`, `anxiety`). Count the
#' group or its subgroups, never both. Which keys are subgroups is set in
#' `condition_groups.csv` (bundled: `inst/extdata/condition_groups.csv`), with
#' columns `group`, `group_label`, `group_type`, `condition`, `level`
#' (`group` or `subgroup`), `subgroup_of`, `replaces_group`, `status` and
#' `note`. See [mb_condition_groups()].
#'
#' Three subgroups do not replace their group. With `rheumatoid_arthritis`,
#' `connective_tissue` stays and only its M05 and M06 rows move out; with
#' `depression` (F32-F33) and `anxiety` (F40-F41), `mood_anxiety` stays and
#' keeps F34 and F42-F48. That is done with the `overlap` column (for
#' example `overlap = rheumatoid_arthritis` on the M05 and M06 rows), so it
#' happens only when the subgroup is loaded.
#'
#' A folder of your own CSVs without a `condition_groups.csv` loads every
#' condition, groups and subgroups alike. When that loads a bundled group
#' together with a subgroup that replaces it (for example `diabetes` with
#' `diabetes_type1`), a warning names them and shows how to copy the groups
#' table into the folder.
#'
#' **Pulmonary is ATC R03 only by default.** The bundled `pulmonary` key is
#' Prior's chronic pulmonary disease: two or more R03 (obstructive airway
#' drug) dispensings within 365 days, with no diagnosis arm. That follows
#' Prior's published main category (Web Table 1) and his Stata (`r_lunge` is
#' the drug variable alone). It departs from Anders Prior's recommendation
#' for this package (16 September 2026): "Include ICD-10 of asthma and COPD
#' in the main category as well". Earlier versions of this page said the
#' default matched his ruling; it does not. Whether to keep it is an open
#' question for the authors. The subgroups `asthma` and `copd` keep their
#' ICD-10 codes (J45-J46 and J40-J44). Adding the J40-J46 diagnoses to
#' `pulmonary` is a documented option, not the default: copy the bundled
#' `codelists` folder together with `condition_groups.csv` (which sits one
#' level up, in `extdata`) into one folder of your own, add `ICD10` rows for
#' J40-J46 to `pulmonary.csv`, and pass that folder as `x`. Copy the groups
#' table too, or every subgroup loads alongside its group. See
#' `vignette("regmorbidity")`, section "Groups and subgroups".
#'
#' **Checks on a hand-edited file.** Loading stops, naming the file and row,
#' on an `exclude` cell that is not TRUE/FALSE/yes/no/1/0/blank, on a
#' `min_prescriptions` or `window_days` that is not a whole number of 1 or
#' more, and (through [mb_validate_codelist()]) on an ICD-10 code that is a
#' range or a wildcard. An ATC condition with no `min_prescriptions` loads as
#' one dispensing with no window, with a warning naming it.
#' @return A data frame with one row per code and the columns `condition`,
#'   `condition_label`, `category`, `vocab_id`, `code`, `exclude`, `overlap`,
#'   `min_prescriptions`, `window_days`, `logic`, `note` and `source`.
#' @examples
#' # Default: every group-level condition (59 bundled keys), no subgroups.
#' # The package reads its own bundled CSVs; you pass no file paths.
#' codes <- mb_codelist()
#' length(unique(codes$condition))
#'
#' # A named subset
#' codes <- mb_codelist(conditions = c("diabetes", "epilepsy"))
#' codes[, c("condition", "vocab_id", "code")]
#'
#' # Diabetes split into type 1 and type 2 instead of one diabetes key
#' # (the diabetes key itself is dropped, so nobody is counted twice)
#' split <- mb_codelist(subgroups = c("diabetes_type1", "diabetes_type2"))
#' "diabetes" %in% split$condition   # FALSE
#'
#' # The same for thyroid: hypothyroidism + hyperthyroidism replace thyroid
#' thy <- mb_codelist(subgroups = c("hypothyroidism", "hyperthyroidism"))
#' "thyroid" %in% thy$condition      # FALSE
#'
#' # Alcohol alone keeps organ codes; alcohol + liver drops K70 from alcohol
#' alc <- mb_codelist(conditions = "alcohol")
#' both <- mb_codelist(conditions = c("alcohol", "liver"))
#' @export
mb_codelist <- function(x = NULL, vocab = NULL, conditions = NULL,
                        subgroups = FALSE, resolve_overlaps = TRUE,
                        validate = TRUE) {

  if (is.null(x)) x <- mb_bundled_codelist_dir()

  out    <- mb_codelist_raw(x)
  groups <- mb_find_condition_groups(x)
  if (is.null(groups) && is.null(conditions)) {
    mb_warn_group_and_subgroups(x, unique(out$condition))
  }

  # A typo in an overlap partner would quietly keep a row that should move.
  # Only checked for a folder: that is the full set, where every partner
  # should exist somewhere. A single file or a data frame may hold a subset.
  if (!is.data.frame(x) && length(x) == 1L && dir.exists(x)) {
    mb_check_overlap_partners(out)
  }

  # Which conditions this call loads. Decided on the full list, before any
  # vocab filter, so the overlap partner set below does not depend on vocab.
  keys <- mb_select_conditions(unique(out$condition), groups,
                               conditions = conditions, subgroups = subgroups)
  out <- out[out$condition %in% keys, , drop = FALSE]

  if (!is.null(vocab)) {
    keep <- toupper(out$vocab_id) %in% toupper(vocab)
    # Silently returning zero rows here would look like "no conditions defined"
    # much later, in the extraction, with nothing pointing back to this line.
    if (!any(keep)) {
      stop("No rows left after filtering to vocab_id = ",
           paste(vocab, collapse = "/"), ". Present: ",
           paste(sort(unique(out$vocab_id)), collapse = ", "), call. = FALSE)
    }
    out <- out[keep, , drop = FALSE]

    # A condition asked for by name but absent in this vocabulary is the same
    # mistake as an unknown name, and stays an error.
    if (!is.null(conditions)) {
      gone <- setdiff(intersect(keys, as.character(conditions)),
                      unique(out$condition))
      if (length(gone)) {
        stop("Not in the code list: ", paste(gone, collapse = ", "),
             " (no ", paste(vocab, collapse = "/"), " rows)",
             "\nAvailable: ",
             paste(sort(unique(out$condition)), collapse = ", "), call. = FALSE)
      }
    }
  }

  if (isTRUE(resolve_overlaps)) {
    out <- mb_resolve_overlaps(out, partner_keys = keys)
  }

  rownames(out) <- NULL
  if (validate) mb_validate_codelist(out)
  out
}


#' Where the bundled code lists live
#' @keywords internal
mb_bundled_codelist_dir <- function() {
  x <- system.file("extdata", "codelists", package = "regmorbidity")
  if (!nzchar(x) || !dir.exists(x)) {
    stop("The bundled code lists were not found. Pass a file or directory ",
         "to `mb_codelist()` explicitly, e.g. mb_codelist(\"my_codelists/\").",
         call. = FALSE)
  }
  x
}


#' Read any accepted input into one normalised code list, nothing dropped
#'
#' No groups, no subgroups, no overlap resolution: every row that is in the
#' input comes back. [mb_codelist()] starts from this, and [mb_compare()] uses
#' it directly, because a comparison must see every row on both sides.
#' @keywords internal
mb_codelist_raw <- function(x) {
  # Directory before file: a folder of per-disease CSVs is the format we expect
  # collaborators to hand back, so it should be the cheapest thing to pass in.
  if (is.data.frame(x)) {
    mb_normalize_codelist(x, source_label = "<data frame>")
  } else if (length(x) == 1L && dir.exists(x)) {
    mb_read_codelist_dir(x)
  } else if (length(x) == 1L && file.exists(x)) {
    mb_normalize_codelist(mb_read_csv(x), source_label = basename(x))
  } else {
    stop("`x` is neither a data frame nor an existing file or directory: ",
         paste(x, collapse = ", "), call. = FALSE)
  }
}


#' Read every .csv in a directory and stack them into one code list
#'
#' One file per disease is the reviewable unit: small enough to send to a
#' clinician, and it makes a change to one condition a one-file diff.
#' @keywords internal
mb_read_codelist_dir <- function(dir) {

  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE,
                      ignore.case = TRUE)
  # The groups table may live in the same folder; it is not a code list.
  files <- files[tolower(basename(files)) != MB_GROUPS_FILE]
  if (!length(files)) {
    stop("No .csv files found in directory: ", dir, call. = FALSE)
  }

  parts <- lapply(files, function(f) {
    df <- mb_read_csv(f)
    if (!nrow(df)) return(NULL)

    df <- mb_fill_blank_conditions(df, file = f)
    mb_normalize_codelist(df, source_label = basename(f))
  })

  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) stop("Every .csv in ", dir, " was empty.", call. = FALSE)

  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}


#' Fill blank condition cells in a per-disease file
#'
#' A per-disease file may leave the condition implicit in its name, so
#' somebody can add a condition by dropping in "gigt.csv" with two columns
#' and no boilerplate: no `condition` column, or all cells blank, means the
#' file name is the condition.
#'
#' A few blank cells among filled ones are a different case: usually a row a
#' clinician added without copying the condition down. Left as they were,
#' those rows got condition NA, fell out of every per-condition split, and the
#' code was lost from its condition with "Code list OK". When the rest of the
#' file names exactly one condition the blank rows can only belong to it, so
#' they are filled, and the message says so. When the file names two or more
#' there is no safe guess, so it is an error.
#'
#' @param df One CSV as read by mb_read_csv().
#' @param file Its path, for the file name and the messages.
#' @return `df` with every `condition` cell filled.
#' @keywords internal
mb_fill_blank_conditions <- function(df, file) {
  label <- basename(file)
  from_name <- tools::file_path_sans_ext(label)

  if (!"condition" %in% names(df)) {
    df$condition <- from_name
    return(df)
  }

  cond <- trimws(as.character(df$condition))
  blank <- is.na(cond) | !nzchar(cond)
  if (!any(blank)) return(df)
  if (all(blank)) {
    df$condition <- from_name
    return(df)
  }

  named <- unique(cond[!blank])
  # Row numbers as a person sees them in a spreadsheet: the header is line 1,
  # so data row i is line i + 1.
  lines <- paste(which(blank) + 1L, collapse = ", ")
  if (length(named) > 1L) {
    stop(label, ": the `condition` cell is blank on line(s) ", lines,
         ", and the file names more than one condition (",
         paste(named, collapse = ", "), "), so those rows cannot be ",
         "assigned. Fix: write the condition key on each of those lines.",
         call. = FALSE)
  }
  message(label, ": the `condition` cell was blank on line(s) ", lines,
          "; filled with '", named, "', the only condition this file names. ",
          "Write it in the file to make this message go away.")
  df$condition[blank] <- named
  df
}


#' Read one CSV with everything as character
#'
#' Codes are read as text on purpose. Left to guess, R turns a column of ATC
#' codes into something else the moment one of them looks numeric, and leading
#' zeros in ICD-10 codes are lost silently.
#' @keywords internal
mb_read_csv <- function(path) {
  # Danish-locale Excel saves "CSV" with ';' between columns. Read with ',',
  # the whole header became one column and the error said vocab_id and code
  # were missing, although the user could see them in the file (review
  # code-08, 2026-10-18). The header line shows the cause, so check it first.
  header <- tryCatch(readLines(path, n = 1L, warn = FALSE),
                     error = function(e) character(0))
  if (length(header) && grepl(";", header) && !grepl(",", header)) {
    stop(basename(path), " looks semicolon-separated (header: '", header,
         "'). Excel with Danish settings saves CSV files with ';' between ",
         "columns, but code lists are read with ','.\n",
         "Fix: convert the file once in R, keeping every code as text:\n",
         "  f <- \"", path, "\"\n",
         "  write.csv(read.csv2(f, colClasses = \"character\"), f, ",
         "row.names = FALSE, na = \"\")", call. = FALSE)
  }
  utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character",
                  na.strings = c("NA", ""), check.names = TRUE)
}
# 2b. Groups and subgroups ----

#' Read the groups table that sits beside a code-list folder
#'
#' Looks for `condition_groups.csv` inside the folder first, then in the
#' folder above it (the bundled layout: `extdata/codelists/` with
#' `extdata/condition_groups.csv`). A data frame or a single CSV has no groups
#' table, and neither does a folder of your own CSVs unless you add one.
#'
#' @param x What was passed to [mb_codelist()].
#' @return The groups table (see [mb_condition_groups()]), or `NULL`.
#' @keywords internal
mb_find_condition_groups <- function(x) {
  path <- mb_condition_groups_path(x)
  if (is.null(path)) return(NULL)
  mb_read_condition_groups(path)
}


#' @rdname mb_find_condition_groups
#' @keywords internal
mb_condition_groups_path <- function(x) {
  if (is.data.frame(x) || length(x) != 1L || !dir.exists(x)) return(NULL)
  candidates <- c(file.path(x, MB_GROUPS_FILE),
                  file.path(dirname(normalizePath(x, mustWork = TRUE)),
                            MB_GROUPS_FILE))
  hit <- candidates[file.exists(candidates)]
  if (length(hit)) hit[1] else NULL
}


#' Warn when a folder without a groups table loads a group and its subgroups
#'
#' The natural way to revise the lists is to copy the folder mb_codelist()
#' reads. The groups table sits one level above it, so it is not copied, and
#' then every key loads: diabetes with diabetes_type1 and diabetes_type2,
#' pulmonary with asthma and copd, thyroid with its two subgroups. One
#' person on metformin and levothyroxine counted 4 conditions instead of 2,
#' and the only output was "Code list OK" (review code-06, 2026-10-18). The
#' bundled groups table is the reference: it is the only one that can say
#' which keys replace which.
#' @param x What was passed to [mb_codelist()].
#' @param keys The condition keys that loaded.
#' @keywords internal
mb_warn_group_and_subgroups <- function(x, keys) {
  if (is.data.frame(x) || length(x) != 1L || !dir.exists(x)) {
    return(invisible(NULL))
  }
  bundled <- tryCatch(mb_find_condition_groups(mb_bundled_codelist_dir()),
                      error = function(e) NULL)
  if (is.null(bundled)) return(invisible(NULL))
  sub <- bundled[bundled$level == "subgroup" & bundled$replaces_group &
                   bundled$condition %in% keys &
                   bundled$subgroup_of %in% keys, , drop = FALSE]
  if (!nrow(sub)) return(invisible(NULL))
  pairs <- vapply(split(sub$condition, sub$subgroup_of), function(v)
    paste(v, collapse = ", "), character(1))
  warning(
    "This folder has no ", MB_GROUPS_FILE, ", so every CSV in it is loaded, ",
    "including group keys together with the subgroups that replace them: ",
    paste0(names(pairs), " with ", pairs, collapse = "; "), ". ",
    "A person in a subgroup is then counted twice, once for the group and ",
    "once for the subgroup.\n",
    "Fix: copy the bundled groups table into the folder,\n",
    "  file.copy(system.file(\"extdata\", \"", MB_GROUPS_FILE,
    "\", package = \"regmorbidity\"), \"", x, "\")\n",
    "or name the keys you want with `conditions =`.", call. = FALSE)
}


#' Read and check condition_groups.csv
#'
#' Accepts the older `role` column (`self`, `member`, `fine_child`) in place
#' of `level`, so a table written before the groups/subgroups wording still
#' works.
#' @keywords internal
mb_read_condition_groups <- function(path) {

  g <- mb_read_csv(path)
  names(g) <- tolower(names(g))
  label <- basename(path)

  if (!"condition" %in% names(g)) {
    stop(label, ": needs a `condition` column.", call. = FALSE)
  }
  level_raw <- if ("level" %in% names(g)) g$level
               else if ("role" %in% names(g)) g$role
               else stop(label, ": needs a `level` column (group or subgroup).",
                         call. = FALSE)

  chr <- function(col) {
    v <- if (col %in% names(g)) trimws(as.character(g[[col]])) else
      rep(NA_character_, nrow(g))
    v[is.na(v)] <- ""
    v
  }

  level_word <- tolower(trimws(as.character(level_raw)))
  level <- unname(MB_LEVEL_SYNONYMS[level_word])
  bad <- unique(level_raw[is.na(level)])
  if (length(bad)) {
    stop(label, ": `level` must be group or subgroup, not: ",
         paste(bad, collapse = ", "), call. = FALSE)
  }

  out <- data.frame(
    group        = chr("group"),
    group_label  = chr("group_label"),
    group_type   = chr("group_type"),
    condition    = chr("condition"),
    level        = level,
    subgroup_of  = chr("subgroup_of"),
    stringsAsFactors = FALSE
  )

  # Blank replaces_group means "yes" for a subgroup that names its group: that
  # is the normal case (diabetes, pulmonary). Only an explicit FALSE keeps the
  # group, which is what rheumatoid_arthritis, depression and anxiety need.
  rg <- chr("replaces_group")
  out$replaces_group <- out$level == "subgroup" & nzchar(out$subgroup_of)
  said <- nzchar(rg)
  said_value <- mb_as_logical(rg[said])
  if (anyNA(said_value)) {
    stop(label, ": `replaces_group` must be TRUE, FALSE or blank, not: ",
         paste(unique(rg[said][is.na(said_value)]), collapse = ", "),
         call. = FALSE)
  }
  out$replaces_group[said] <- said_value & nzchar(out$subgroup_of[said])

  out$status <- chr("status")
  out$note   <- chr("note")

  out <- out[nzchar(out$condition), , drop = FALSE]
  dup <- unique(out$condition[duplicated(out$condition)])
  if (length(dup)) {
    stop(label, ": each condition may appear once, but these repeat: ",
         paste(dup, collapse = ", "), call. = FALSE)
  }
  rownames(out) <- NULL
  out
}


#' The groups table: which condition keys are groups and which are subgroups
#'
#' Shows how the bundled (or your) code lists are organised: which keys load
#' by default (`level = "group"`), which are opt-in subgroups, which group
#' each subgroup belongs to, and the optional coarse grouping (heart,
#' musculoskeletal, ...). Use it to see what `subgroups =` in
#' [mb_codelist()] can take.
#'
#' Columns:
#' * `group`, `group_label`, `group_type` - the grouping label. With
#'   `group_type = "coarse"` (heart, gut, musculoskeletal, neurology,
#'   congenital) it is an optional one-count grouping over separate default
#'   keys: a label only, the members stay separate keys and the default count
#'   does not change. With `group_type = "key"` the group is one condition key
#'   (diabetes, pulmonary, cancer, ...), which may have subgroups.
#' * `condition` - the condition key.
#' * `level` - `"group"` (loaded by default) or `"subgroup"` (opt-in).
#' * `subgroup_of` - for a subgroup, the group-level key it belongs to.
#' * `replaces_group` - `TRUE` if loading the subgroup drops `subgroup_of`.
#'   `FALSE` for `rheumatoid_arthritis`, where `connective_tissue` stays and
#'   only M05 and M06 move out (through the `overlap` column), and for
#'   `depression` and `anxiety`, where `mood_anxiety` stays.
#' * `status`, `note` - free text. `planned` rows have no CSV yet.
#' * `available` - added here: `TRUE` when the key has a code list. Rows
#'   without one are ignored by [mb_codelist()].
#'
#' @param x `NULL` for the bundled lists, or a code-list folder.
#' @return A data frame, or `NULL` (with a message) when there is no
#'   `condition_groups.csv`.
#' @examples
#' groups <- mb_condition_groups()
#' # The opt-in subgroups and the group key each one belongs to
#' groups[groups$level == "subgroup" & groups$available,
#'        c("condition", "subgroup_of", "replaces_group")]
#' @export
mb_condition_groups <- function(x = NULL) {
  if (is.null(x)) x <- mb_bundled_codelist_dir()
  groups <- mb_find_condition_groups(x)
  if (is.null(groups)) {
    message("No ", MB_GROUPS_FILE, " found for this code list: every ",
            "condition is loaded by default.")
    return(invisible(NULL))
  }
  keys <- unique(mb_codelist_raw(x)$condition)
  groups$available <- groups$condition %in% keys
  groups
}


#' Decide which condition keys one mb_codelist() call loads
#'
#' The one place the groups/subgroups rule lives: count a group or its
#' subgroups, never both.
#'
#' @param available Condition keys present in the code list.
#' @param groups The groups table, or `NULL`.
#' @param conditions,subgroups As in [mb_codelist()].
#' @return Character vector of keys, in the order they appear in `available`.
#' @keywords internal
mb_select_conditions <- function(available, groups, conditions = NULL,
                                 subgroups = FALSE) {

  if (!is.null(conditions)) {
    conditions <- as.character(conditions)
    if (!length(conditions)) {
      stop("`conditions` is empty. Pass condition key(s) or NULL for all.",
           call. = FALSE)
    }
    unknown <- setdiff(conditions, available)
    if (length(unknown)) {
      stop("Not in the code list: ", paste(unknown, collapse = ", "),
           "\nAvailable: ", paste(sort(available), collapse = ", "),
           call. = FALSE)
    }
  }

  if (is.null(subgroups) || identical(subgroups, FALSE)) {
    subgroups <- FALSE
  } else if (!(is.character(subgroups) ||
               (is.logical(subgroups) && length(subgroups) == 1L &&
                !is.na(subgroups)))) {
    stop("`subgroups` must be TRUE, FALSE or a character vector of ",
         "subgroup keys.", call. = FALSE)
  }

  # No groups table: the old behaviour, everything (or what was named).
  if (is.null(groups)) {
    if (!identical(subgroups, FALSE)) {
      warning("`subgroups` ignored: this code list has no ", MB_GROUPS_FILE,
              ", so there are no subgroups. Name the keys in `conditions` ",
              "instead.", call. = FALSE)
    }
    return(if (is.null(conditions)) available else
      available[available %in% conditions])
  }

  # Rows whose CSV does not exist (planned) play no part.
  sub <- groups[groups$level == "subgroup" & groups$condition %in% available,
                , drop = FALSE]
  sub_keys <- sub$condition

  if (is.character(subgroups)) {
    not_sub <- setdiff(subgroups, sub_keys)
    if (length(not_sub)) {
      stop("Not a subgroup: ", paste(not_sub, collapse = ", "),
           "\nSubgroups: ",
           if (length(sub_keys)) paste(sort(sub_keys), collapse = ", ")
           else "(none)", call. = FALSE)
    }
  }

  if (is.null(conditions)) {
    # Default: every key that is not a subgroup. A key missing from the
    # groups table (e.g. a CSV a user dropped into the folder) counts as a
    # group, so it loads.
    keys <- setdiff(available, sub_keys)
    chosen <- if (isTRUE(subgroups)) sub_keys
              else if (is.character(subgroups)) subgroups
              else character(0)
    keys <- c(keys, chosen)
  } else {
    keys <- conditions
    if (isTRUE(subgroups)) {
      keys <- c(keys, sub$condition[sub$subgroup_of %in% conditions])
    } else if (is.character(subgroups)) {
      keys <- c(keys, subgroups)
    }
  }
  keys <- unique(keys)

  # Never both: a loaded subgroup that replaces its group drops the group.
  replacing <- sub[sub$condition %in% keys & sub$replaces_group &
                   sub$subgroup_of %in% keys, , drop = FALSE]
  if (nrow(replacing)) {
    dropped <- unique(replacing$subgroup_of)
    keys <- setdiff(keys, dropped)
    # Only worth saying when the person named the group themselves; in the
    # default and subgroups = TRUE cases dropping it is the documented rule.
    if (!is.null(conditions)) {
      named <- intersect(dropped, conditions)
      for (g in named) {
        message("mb_codelist: dropped '", g, "' because its subgroup(s) ",
                paste(replacing$condition[replacing$subgroup_of == g],
                      collapse = ", "),
                " are loaded. Count the group or its subgroups, never both.")
      }
    }
    # A group replaced by only some of its subgroups loses the people who
    # are in a sibling that was not loaded: they end up in no condition and
    # leave every count without a word (TODO B20, Sara 2026-11-21). A warning,
    # not an error, because a study of one subgroup is legitimate.
    for (g in dropped) {
      siblings <- sub$condition[sub$subgroup_of == g & sub$replaces_group]
      missing  <- setdiff(siblings, keys)
      if (length(missing)) {
        loaded <- intersect(siblings, keys)
        warning(
          "mb_codelist: '", g, "' was replaced by its subgroup(s) ",
          paste(loaded, collapse = ", "), ", but not by ",
          paste(missing, collapse = ", "), ". People who have only ",
          paste(missing, collapse = " or "), " are now in no condition, ",
          "so they drop out of every count.\n",
          "Fix: load all subgroups of '", g, "', subgroups = c(",
          paste0("\"", siblings, "\"", collapse = ", "),
          ") or subgroups = TRUE; or leave them all out to keep '", g, "'.",
          call. = FALSE)
      }
    }
  }

  available[available %in% keys]
}


# 2c. Overlaps ----

#' Drop code-list rows whose overlap partner is in the loaded set
#'
#' @param codes Code list data frame (already filtered to the run).
#' @param partner_keys The condition keys loaded in this run (from
#'   [mb_codelist()]). `NULL` = the condition keys present in `codes`.
#' @return `codes` with overlapping owned-by-partner rows removed.
#' @keywords internal
mb_resolve_overlaps <- function(codes, partner_keys = NULL) {
  if (!"overlap" %in% names(codes)) return(codes)
  ov <- trimws(as.character(codes$overlap))
  ov[is.na(ov)] <- ""
  blank <- !nzchar(ov)
  if (all(blank)) return(codes)

  partners <- if (!is.null(partner_keys)) {
    as.character(partner_keys)
  } else {
    unique(as.character(codes$condition))
  }

  # Keep blank overlap rows, and non-blank ones whose partner is NOT loaded.
  keep <- blank | !(ov %in% partners)
  codes[keep, , drop = FALSE]
}


#' Warn about overlap partners that are not a condition key anywhere
#'
#' Soft warning, because the row is still kept (it behaves as if the partner
#' were never loaded). Only said when the folder looks like a full set (20 or
#' more conditions), since a small folder may leave the partner out on
#' purpose.
#' @keywords internal
mb_check_overlap_partners <- function(codes) {
  if (!"overlap" %in% names(codes)) return(invisible(NULL))
  ov <- trimws(as.character(codes$overlap))
  ov <- unique(ov[!is.na(ov) & nzchar(ov)])
  known <- unique(as.character(codes$condition))
  missing_partners <- setdiff(ov, known)
  if (length(missing_partners) && length(known) >= 20L) {
    warning("overlap partner(s) not found as condition keys in this list: ",
            paste(missing_partners, collapse = ", "),
            " (rows are kept when the partner is absent; check for typos).",
            call. = FALSE)
  }
  invisible(NULL)
}


# 3. Normalising ----

#' Fill in defaults, accept older column names, and coerce types
#'
#' Everything that makes a hand-edited file usable happens here, so the rest of
#' the package can assume one exact shape.
#'
#' Cells that cannot be read are an error, not a default. Earlier versions
#' read an unknown `exclude` word ("x", "excl") as FALSE, which turned an
#' exclusion into an inclusion, and read "two" or "365 days" as blank, which
#' gave one dispensing with no window. Both loaded with "Code list OK".
#' @keywords internal
mb_normalize_codelist <- function(df, source_label = "<code list>") {

  df <- as.data.frame(df, stringsAsFactors = FALSE)
  names(df) <- tolower(names(df))

  # Accept `n_prescriptions` as a synonym for min_prescriptions.
  if (!"min_prescriptions" %in% names(df) && "n_prescriptions" %in% names(df)) {
    df$min_prescriptions <- df$n_prescriptions
  }

  # Accept the `time_frame` shorthand from codes_multimorbidity_dk_ss.csv, so
  # the existing codebook can be loaded without being rewritten first. An
  # unknown word is an error: it used to become NA, which means "no window".
  if (!"window_days" %in% names(df) && "time_frame" %in% names(df)) {
    time_frame <- tolower(trimws(as.character(df$time_frame)))
    blank_tf <- is.na(time_frame) | !nzchar(time_frame)
    bad_tf <- !blank_tf & !time_frame %in% names(MB_TIME_FRAME_DAYS)
    if (any(bad_tf)) {
      stop(source_label, ": `time_frame` must be one of ",
           paste(names(MB_TIME_FRAME_DAYS), collapse = ", "),
           " or blank. Not readable: ",
           mb_cells(which(bad_tf), df$time_frame, source_label),
           ". Fix: use a `window_days` column with the number of days.",
           call. = FALSE)
    }
    df$window_days <- unname(MB_TIME_FRAME_DAYS[time_frame])
  }

  missing_cols <- setdiff(c("vocab_id", "code"), names(df))
  if (length(missing_cols)) {
    stop(source_label, ": missing required column(s): ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (!"condition" %in% names(df)) {
    stop(source_label, ": no `condition` column, and the condition could not ",
         "be taken from the file name.", call. = FALSE)
  }

  as_trimmed_chr <- function(v) trimws(as.character(v))

  has <- function(col) col %in% names(df)

  out <- data.frame(
    condition       = as_trimmed_chr(df$condition),
    condition_label = if (has("condition_label")) as_trimmed_chr(df$condition_label) else NA_character_,
    category        = if (has("category")) as_trimmed_chr(df$category) else NA_character_,
    vocab_id        = toupper(as_trimmed_chr(df$vocab_id)),
    # Whitespace inside a code is always a typo, and one that would otherwise
    # make the code match nothing at all without any error.
    code            = toupper(gsub("[[:space:]]", "", as_trimmed_chr(df$code))),
    exclude         = if (has("exclude")) mb_read_exclude(df$exclude, source_label) else FALSE,
    # Blank overlap = normal row. Partner key when this code is owned by
    # another condition for multimorbidity counting (see resolve_overlaps).
    overlap         = if (has("overlap")) {
                        ov <- as_trimmed_chr(df$overlap)
                        ov[is.na(ov)] <- ""
                        ov
                      } else {
                        rep("", length(df$code))
                      },
    min_prescriptions = if (has("min_prescriptions"))
                          mb_read_whole_number(df$min_prescriptions,
                                               "min_prescriptions", source_label)
                        else NA_integer_,
    window_days     = if (has("window_days"))
                        mb_read_whole_number(df$window_days, "window_days",
                                             source_label)
                      else NA_integer_,
    logic           = if (has("logic")) toupper(as_trimmed_chr(df$logic)) else NA_character_,
    note            = if (has("note")) as_trimmed_chr(df$note)
                      else if (has("coding_definition")) as_trimmed_chr(df$coding_definition)
                      else NA_character_,
    source          = if (has("source")) as_trimmed_chr(df$source) else NA_character_,
    stringsAsFactors = FALSE
  )

  label_blank <- is.na(out$condition_label) | !nzchar(out$condition_label)
  out$condition_label[label_blank] <- out$condition[label_blank]

  # A blank vocab_id next to a real code is a mistake, not an empty row: keep
  # it as "" so mb_validate_codelist() reports it, rather than dropping the
  # code here without a word.
  out$vocab_id[is.na(out$vocab_id)] <- ""

  # Blank rows are what a spreadsheet leaves behind after someone deletes a
  # code. Dropping them here keeps them out of every downstream count.
  out <- out[!is.na(out$code) & nzchar(out$code), , drop = FALSE]

  mb_warn_missing_rule(out, source_label)
  out$min_prescriptions[is.na(out$min_prescriptions)] <- MB_DEFAULT_MIN_PRESCRIPTIONS
  out
}


#' Say where in the input a set of cells is, with their values
#'
#' A file is described by line number as a spreadsheet shows it (the header is
#' line 1, so data row i is line i + 1); a data frame by row number.
#' @param rows Data-row indices.
#' @param values The column the cells come from.
#' @param source_label File name, or "<data frame>".
#' @keywords internal
mb_cells <- function(rows, values, source_label) {
  is_file <- !startsWith(source_label, "<")
  where <- if (is_file) rows + 1L else rows
  shown <- utils::head(seq_along(rows), 10L)
  text <- paste0(if (is_file) "line " else "row ", where[shown], " ('",
                 trimws(as.character(values[rows[shown]])), "')",
                 collapse = ", ")
  if (length(rows) > 10L) text <- paste0(text, ", and ", length(rows) - 10L,
                                         " more")
  text
}


#' Read the `exclude` column, refusing words it does not know
#' @keywords internal
mb_read_exclude <- function(v, source_label) {
  out <- mb_as_logical(v)
  bad <- which(is.na(out) & !is.na(v) & nzchar(trimws(as.character(v))))
  if (length(bad)) {
    stop(source_label, ": `exclude` must be TRUE, FALSE or blank (yes/no, ",
         "y/n, t/f and 1/0 are also read). Not readable: ",
         mb_cells(bad, v, source_label), ". An unreadable cell is not ",
         "guessed, because reading it as FALSE would turn an exclusion into ",
         "an inclusion. Fix: write TRUE or FALSE in those cells.",
         call. = FALSE)
  }
  # NA is left only by a logical column holding NA, which is a blank cell.
  out[is.na(out)] <- FALSE
  out
}


#' Read min_prescriptions / window_days: a whole number of 1 or more, or blank
#'
#' as.integer() would quietly turn "two" or "365 days" into NA, which here
#' means "use the default" or "no window": a different rule from the one the
#' person wrote, with no error.
#' @keywords internal
mb_read_whole_number <- function(v, column, source_label) {
  text <- trimws(as.character(v))
  blank <- is.na(text) | !nzchar(text)
  number <- suppressWarnings(as.numeric(text))
  readable <- !is.na(number) & is.finite(number) & number == round(number) &
              number >= 1
  bad <- which(!blank & !readable)
  if (length(bad)) {
    stop(source_label, ": `", column, "` must be a whole number of 1 or more, ",
         "or blank. Not readable: ", mb_cells(bad, v, source_label),
         ". Fix: write the number only, e.g. 2 or 365.", call. = FALSE)
  }
  out <- rep(NA_integer_, length(text))
  out[!blank] <- as.integer(number[!blank])
  out
}


#' Warn about ATC conditions that state no min_prescriptions
#'
#' The fallback (MB_DEFAULT_MIN_PRESCRIPTIONS, one dispensing) counts everyone
#' who ever filled one prescription. Allowed, because a hand-built test list
#' may want it, but never silently.
#' @param out The normalised rows, before the default is filled in.
#' @keywords internal
mb_warn_missing_rule <- function(out, source_label) {
  no_rule <- out$vocab_id == "ATC" & is.na(out$min_prescriptions)
  if (!any(no_rule)) return(invisible(NULL))
  for (cond in unique(out$condition[no_rule])) {
    atc_rows <- out$vocab_id == "ATC" & out$condition %in% cond
    has_window <- any(!is.na(out$window_days[atc_rows]))
    msg <- paste0(
      "Condition '", cond, "' (", source_label, "): ",
      sum(no_rule & out$condition %in% cond), " of ", sum(atc_rows),
      " ATC row(s) have no min_prescriptions, so they count from ",
      MB_DEFAULT_MIN_PRESCRIPTIONS, " dispensing",
      if (!has_window) " with no time window",
      ". That counts everyone who ever filled a single prescription. ",
      "Fix: write the rule on every ATC row, e.g. min_prescriptions = 2 ",
      "and window_days = 365 (the rule in the bundled lists).")
    # A classed warning, so the code-list QA helpers (mb_overlap(),
    # mb_lookup(), mb_check_codes()), which never use the rule, can muffle
    # this one warning and nothing else; see mb_codelist_for_qa().
    warning(structure(class = c("mb_missing_rule_warning", "warning",
                                "condition"),
                      list(message = msg, call = NULL)))
  }
  invisible(NULL)
}


#' Load a code list for a QA helper that never uses the medication rule
#'
#' mb_overlap(), mb_lookup() and mb_check_codes() ask which codes belong to
#' which condition. The "no min_prescriptions" warning is about how a
#' condition is counted, which those helpers never do, so here it would only
#' be noise on every hand-built list. Every other warning still shows.
#' @param codes,... Passed to [mb_codelist()].
#' @keywords internal
mb_codelist_for_qa <- function(codes, ...) {
  withCallingHandlers(
    mb_codelist(codes, ...),
    mb_missing_rule_warning = function(w) invokeRestart("muffleWarning"))
}


#' Read the many ways a person writes TRUE in a spreadsheet
#'
#' Blank means FALSE: an empty `exclude` cell is the normal case, not a mistake.
#' @keywords internal
mb_as_logical <- function(v) {
  if (is.logical(v)) return(v)
  v <- tolower(trimws(as.character(v)))
  out <- rep(NA, length(v))
  out[v %in% MB_TRUE_WORDS]  <- TRUE
  out[v %in% MB_FALSE_WORDS] <- FALSE
  out[is.na(v) | v == ""] <- FALSE
  as.logical(out)
}
# 4. Validating ----

#' A code in the form the extractors match it in
#'
#' ICD-10 codes are matched in WHO form (DE109, E10.9 and E109 are one code),
#' so the validator compares them that way too. ATC codes are compared as
#' written.
#' @param code Codes.
#' @param vocab The vocab_id of each code (or one for all).
#' @keywords internal
mb_match_form <- function(code, vocab) {
  code <- as.character(code)
  icd <- rep_len(toupper(as.character(vocab)) == "ICD10", length(code))
  code[icd] <- mb_normalize_icd10(code[icd])
  code
}


#' Check a code list for the mistakes that fail silently
#'
#' Deliberately narrow: it looks for errors that produce a plausible but wrong
#' result rather than a crash. A row with no condition key, an ICD-10 range or
#' wildcard, a condition whose own ATC rows disagree about the rule, a
#' condition made only of exclusions, duplicated codes, a code another code
#' already covers. Every one of those yields a number that looks fine.
#'
#' It does NOT check that the codes are clinically right, or that they exist.
#' A well-shaped code that is not in the classification (E10X) passes. Use
#' `mb_check_codes()` against the register (`vocab = "ICD10"` for LPR) for
#' whether a code matches anything at all, and a human for whether it should.
#'
#' @param codes A code list.
#' @param quiet Suppress the "looks fine" message.
#' @return `codes`, invisibly. Stops on any problem found.
#' @keywords internal
mb_validate_codelist <- function(codes, quiet = FALSE) {

  stopifnot(is.data.frame(codes))

  missing_cols <- setdiff(c("condition", "vocab_id", "code", "exclude",
                            "min_prescriptions", "window_days"), names(codes))
  if (length(missing_cols)) {
    stop("Code list is missing column(s): ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # Older hand-built frames may lack overlap; treat as blank.
  if (!"overlap" %in% names(codes)) {
    codes$overlap <- rep("", nrow(codes))
  }

  # Collected rather than thrown one at a time, so a person fixing a hand-edited
  # file sees every problem in one pass instead of rerunning after each fix.
  problems <- character(0)
  ## 4.0 Every row names a condition ----
  # A row with no condition key falls out of every per-condition split below
  # and out of the extraction, so its code is lost while the list still says
  # "OK". mb_codelist() fills these in for a per-disease file where it can;
  # what reaches this point has no safe guess.
  no_key <- is.na(codes$condition) | !nzchar(trimws(codes$condition))
  if (any(no_key)) {
    problems <- c(problems, paste0(
      sum(no_key), " row(s) have no condition key (blank `condition` cell), ",
      "e.g. code(s) ",
      paste(utils::head(unique(codes$code[no_key]), 5), collapse = ", "),
      ". Every row must name its condition"))
  }
  ## 4.1 Vocabulary ----
  bad_vocab <- setdiff(unique(codes$vocab_id), c("ATC", "ICD10"))
  if (length(bad_vocab)) {
    shown <- ifelse(is.na(bad_vocab) | !nzchar(bad_vocab), "(blank)", bad_vocab)
    problems <- c(problems, paste0(
      "Unknown vocab_id: ", paste(shown, collapse = ", "),
      " (expected ATC or ICD10)"))
  }
  ## 4.1b Overlap partner keys ----
  # Non-blank overlap must look like a condition key (letters, digits, _).
  # Spaces or punctuation are almost certainly typos. Whether the partner
  # exists is checked when a folder is read (mb_check_overlap_partners()),
  # because a subset loaded on purpose may leave the partner out.
  ov <- trimws(as.character(codes$overlap))
  ov[is.na(ov)] <- ""
  bad_ov_shape <- unique(ov[nzchar(ov) & !grepl("^[A-Za-z][A-Za-z0-9_]*$", ov)])
  if (length(bad_ov_shape)) {
    problems <- c(problems, paste0(
      "overlap values must look like condition keys (no spaces): ",
      paste(bad_ov_shape, collapse = ", ")))
  }
  ## 4.2 ATC code shape ----
  atc <- codes[codes$vocab_id == "ATC", , drop = FALSE]
  if (nrow(atc)) {
    bad_len <- unique(atc$code[nchar(atc$code) < MB_ATC_MIN_NCHAR |
                               nchar(atc$code) > MB_ATC_MAX_NCHAR])
    if (length(bad_len)) {
      problems <- c(problems, paste0(
        "ATC codes must be ", MB_ATC_MIN_NCHAR, "-", MB_ATC_MAX_NCHAR,
        " characters: ", paste(bad_len, collapse = ", ")))
    }
    bad_chr <- unique(atc$code[grepl("[^A-Z0-9]", atc$code)])
    if (length(bad_chr)) {
      problems <- c(problems, paste0(
        "ATC codes contain unexpected characters: ",
        paste(bad_chr, collapse = ", ")))
    }
  }
  ## 4.2b ICD-10 code shape ----
  # Codes are pasted into a regular expression as prefixes, so notation the
  # matcher does not understand fails silently: a wildcard (E10*) over-matches
  # and a range (I10-I15) matches nothing. Checked in WHO form, the same form
  # the diagnosis extractor matches in, so DE10 and E10.9 are both fine.
  icd <- codes[codes$vocab_id == "ICD10", , drop = FALSE]
  if (nrow(icd)) {
    bad_icd <- !grepl(MB_ICD10_SHAPE, mb_normalize_icd10(icd$code))
    if (any(bad_icd)) {
      problems <- c(problems, paste0(
        "ICD-10 codes must be a letter followed by digits (E10, E109, DE109, ",
        "E10.9): ",
        paste(unique(paste0(icd$code[bad_icd], " (", icd$condition[bad_icd],
                            ")")), collapse = ", "),
        ". Ranges and wildcards are not supported: list each prefix on its ",
        "own row instead (I10-I13 becomes I10, I11, I12, I13; E10* becomes ",
        "E10)"))
    }
  }
  ## 4.3 One rule per condition ----
  # The rule belongs to the condition, so two different answers means one of the
  # rows is wrong. Picking either one silently would be a coin flip that changes
  # prevalence, so this is an error rather than a warning.
  #
  # min_prescriptions and window_days are compared on ATC rows only. They are
  # medication rules that no diagnosis row ever uses, so an ICD10 row left
  # blank beside ATC rows with 2/365 is not a conflict.
  by_condition <- split(codes, codes$condition)

  for (nm in names(by_condition)) {
    d <- by_condition[[nm]]
    d_atc <- d[d$vocab_id == "ATC", , drop = FALSE]

    if (length(unique(d_atc$min_prescriptions)) > 1L) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has conflicting min_prescriptions on its ATC ",
        "rows: ", paste(sort(unique(d_atc$min_prescriptions)), collapse = ", "),
        " (a blank cell counts as ", MB_DEFAULT_MIN_PRESCRIPTIONS, ")"))
    }

    # Mixing NA with a number is also a conflict: "no window" and "365 days" are
    # different rules, not a missing value to be filled in.
    window_conflict <-
      length(unique(d_atc$window_days[!is.na(d_atc$window_days)])) > 1L ||
      (any(is.na(d_atc$window_days)) && any(!is.na(d_atc$window_days)))
    if (window_conflict) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has conflicting window_days on its ATC rows: ",
        paste(unique(d_atc$window_days), collapse = ", "),
        " (NA is a blank cell, meaning no window)"))
    }

    stated_logic <- unique(d$logic[!is.na(d$logic) & nzchar(d$logic)])
    if (length(stated_logic) > 1L) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has conflicting logic: ",
        paste(stated_logic, collapse = ", ")))
    }
    if (length(stated_logic) && !all(stated_logic %in% c("OR", "AND"))) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has logic '", stated_logic[1],
        "' (expected OR or AND)"))
    }

    if (nrow(d) && all(d$exclude)) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' consists only of exclude = TRUE rows, so it can ",
        "never match anything."))
    }

    # Exclude rows that cover every include row of a vocabulary leave nothing
    # to match: the same code as both, or a broader exclude (C09 next to
    # include C09AA). Such a list used to load as "OK" and extract 0 persons
    # (review code-10, 2026-10-18). Compared in the form the extractors
    # match in, so DE10 and E10 are the same code.
    for (v in unique(d$vocab_id)) {
      dv <- d[d$vocab_id == v, , drop = FALSE]
      inc <- unique(mb_match_form(dv$code[!dv$exclude], v))
      exc <- unique(mb_match_form(dv$code[dv$exclude], v))
      if (!length(inc) || !length(exc)) next
      covered <- vapply(inc, function(code) any(startsWith(code, exc)),
                        logical(1))
      if (all(covered)) {
        problems <- c(problems, paste0(
          "Condition '", nm, "': every ", v, " include code (",
          paste(inc, collapse = ", "), ") is also covered by an exclude code (",
          paste(exc, collapse = ", "), "), so its ", v, " rows can never ",
          "match anything"))
      }
    }
  }
  ## 4.4 Duplicates ----
  # Exact repeats only. The same code written in Danish and WHO form (DE10
  # and E10) is reported as a warning in 4.5: it matches the same records,
  # so it is harmless, and a list may mix the forms on purpose.
  dup <- duplicated(codes[, c("condition", "vocab_id", "code", "exclude")])
  if (any(dup)) {
    problems <- c(problems, paste0(
      sum(dup), " duplicated condition/code row(s), e.g. ",
      paste(utils::head(paste0(codes$condition[dup], ":", codes$code[dup]), 3),
            collapse = ", ")))
  }

  if (length(problems)) {
    stop("Code list problems:\n  - ", paste(problems, collapse = "\n  - "),
         call. = FALSE)
  }
  ## 4.5 Redundancy (warning, not an error) ----
  # "C09" already covers "C09AA05", so listing both changes nothing. Harmless in
  # itself, but usually the visible half of a paste error, so it is worth
  # saying out loud without refusing to run.
  #
  # Per vocabulary: an ICD-10 'A1' does not cover the ATC code 'A10'. ICD-10
  # codes are compared in the form the extractor matches in (review code-10).
  for (nm in names(by_condition)) {
    d <- by_condition[[nm]]
    for (v in unique(d$vocab_id)) {
      written <- unique(d$code[!d$exclude & d$vocab_id == v])
      same_code <- mb_match_form(written, v)
      for (k in unique(same_code[duplicated(same_code)])) {
        warning("Condition '", nm, "': ",
                paste(written[same_code == k], collapse = " and "),
                " are the same code written two ways (Danish and WHO form) ",
                "- one row is enough.", call. = FALSE)
      }
      include_codes <- unique(same_code)
      for (code in include_codes) {
        shadowed <- setdiff(
          include_codes[startsWith(include_codes, code) &
                        nchar(include_codes) > nchar(code)],
          code)
        if (length(shadowed)) {
          warning("Condition '", nm, "': code '", code, "' already covers ",
                  paste(shadowed, collapse = ", "),
                  " - the longer code(s) add nothing.", call. = FALSE)
        }
      }
    }
  }

  if (!quiet) {
    message("Code list OK: ", nrow(codes), " rows, ",
            length(unique(codes$condition)), " conditions, vocab ",
            paste(sort(unique(codes$vocab_id)), collapse = "/"), ".")
  }
  invisible(codes)
}
