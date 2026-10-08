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
#                        ATC rows only; meaningless for a diagnosis.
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
#   and must agree. Storing them per row keeps one condition in one file with no
#   second lookup table to maintain - at the cost of a consistency check, which
#   mb_validate_codelist() performs.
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
#                      (rheumatoid_arthritis inside connective_tissue).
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
#        4.1 Vocabulary
#        4.1b Overlap partner keys
#        4.2 ATC code shape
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

# A condition whose file states no rule still has to require something, or every
# person who ever touched the drug once would count.
MB_DEFAULT_MIN_PRESCRIPTIONS <- 1L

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
#'     to keep one file per disease. If a file has no `condition` column, the
#'     file name is used as the condition (`hypertension.csv` -> "hypertension").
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
#' group-level key is the one Prior counted (`diabetes`, `pulmonary`,
#' `thyroid`, `connective_tissue`); the subgroups are finer keys
#' (`diabetes_type1`, `diabetes_type2`, `asthma`, `copd`, `hypothyroidism`,
#' `hyperthyroidism`, `rheumatoid_arthritis`). Count the
#' group or its subgroups, never both. Which keys are subgroups is set in
#' `condition_groups.csv` (bundled: `inst/extdata/condition_groups.csv`), with
#' columns `group`, `group_label`, `group_type`, `condition`, `level`
#' (`group` or `subgroup`), `subgroup_of`, `replaces_group`, `status` and
#' `note`. See [mb_condition_groups()].
#'
#' `rheumatoid_arthritis` is the one subgroup that does not replace its group:
#' `connective_tissue` stays, and only its M05 and M06 rows move out. That is
#' done with the `overlap` column (`overlap = rheumatoid_arthritis` on those
#' two rows), so it happens only when `rheumatoid_arthritis` is loaded.
#'
#' A folder of your own CSVs without a `condition_groups.csv` loads every
#' condition, as before.
#' @return A data frame with the columns described at the top of this file.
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

    # A per-disease file may leave the condition implicit in its name, so
    # somebody can add a condition by dropping in "gigt.csv" with two columns
    # and no boilerplate.
    condition_missing <-
      !"condition" %in% names(df) ||
      all(is.na(df$condition)) ||
      all(!nzchar(trimws(as.character(df$condition))))

    if (condition_missing) {
      df$condition <- tools::file_path_sans_ext(basename(f))
    }
    mb_normalize_codelist(df, source_label = basename(f))
  })

  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) stop("Every .csv in ", dir, " was empty.", call. = FALSE)

  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}


#' Read one CSV with everything as character
#'
#' Codes are read as text on purpose. Left to guess, R turns a column of ATC
#' codes into something else the moment one of them looks numeric, and leading
#' zeros in ICD-10 codes are lost silently.
#' @keywords internal
mb_read_csv <- function(path) {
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
  # group, which is what rheumatoid_arthritis needs.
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
#'   only M05 and M06 move out (through the `overlap` column).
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
#' @keywords internal
mb_normalize_codelist <- function(df, source_label = "<code list>") {

  df <- as.data.frame(df, stringsAsFactors = FALSE)
  names(df) <- tolower(names(df))

  # Accept `n_prescriptions` as a synonym for min_prescriptions.
  if (!"min_prescriptions" %in% names(df) && "n_prescriptions" %in% names(df)) {
    df$min_prescriptions <- df$n_prescriptions
  }

  # Accept the `time_frame` shorthand from codes_multimorbidity_dk_ss.csv, so
  # the existing codebook can be loaded without being rewritten first.
  if (!"window_days" %in% names(df) && "time_frame" %in% names(df)) {
    time_frame <- tolower(trimws(as.character(df$time_frame)))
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
    exclude         = if (has("exclude")) mb_as_logical(df$exclude) else FALSE,
    # Blank overlap = normal row. Partner key when this code is owned by
    # another condition for multimorbidity counting (see resolve_overlaps).
    overlap         = if (has("overlap")) {
                        ov <- as_trimmed_chr(df$overlap)
                        ov[is.na(ov)] <- ""
                        ov
                      } else {
                        rep("", length(df$code))
                      },
    min_prescriptions = if (has("min_prescriptions")) suppressWarnings(as.integer(df$min_prescriptions)) else NA_integer_,
    window_days     = if (has("window_days")) suppressWarnings(as.integer(df$window_days)) else NA_integer_,
    logic           = if (has("logic")) toupper(as_trimmed_chr(df$logic)) else NA_character_,
    note            = if (has("note")) as_trimmed_chr(df$note)
                      else if (has("coding_definition")) as_trimmed_chr(df$coding_definition)
                      else NA_character_,
    source          = if (has("source")) as_trimmed_chr(df$source) else NA_character_,
    stringsAsFactors = FALSE
  )

  label_blank <- is.na(out$condition_label) | !nzchar(out$condition_label)
  out$condition_label[label_blank] <- out$condition[label_blank]

  out$exclude[is.na(out$exclude)] <- FALSE
  out$min_prescriptions[is.na(out$min_prescriptions)] <- MB_DEFAULT_MIN_PRESCRIPTIONS

  # Blank rows are what a spreadsheet leaves behind after someone deletes a
  # code. Dropping them here keeps them out of every downstream count.
  out[out$vocab_id != "" & !is.na(out$code) & nzchar(out$code), , drop = FALSE]
}


#' Read the many ways a person writes TRUE in a spreadsheet
#'
#' Blank means FALSE: an empty `exclude` cell is the normal case, not a mistake.
#' @keywords internal
mb_as_logical <- function(v) {
  if (is.logical(v)) return(v)
  v <- tolower(trimws(as.character(v)))
  out <- rep(NA, length(v))
  out[v %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out[v %in% c("false", "f", "no", "n", "0")] <- FALSE
  out[is.na(v) | v == ""] <- FALSE
  as.logical(out)
}
# 4. Validating ----

#' Check a code list for the mistakes that fail silently
#'
#' Deliberately narrow: it looks for errors that produce a plausible but wrong
#' result rather than a crash. A condition whose own rows disagree about the
#' rule, a condition made only of exclusions, duplicated codes, a code another
#' code already covers. Every one of those yields a number that looks fine.
#'
#' It does NOT check that the codes are clinically right. Use `mb_check_codes()`
#' against the register for whether a code matches anything at all, and a human
#' for whether it should.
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
  ## 4.1 Vocabulary ----
  bad_vocab <- setdiff(unique(codes$vocab_id), c("ATC", "ICD10"))
  if (length(bad_vocab)) {
    problems <- c(problems, paste0(
      "Unknown vocab_id: ", paste(bad_vocab, collapse = ", "),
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
  ## 4.3 One rule per condition ----
  # The rule belongs to the condition, so two different answers means one of the
  # rows is wrong. Picking either one silently would be a coin flip that changes
  # prevalence, so this is an error rather than a warning.
  by_condition <- split(codes, codes$condition)

  for (nm in names(by_condition)) {
    d <- by_condition[[nm]]

    if (length(unique(d$min_prescriptions)) > 1L) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has conflicting min_prescriptions: ",
        paste(sort(unique(d$min_prescriptions)), collapse = ", ")))
    }

    # Mixing NA with a number is also a conflict: "no window" and "365 days" are
    # different rules, not a missing value to be filled in.
    window_conflict <-
      length(unique(d$window_days[!is.na(d$window_days)])) > 1L ||
      (any(is.na(d$window_days)) && any(!is.na(d$window_days)))
    if (window_conflict) {
      problems <- c(problems, paste0(
        "Condition '", nm, "' has conflicting window_days: ",
        paste(unique(d$window_days), collapse = ", ")))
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
  }
  ## 4.4 Duplicates ----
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
  for (nm in names(by_condition)) {
    include_codes <- unique(by_condition[[nm]]$code[!by_condition[[nm]]$exclude])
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

  if (!quiet) {
    message("Code list OK: ", nrow(codes), " rows, ",
            length(unique(codes$condition)), " conditions, vocab ",
            paste(sort(unique(codes$vocab_id)), collapse = "/"), ".")
  }
  invisible(codes)
}
