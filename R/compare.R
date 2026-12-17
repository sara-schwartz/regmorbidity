# .............................................................................
# compare.R - what changed between two versions of a code list
#
# PURPOSE
#   Code lists are the study definition. When one changes, the change IS the
#   methods paragraph, and it has to be visible. A CSV diff shows moved rows and
#   reformatted numbers; this shows what actually changed about the conditions.
#
# INPUT   two code lists, in any form mb_codelist() accepts
# OUTPUT  one row per change, plus a printed summary
#
# WHY NOT JUST USE git diff
#   Because both sides are normalised first. "c09" and "C09 " and "C09" are the
#   same code, an empty exclude cell and FALSE are the same rule, and a condition
#   whose rows were reordered has not changed at all. A text diff reports all
#   three as changes and buries the one that matters.
#
# CONTENTS
#   1. Comparing
#        1.1 Conditions added and removed
#        1.2 Codes added and removed
#        1.3 Rules
#        1.4 Groups and subgroups
#   2. Summarising
# .............................................................................


# 1. Comparing ----

# Condition-level fields that change what the extraction DOES.
MB_RULE_FIELDS <- c("min_prescriptions", "window_days", "logic")

# Condition-level fields that only change how it reads.
MB_LABEL_FIELDS <- c("condition_label", "category")

# Rule fields that only ATC rows carry meaning for. mb_validate_codelist()
# compares them on ATC rows only, so the comparison does too: otherwise an
# ICD10 row left blank (read as 1) beside ATC rows with 2 shows up as "1/2".
MB_ATC_RULE_FIELDS <- c("min_prescriptions", "window_days")

# Columns of condition_groups.csv that decide which keys load by default.
# The coarse labels (group, group_label, group_type) and the notes do not.
MB_GROUP_FIELDS <- c("level", "subgroup_of", "replaces_group")


#' What changed between two code lists
#'
#' Both sides are normalised the way [mb_codelist()] does it, so reordering,
#' whitespace, letter case and a blank-versus-`FALSE` exclude cell are not
#' reported as changes. What is reported is a change to the definition,
#' including a changed `overlap` partner. Every row is compared: subgroups
#' are not left out and overlap rows are not resolved away.
#'
#' When both `old` and `new` are folders, their `condition_groups.csv` tables
#' are compared too, on `level`, `subgroup_of` and `replaces_group`. Those
#' decide which keys load by default and so change the multimorbidity count
#' without any code changing. A key missing from a groups table is read as a
#' plain group, which is how [mb_codelist()] treats it, so adding a row that
#' only restates that is not reported.
#'
#' `min_prescriptions` and `window_days` are compared on ATC rows only, as
#' they are only read there.
#'
#' @param old,new Two code lists. Either may be a directory of per-condition
#'   CSVs, a single CSV, or a data frame - anything [mb_codelist()] accepts.
#' @param include_labels Also report changes to `condition_label` and
#'   `category`, which do not affect what is extracted. Off by default so the
#'   result is a list of things that change results.
#' @param verbose Print a summary.
#' @return A data frame with one row per change: `condition`, `vocab_id`,
#'   `change`, `item`, `old`, `new`. Zero rows means the two are equivalent.
#'   `change` is one of "condition added", "condition removed", "code added",
#'   "code removed", "exclude changed", "overlap changed", "rule changed",
#'   "group changed" (`vocab_id` is blank and `item` names the groups-table
#'   column) or "label changed".
#' @keywords internal
mb_compare <- function(old, new, include_labels = FALSE, verbose = TRUE) {

  # The groups tables are read before `old` and `new` are replaced by their
  # contents below. Only folders have one.
  both_folders <- mb_is_folder(old) && mb_is_folder(new)
  old_groups <- if (both_folders) mb_find_condition_groups(old) else NULL
  new_groups <- if (both_folders) mb_find_condition_groups(new) else NULL

  # Raw read: every row on both sides, with no subgroup selection and no
  # overlap resolution, so a change to a subgroup file or an overlap row is
  # reported like any other change.
  old <- mb_codelist_raw(old)
  new <- mb_codelist_raw(new)

  # add() appends one change row to `changes`. `<<-` writes to the list in
  # this function, not a copy inside add(), so every check below can record
  # changes with one short call and they are bound together at the end.
  changes <- list()
  add <- function(...) changes[[length(changes) + 1L]] <<- mb_change_row(...)

  old_conditions <- unique(old$condition)
  new_conditions <- unique(new$condition)

  ## 1.1 Conditions added and removed ----
  for (cond in setdiff(new_conditions, old_conditions)) {
    d <- new[new$condition == cond, , drop = FALSE]
    add(cond, paste(sort(unique(d$vocab_id)), collapse = "/"),
        "condition added", "", "",
        paste(d$code, collapse = " "))
  }
  for (cond in setdiff(old_conditions, new_conditions)) {
    d <- old[old$condition == cond, , drop = FALSE]
    add(cond, paste(sort(unique(d$vocab_id)), collapse = "/"),
        "condition removed", "",
        paste(d$code, collapse = " "), "")
  }

  ## 1.2 Codes added and removed ----
  # Keyed on condition + vocabulary + code, so a code that flips between
  # include and exclude is reported as a changed rule rather than as a removal
  # and an unrelated addition.
  for (cond in intersect(old_conditions, new_conditions)) {
    o <- old[old$condition == cond, , drop = FALSE]
    n <- new[new$condition == cond, , drop = FALSE]

    for (vocab in union(o$vocab_id, n$vocab_id)) {
      ov <- o[o$vocab_id == vocab, , drop = FALSE]
      nv <- n[n$vocab_id == vocab, , drop = FALSE]

      # ICD-10 codes are compared in the form the extractor matches them in,
      # so DE10 and E10 (the same code, Danish and WHO form) are not reported
      # as one code removed and another added (review code-11, 2026-10-18).
      # Messages show the code as it is written in the file.
      key <- function(x) if (toupper(vocab) == "ICD10")
        mb_normalize_icd10(x$code) else x$code
      o_key <- key(ov)
      n_key <- key(nv)

      for (k in setdiff(n_key, o_key)) {
        code <- nv$code[match(k, n_key)]
        add(cond, vocab, "code added", code, "", code)
      }
      for (k in setdiff(o_key, n_key)) {
        code <- ov$code[match(k, o_key)]
        add(cond, vocab, "code removed", code, code, "")
      }
      for (k in intersect(o_key, n_key)) {
        code <- nv$code[match(k, n_key)]
        o_excl <- ov$exclude[match(k, o_key)]
        n_excl <- nv$exclude[match(k, n_key)]
        if (!identical(o_excl, n_excl)) {
          add(cond, vocab, "exclude changed", code,
              tolower(as.character(o_excl)), tolower(as.character(n_excl)))
        }
        # A new or changed overlap partner changes which condition counts the
        # code when both are loaded, so it is a definition change too.
        o_ov <- ov$overlap[match(k, o_key)]
        n_ov <- nv$overlap[match(k, n_key)]
        if (!identical(o_ov, n_ov)) {
          add(cond, vocab, "overlap changed", code, o_ov, n_ov)
        }
      }
    }

    ## 1.3 Rules ----
    fields <- if (include_labels) c(MB_RULE_FIELDS, MB_LABEL_FIELDS)
              else MB_RULE_FIELDS

    for (field in fields) {
      o_rows <- if (field %in% MB_ATC_RULE_FIELDS) o$vocab_id == "ATC" else
        rep(TRUE, nrow(o))
      n_rows <- if (field %in% MB_ATC_RULE_FIELDS) n$vocab_id == "ATC" else
        rep(TRUE, nrow(n))
      o_val <- mb_single(o[[field]][o_rows])
      n_val <- mb_single(n[[field]][n_rows])
      # A blank logic means OR (mb_condition_logic()), so blank -> OR is
      # not a rule change (review code-11, 2026-10-18).
      if (field == "logic") {
        if (!nzchar(o_val)) o_val <- "OR"
        if (!nzchar(n_val)) n_val <- "OR"
        o_val <- toupper(o_val)
        n_val <- toupper(n_val)
      }
      if (!identical(o_val, n_val)) {
        change <- if (field %in% MB_RULE_FIELDS) "rule changed" else "label changed"
        add(cond, paste(sort(unique(n$vocab_id)), collapse = "/"),
            change, field, o_val, n_val)
      }
    }
  }

  ## 1.4 Groups and subgroups ----
  if (both_folders) {
    # A groups row whose CSV exists on neither side ("planned") loads
    # nothing, so a change to it changes nothing.
    in_use <- union(old_conditions, new_conditions)
    for (row in mb_compare_groups(old_groups, new_groups, in_use)) {
      add(row$condition, "", "group changed", row$item, row$old, row$new)
    }
  }

  out <- if (length(changes)) do.call(rbind, changes) else mb_change_row()[0, ]
  rownames(out) <- NULL
  out <- out[order(out$condition, out$change, out$item), , drop = FALSE]
  rownames(out) <- NULL

  if (verbose) mb_report_compare(out, old, new)
  out
}


#' Is `x` a path to an existing folder?
#' @keywords internal
mb_is_folder <- function(x) {
  !is.data.frame(x) && is.character(x) && length(x) == 1L && dir.exists(x)
}


#' Compare two groups tables on the columns that change the default load
#'
#' A key absent from a table, or a folder with no table at all, is read the
#' way mb_select_conditions() reads it: a group, belonging to nothing, and
#' replacing nothing.
#' @param old_groups,new_groups Groups tables, or `NULL`.
#' @param in_use Condition keys with a code list on either side; other rows
#'   of the groups tables are ignored.
#' @return A list of changes, each a list with `condition`, `item`, `old`,
#'   `new`.
#' @keywords internal
mb_compare_groups <- function(old_groups, new_groups, in_use) {
  as_text <- function(groups, key, field) {
    if (is.null(groups) || !key %in% groups$condition) {
      return(switch(field, level = "group", subgroup_of = "",
                    replaces_group = "false"))
    }
    tolower(as.character(groups[[field]][match(key, groups$condition)]))
  }
  keys <- sort(intersect(union(old_groups$condition, new_groups$condition),
                         in_use))
  found <- list()
  for (key in keys) {
    for (field in MB_GROUP_FIELDS) {
      o_val <- as_text(old_groups, key, field)
      n_val <- as_text(new_groups, key, field)
      if (!identical(o_val, n_val)) {
        found[[length(found) + 1L]] <- list(condition = key, item = field,
                                            old = o_val, new = n_val)
      }
    }
  }
  found
}


#' One row of the change table
#' @keywords internal
mb_change_row <- function(condition = character(0), vocab_id = character(0),
                          change = character(0), item = character(0),
                          old = character(0), new = character(0)) {
  data.frame(condition = condition, vocab_id = vocab_id, change = change,
             item = item, old = old, new = new, stringsAsFactors = FALSE)
}


#' The one value a per-condition field should have, as text
#'
#' Returns "" for a field that is unset, and joins with "/" if a condition
#' disagrees with itself - which mb_validate_codelist() would reject, but
#' mb_compare() must survive, since comparing a broken list against a fixed one
#' is exactly when you need it.
#' @keywords internal
mb_single <- function(x) {
  if (is.null(x)) return("")
  x <- x[!is.na(x)]
  if (is.character(x)) x <- x[nzchar(x)]
  if (!length(x)) return("")
  paste(sort(unique(as.character(x))), collapse = "/")
}


# 2. Summarising ----

#' @keywords internal
mb_report_compare <- function(changes, old, new) {

  if (!nrow(changes)) {
    message("No differences: the two code lists are equivalent.")
    return(invisible(NULL))
  }

  n_cond <- length(unique(changes$condition))
  message(nrow(changes), " change(s) across ", n_cond, " condition(s). ",
          length(unique(old$condition)), " -> ",
          length(unique(new$condition)), " conditions, ",
          nrow(old), " -> ", nrow(new), " codes.")

  counts <- table(changes$change)
  for (nm in names(counts)) {
    message("  ", format(nm, width = 18), counts[[nm]])
  }

  # Group changes are read out for the same reason as rule changes below:
  # they move a whole condition in or out of the default count.
  grp <- changes[changes$change == "group changed", , drop = FALSE]
  if (nrow(grp)) {
    message("\nGroup changes - these change which keys load by default:")
    for (i in seq_len(nrow(grp))) {
      message("  ", grp$condition[i], " ", grp$item[i], ": ",
              if (nzchar(grp$old[i])) grp$old[i] else "(blank)", " -> ",
              if (nzchar(grp$new[i])) grp$new[i] else "(blank)")
    }
  }

  # Rule changes deserve to be read out: they alter every person's result,
  # whereas a code change usually alters a few.
  rules <- changes[changes$change == "rule changed", , drop = FALSE]
  if (nrow(rules)) {
    message("\nRule changes - these change results for everyone:")
    for (i in seq_len(nrow(rules))) {
      message("  ", rules$condition[i], " ", rules$item[i], ": ",
              if (nzchar(rules$old[i])) rules$old[i] else "(unset)", " -> ",
              if (nzchar(rules$new[i])) rules$new[i] else "(unset)")
    }
  }
  invisible(NULL)
}
