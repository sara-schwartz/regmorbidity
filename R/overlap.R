# .............................................................................
# overlap.R - which conditions share codes, and what a code belongs to
#
# PURPOSE
#   A person can legitimately have two conditions at once. What is usually NOT
#   intended is for one dispensing or one diagnosis to create both of them.
#   These two functions make that visible before it reaches a result table.
#
# INPUT   a code list
# OUTPUT  a table of overlaps, or the conditions a single code belongs to
#
# WHY THIS EXISTS
#   Both overlaps we know about in this project were found by accident:
#   C02CA is half the prostate definition and sits inside hypertension's C02C,
#   and J45/J46 are the whole asthma definition and sit inside a J40-J47 COPD
#   range. Neither produces an error. Both inflate a multimorbidity count. A
#   thirty-nine condition list has more pairs than anyone will check by eye.
#
# WHAT AN OVERLAP IS NOT
#   Not automatically a bug. Prior's own lists overlap - his hypertension uses
#   all of C02, which contains the C02CA of his prostate definition. The point
#   is that it should be a decision, not a discovery.
#
# CONTENTS
#   1. Overlaps between conditions
#   2. What does this code belong to
# .............................................................................


# 1. Overlaps between conditions ----

#' Find codes shared between conditions
#'
#' Prefix matching means overlap is not only exact equality: a condition listing
#' `C02C` captures everything a condition listing `C02CA` captures. Both are
#' reported.
#'
#' A pair is not reported when the covering condition's own `exclude` rows
#' already remove the covered code. The bundled hypertension list includes
#' `C02C` but excludes `C02CA`, so it does not share `C02CA` with prostate.
#' An exclusion that removes only part of the covered code (hypertension
#' excluding `C02CA01` against prostate's `C02CA`) leaves the pair reported,
#' because the rest still counts twice.
#'
#' @param codes A code list; see [mb_codelist()]. The default is the default
#'   load (group-level keys, overlap rows already resolved), so it shows what
#'   can still count twice. To also see the codes that the `overlap` column
#'   settles, pass `mb_codelist(resolve_overlaps = FALSE)`.
#' @param vocab Restrict to one vocabulary, e.g. `"ATC"`. `NULL` = both.
#' @param verbose Print a summary.
#' @return A data frame, one row per overlapping pair of codes: `vocab_id`,
#'   `condition_a`, `code_a`, `condition_b`, `code_b`, `relation`. Empty if the
#'   conditions are disjoint.
#' @keywords internal
#' @examples
#' # Codes that count towards more than one condition
#' mb_overlap(verbose = FALSE)
#' @export
mb_overlap <- function(codes = mb_codelist(), vocab = NULL, verbose = TRUE) {

  # A data frame is a finished code list (overlaps already settled by the
  # mb_codelist() call that made it), so it is not resolved a second time.
  codes <- mb_codelist_for_qa(codes, vocab = vocab,
                              resolve_overlaps = !is.data.frame(codes),
                              validate = FALSE)
  # Exclusions narrow a condition rather than defining it, so an exclude row
  # sharing a code with another condition is not an overlap. They are kept
  # aside, though: a condition that includes C02C but excludes C02CA does not
  # actually claim C02CA, and reporting that pair would be a false alarm.
  exclusions <- codes[codes$exclude, , drop = FALSE]
  codes <- codes[!codes$exclude, , drop = FALSE]

  # TRUE when `condition` has an exclude row covering all of `code_key`
  # (the exclude code is a prefix of it, or equal), in the same vocabulary.
  excluded_by_own_list <- function(condition, vocabulary, code_key) {
    e <- exclusions[exclusions$condition == condition &
                    exclusions$vocab_id == vocabulary, , drop = FALSE]
    if (!nrow(e)) return(FALSE)
    e_key <- if (vocabulary == "ICD10") mb_normalize_icd10(e$code) else e$code
    any(startsWith(code_key, e_key))
  }

  found <- list()

  for (vocabulary in unique(codes$vocab_id)) {
    v <- codes[codes$vocab_id == vocabulary, , drop = FALSE]
    conditions <- sort(unique(v$condition))
    if (length(conditions) < 2L) next

    # ICD-10 is compared in WHO form, so a list that writes DJ45 in one
    # condition and J45 in another still shows the overlap. The reported codes
    # stay as written, so they can be found in the file.
    key <- if (vocabulary == "ICD10") mb_normalize_icd10(v$code) else v$code

    for (i in seq_len(length(conditions) - 1L)) {
      for (j in seq(i + 1L, length(conditions))) {
        a_rows <- which(v$condition == conditions[i])
        b_rows <- which(v$condition == conditions[j])

        for (ai in a_rows) for (bi in b_rows) {
          a <- key[ai]; b <- key[bi]
          relation <-
            if (identical(a, b)) "identical"
            else if (startsWith(b, a)) paste0(conditions[i], " covers ", conditions[j])
            else if (startsWith(a, b)) paste0(conditions[j], " covers ", conditions[i])
            else next

          # The covering side's exclusions decide whether it really claims
          # the shorter-matched code. For "identical", either side excluding
          # it settles the pair.
          settled <-
            if (relation == "identical") {
              excluded_by_own_list(conditions[i], vocabulary, b) ||
                excluded_by_own_list(conditions[j], vocabulary, a)
            } else if (startsWith(b, a)) {
              excluded_by_own_list(conditions[i], vocabulary, b)
            } else {
              excluded_by_own_list(conditions[j], vocabulary, a)
            }
          if (settled) next

          found[[length(found) + 1L]] <- data.frame(
            vocab_id = vocabulary,
            condition_a = conditions[i], code_a = v$code[ai],
            condition_b = conditions[j], code_b = v$code[bi],
            relation = relation, stringsAsFactors = FALSE)
        }
      }
    }
  }

  out <- if (length(found)) do.call(rbind, found) else
    data.frame(vocab_id = character(0), condition_a = character(0),
               code_a = character(0), condition_b = character(0),
               code_b = character(0), relation = character(0),
               stringsAsFactors = FALSE)
  rownames(out) <- NULL

  if (verbose) {
    if (!nrow(out)) {
      message("No overlapping codes: every condition is disjoint.")
    } else {
      pairs <- unique(paste(out$condition_a, out$condition_b))
      message(nrow(out), " overlapping code(s) across ", length(pairs),
              " condition pair(s):")
      for (i in seq_len(nrow(out))) {
        message("  ", out$vocab_id[i], "  ", out$code_a[i],
                if (out$relation[i] == "identical") " = " else " > ",
                out$code_b[i], "   ", out$relation[i])
      }
      message("\nNot necessarily wrong - Prior's own lists overlap. ",
              "But one record should create two conditions only on purpose.")
    }
  }
  out
}


# 2. What does this code belong to ----

#' Which conditions would this code be counted as?
#'
#' The question you want answered when a prevalence looks too high. Takes a
#' code as it appears in the register - full length, and with the Danish D on
#' an ICD-10 code if that is how your data holds it.
#'
#' Each code is matched against one vocabulary only. ATC and ICD-10 share
#' letters (ATC C is the cardiovascular system, ICD-10 C is cancer), so
#' matching against both would report the ACE inhibitor `C09AA02` as counting
#' towards cancer through ICD-10 `C09`. With `vocab = NULL` the vocabulary is
#' read from the code's shape:
#' * ATC: a letter, two digits and a letter (`C02CA01`, `N02B`).
#' * ICD-10: after dropping dots and a Danish `D`, a letter followed by digits
#'   (`DJ450`, `J45.0`, `E11`).
#'
#' A three-character code such as `C09` fits both (an ATC group and an
#' ICD-10 category). It is read as ICD-10, which is how a register would hold
#' it, and a message says so; pass `vocab = "ATC"` to look it up as an ATC
#' group instead.
#'
#' @param code One or more codes, e.g. `"C02CA01"` or `"DJ450"`.
#' @param codes A code list; see [mb_codelist()].
#' @param vocab `NULL` (default) to tell ATC from ICD-10 by the shape of each
#'   code, or `"ATC"` / `"ICD10"` to look every code up in that vocabulary.
#' @return A data frame of the matching rows: `query`, `condition`, `vocab_id`,
#'   `code`, `exclude`. Empty if the code belongs to nothing.
#' @examples
#' # Which conditions would this code count towards? Hypertension's C02C
#' # matches it, but hypertension's exclude row C02CA (exclude = TRUE) takes
#' # it out again, so it counts towards prostate only.
#' mb_lookup("C02CA01")
#'
#' # A statin is dyslipidemia only, not ICD-10 C10 (a cancer code)
#' mb_lookup("C10AA01")
#'
#' # A diagnosis as the Danish register holds it
#' mb_lookup("DE119")
#' @export
mb_lookup <- function(code, codes = mb_codelist(), vocab = NULL) {

  if (!is.null(vocab)) {
    vocab <- toupper(vocab)
    if (length(vocab) != 1L || !vocab %in% c("ATC", "ICD10")) {
      stop("`vocab` must be NULL, \"ATC\" or \"ICD10\".", call. = FALSE)
    }
  }

  # A data frame is a finished code list (overlaps already settled by the
  # mb_codelist() call that made it), so it is not resolved a second time.
  codes <- mb_codelist_for_qa(codes, resolve_overlaps = !is.data.frame(codes),
                              validate = FALSE)
  query <- toupper(gsub("[[:space:].]", "", as.character(code)))
  query_vocab <- if (is.null(vocab)) mb_code_vocab(query) else
    rep(vocab, length(query))

  # Letter-digit-digit (C09, A10) is both an ATC group and an ICD-10
  # category. It is read as ICD-10, and an empty or cancer-only answer for
  # "C09" would otherwise look like "this drug group belongs to nothing".
  ambiguous <- if (is.null(vocab)) query[grepl("^[A-Z][0-9]{2}$", query)] else
    character(0)
  if (length(ambiguous)) {
    message("Read as ICD-10: ", paste(ambiguous, collapse = ", "),
            ". A code of this shape is also an ATC group; pass ",
            "vocab = \"ATC\" to look it up as one.")
  }

  unread <- query[is.na(query_vocab)]
  if (length(unread)) {
    message("Not read as an ATC or ICD-10 code, so not looked up: ",
            paste(unread, collapse = ", "),
            ". Pass vocab = \"ATC\" or vocab = \"ICD10\" to look it up anyway.")
  }

  hits <- lapply(seq_along(query), function(k) {
    q <- query[k]
    if (is.na(query_vocab[k])) return(NULL)
    if (query_vocab[k] == "ATC") {
      matched_rows <- codes$vocab_id == "ATC" & startsWith(q, codes$code)
    } else {
      # ICD-10 is compared in WHO form on both sides so DJ450 finds a list that
      # says J45, and a list that says DJ45 finds it too.
      matched_rows <- codes$vocab_id == "ICD10" &
        startsWith(mb_normalize_icd10(q), mb_normalize_icd10(codes$code))
    }

    matched <- codes[matched_rows, c("condition", "vocab_id", "code", "exclude"),
                     drop = FALSE]
    if (!nrow(matched)) return(NULL)
    cbind(query = q, matched, stringsAsFactors = FALSE)
  })

  hits <- hits[!vapply(hits, is.null, logical(1))]
  out <- if (length(hits)) do.call(rbind, hits) else
    data.frame(query = character(0), condition = character(0),
               vocab_id = character(0), code = character(0),
               exclude = logical(0), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}


#' Tell an ATC code from an ICD-10 code by its shape
#'
#' ATC: letter, digit, digit, letter (then anything), i.e. level 3 or deeper.
#' ICD-10: after mb_normalize_icd10() drops dots and a Danish D, a letter
#' followed by a digit. A bare letter-digit-digit code fits both and is read
#' as ICD-10 (see mb_lookup()). Anything else is NA.
#' @param x Codes, already upper case with spaces and dots removed.
#' @return "ATC", "ICD10" or NA for each code.
#' @keywords internal
mb_code_vocab <- function(x) {
  out <- rep(NA_character_, length(x))
  is_atc <- grepl("^[A-Z][0-9]{2}[A-Z]", x)
  is_icd <- !is_atc & grepl("^[A-Z][0-9]", mb_normalize_icd10(x))
  out[is_atc] <- "ATC"
  out[is_icd] <- "ICD10"
  out
}
