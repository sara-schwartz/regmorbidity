# .............................................................................
# run.R - the shared per-condition driver
#
# PURPOSE
#   Both mb_extract_medication() and mb_extract_diagnosis() do the same thing around
#   the edges: loop over conditions, skip what is already on disk, time each
#   one, catch a failure without losing the rest, and build a summary row. Only
#   the work in the middle differs. That loop lives here once.
#
# INPUT   a vector of conditions and a worker function
# OUTPUT  a named list of results and a summary data frame
#
# WHY A DRIVER RATHER THAN TWO LOOPS
#   The resume behaviour is the part most likely to be got subtly wrong, and it
#   is the part whose failure is least visible - a run that silently skips a
#   condition looks exactly like a run that finished. One implementation, one
#   set of tests.
#
# CONTENTS
#   1. The driver
# .............................................................................


# 1. The driver ----

#' Run a worker over many conditions, checkpointing each to disk
#'
#' @param conditions Character vector of condition names.
#' @param worker A function of one argument (the condition name) returning a
#'   list with at least `data`, plus any fields to record in the summary. It may
#'   also return `extra`, a named list of side objects; each is written as
#'   `<condition><name>.rds`.
#' @param outdir Directory for one `.rds` per condition. `NULL` = keep results
#'   in memory and write nothing.
#' @param resume Skip conditions whose `.rds` already exists.
#' @param verbose Print progress.
#' @param unit Word for the progress line, e.g. "dispensings" or "diagnoses".
#' @param source `"medication"` or `"diagnosis"`: which half this run writes.
#'   Used to refuse an `outdir` that already holds the other half's files;
#'   see [mb_check_outdir_source()]. `NULL` skips that check.
#' @return A list with `results` (named, `NULL` entries where written to disk)
#'   and `summary` (one row per condition).
#' @keywords internal
mb_run_conditions <- function(conditions, worker, outdir = NULL, resume = TRUE,
                              verbose = TRUE, unit = "records",
                              source = NULL) {

  mb_check_outdir_source(outdir, conditions, source)

  summaries <- vector("list", length(conditions))
  results   <- vector("list", length(conditions))
  names(results) <- conditions

  for (i in seq_along(conditions)) {
    condition <- conditions[i]
    out_file  <- if (is.null(outdir)) NA_character_ else
      file.path(outdir, paste0(condition, ".rds"))

    if (!is.null(outdir) && resume && file.exists(out_file)) {
      if (verbose) {
        message("[", i, "/", length(conditions), "] ", condition,
                " - already done, skipping")
      }
      summaries[[i]] <- mb_summary_row(condition, status = "skipped",
                                       file = out_file)
      next
    }

    if (verbose) message("[", i, "/", length(conditions), "] ", condition, " ...")
    started_at <- Sys.time()

    # try() rather than letting it propagate: on a run of forty conditions
    # taking hours, one bad code list must not throw away the rest.
    outcome <- try(worker(condition), silent = TRUE)

    elapsed_secs <- as.numeric(difftime(Sys.time(), started_at, units = "secs"))

    if (inherits(outcome, "try-error")) {
      msg <- conditionMessage(attr(outcome, "condition"))
      warning("Condition '", condition, "' failed: ", msg, call. = FALSE)
      summaries[[i]] <- mb_summary_row(condition, status = "error",
                                       file = out_file, seconds = elapsed_secs,
                                       message = msg)
      next
    }

    if (!is.null(outdir)) {
      saveRDS(outcome$data, out_file)
      for (nm in names(outcome$extra)) {
        if (!is.null(outcome$extra[[nm]])) {
          saveRDS(outcome$extra[[nm]],
                  file.path(outdir, paste0(condition, nm, ".rds")))
        }
      }
    } else {
      results[[i]] <- outcome$data
    }

    # Only the fields the worker actually supplied; the rest stay NA. The four
    # the driver sets itself are excluded, because a worker returning one of
    # them would otherwise fail with "matched by multiple actual arguments",
    # which says nothing about what is wrong.
    ours <- c("condition", "status", "file", "seconds")
    summary_fields <- outcome[setdiff(intersect(names(outcome),
                                                names(formals(mb_summary_row))),
                                      ours)]
    summaries[[i]] <- do.call(mb_summary_row, c(
      list(condition = condition, status = "done", file = out_file,
           seconds = elapsed_secs),
      summary_fields))

    if (verbose) {
      message("    ", format(outcome$n_persons, big.mark = ","),
              " persons from ", format(outcome$n_rows, big.mark = ","),
              " ", unit, " (", round(elapsed_secs), "s)")
    }
  }

  summary <- do.call(rbind, summaries)
  rownames(summary) <- NULL

  list(results = results, summary = summary)
}


#' Refuse an outdir that already holds the other half's results
#'
#' The diagnosis and medication halves use the same condition keys, so both
#' write `<condition>.rds`. Pointed at one folder, the second extractor would
#' either skip every shared condition (resume, which looks exactly like a
#' normal resume) and keep the first half's rows as its own, or overwrite
#' them. Either way one half is silently lost.
#'
#' Checked once, before anything runs, so a mistake costs nothing. The
#' `source` column of each existing file says which half wrote it. An empty
#' file has no rows to read that from and is let through; a folder of the
#' wrong half almost always contains a non-empty file, which is enough to
#' stop the run. Each file is read once and discarded, which on DST takes
#' seconds against an extract that takes hours.
#'
#' Sequential and batch medication output both say "medication", so they may
#' share a folder, as the tests show they can.
#' @keywords internal
mb_check_outdir_source <- function(outdir, conditions, source) {
  if (is.null(outdir) || is.null(source) || !dir.exists(outdir)) {
    return(invisible(NULL))
  }

  files <- file.path(outdir, paste0(conditions, ".rds"))
  files <- files[file.exists(files)]

  for (f in files) {
    existing <- readRDS(f)
    found <- if (is.data.frame(existing) && "source" %in% names(existing)) {
      unique(existing$source)
    } else {
      character(0)
    }
    found <- found[!is.na(found)]
    wrong <- setdiff(found, source)
    if (length(wrong)) {
      stop("outdir '", outdir, "' already holds ", wrong[1], " results (",
           basename(f), " has source = \"", wrong[1], "\"), but this run ",
           "writes ", source, " results.\n",
           "The diagnosis and medication extractors write files with the ",
           "same names, so this run would skip or overwrite them, and the ",
           "merge would treat one half as the other.\n",
           "Fix: give each half its own outdir, e.g. outdir = \"data/dx\" ",
           "for diagnoses and outdir = \"data/rx\" for medication.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}


#' Shape the return value the same way for every extract_* function
#' @keywords internal
mb_finish_run <- function(run, outdir, verbose) {
  if (is.null(outdir)) {
    out <- run$results
    attr(out, "summary") <- run$summary
    return(out)
  }
  if (verbose) {
    n_errors <- sum(run$summary$status == "error")
    if (n_errors) {
      message("Finished with ", n_errors, " error(s) - see the summary.")
    }
  }
  invisible(run$summary)
}
