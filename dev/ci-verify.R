# An incoming check may flag a new submission, an update within a week of
# the last release, the version number of a development snapshot and the
# surnames cited in DESCRIPTION. Reject all other notes.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
log <- readLines(file.path(root, "00check.log"), warn = FALSE)
test <- readLines(file.path(root, "tests", "testthat.Rout"), warn = FALSE)
stopifnot(any(grepl("^\\[ FAIL 0 \\| WARN 0 \\| SKIP 0 \\| PASS [1-9][0-9]* \\]", test)))
has_ok <- function(what) {
  any(startsWith(log, paste("* checking", what, "...")) & endsWith(log, "OK"))
}
stopifnot(has_ok("PDF version of manual"), has_ok("HTML version of manual"),
          has_ok("re-building of vignette outputs"), has_ok("examples"))
status <- grep("^Status:", log, value = TRUE)
if (identical(status, "Status: 1 NOTE")) {
  i <- grep("^\\* checking CRAN incoming feasibility .*NOTE$", log)
  stopifnot(length(i) == 1L)
  end <- min(which(seq_along(log) > i & startsWith(log, "* checking")))
  why <- trimws(log[seq.int(i + 1L, end - 1L)])
  why <- why[nzchar(why) & !startsWith(why, "Maintainer:")]
  known <- c("New submission", "Possibly misspelled words in DESCRIPTION:")
  surname <- "^(Clopper|Ramdas|Waudby) \\([0-9:, ]+\\)$"
  snapshot <- "^Version contains large components \\([0-9.]+\\.9[0-9]{3}\\)$"
  recent <- "^Days since last update: [0-6]$"
  why <- why[!why %in% known & !grepl(surname, why) &
               !grepl(snapshot, why) & !grepl(recent, why)]
  if (length(why)) stop("Unexpected incoming note; see 00check.log.")
} else if (!identical(status, "Status: OK")) {
  stop("R CMD check reported problems; see 00check.log.")
}
cat(status, "\n", grep("^\\[ FAIL ", test, value = TRUE), "\n")
