# An incoming check may flag the first submission and the surnames cited
# in DESCRIPTION. Reject all other notes.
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
  surname <- "^(Clopper|Ramdas|Waudby) \\([0-9:, ]+\\)$"
  why <- why[why != "Possibly misspelled words in DESCRIPTION:" & !grepl(surname, why)]
  if (!identical(why, "New submission")) stop("Unresolved incoming note. Review 00check.log.")
} else if (!identical(status, "Status: OK")) {
  stop("Unresolved check findings. Review 00check.log.")
}
cat(status, "\n", grep("^\\[ FAIL ", test, value = TRUE), "\n")
