# Run Rscript --vanilla dev/check.R from the package root.
# The optional argument "site" also builds the local pkgdown site.
stopifnot(file.exists("DESCRIPTION"), read.dcf("DESCRIPTION")[1, "Package"] == "dimcontrast")
options(repos = c(CRAN = "https://cran.r-project.org"))
site <- "site" %in% commandArgs(trailingOnly = TRUE)
need <- c("devtools", "roxygen2", "testthat", "rmarkdown", "knitr",
          if (site) "pkgdown")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
if (!rmarkdown::pandoc_available()) stop("Pandoc is required for the vignettes.")
stamp <- format(Sys.time(), "%Y%m%d-%H%M%S")
out <- file.path("dev", "checks", stamp)
stopifnot(dir.create(out, recursive = TRUE))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
ver <- read.dcf("DESCRIPTION")[1, "RoxygenNote"]
if (as.character(packageVersion("roxygen2")) == ver) {
  roxygen2::roxygenise(".")
} else {
  message("Using the committed Rd files. Regenerate them with roxygen2 ", ver, ".")
}
t <- devtools::test(".", reporter = "summary", stop_on_failure = TRUE,
                    stop_on_warning = TRUE)
tests <- as.data.frame(t)
stopifnot(nrow(tests) > 0, !any(tests$skipped), !any(tests$error),
          all(tests$passed == tests$nb), !any(tests$failed > 0))
write.csv(tests[c("file", "test", "passed", "skipped", "error", "warning", "failed")],
          file.path(out, "tests.csv"), row.names = FALSE)
checked <- devtools::check(".", document = FALSE, check_dir = out, error_on = "never")
counts <- c(errors = length(checked$errors), warnings = length(checked$warnings),
            notes = length(checked$notes))
write.csv(as.data.frame(as.list(counts)), file.path(out, "counts.csv"), row.names = FALSE)
print(counts)
stopifnot(all(counts == 0L))
if (site) pkgdown::build_site(".", preview = FALSE, devel = FALSE)
cat("Validation directory", out, "\n")
