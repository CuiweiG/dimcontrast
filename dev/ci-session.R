# Record check inputs without exposing environment variables or credentials.
track <- Sys.getenv("TRACK")
cat("R track", track, "\nCommit", Sys.getenv("GITHUB_SHA"), "\n")
if (track == "devel") stopifnot(grepl("development|unstable", R.version.string, ignore.case = TRUE))
deps <- c("knitr", "rmarkdown", "testthat", "V8")
for (pkg in deps) {
  stopifnot(requireNamespace(pkg, quietly = TRUE))
  cat(pkg, as.character(packageVersion(pkg)), "\n")
}
stopifnot(rmarkdown::pandoc_available(), nzchar(Sys.which("pdflatex")))
if (.Platform$OS.type == "unix") {
  stopifnot(nzchar(Sys.which("tidy")))
  version <- system2("tidy", "-version", stdout = TRUE, stderr = TRUE)
  cat(version, sep = "\n")
  stopifnot(any(grepl("[5-9]\\.[0-9]+\\.[0-9]+", version)))
}
print(sessionInfo())
