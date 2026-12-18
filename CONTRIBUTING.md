# Working on dimcontrast

Work from the package root. The documentation was generated with R 4.5.3
and roxygen2 7.3.3. The installed package imports only graphics, stats and
utils; the tests and vignettes also use the suggested packages.
Development further requires devtools, roxygen2 and Pandoc, and pkgdown
for the website. The PDF reference manual needs a working TeX
distribution.

```sh
Rscript --vanilla dev/check.R
R CMD Rd2pdf --no-preview --output=dev/reference.pdf .
```

`Rscript --vanilla dev/check.R site` also builds the local documentation
site. The checker stores each run under dev/checks and stops on skipped
tests, warnings, errors or notes. If the check cannot verify the current
time, run it again later. Before submission, run a separate
`R CMD check --as-cran` on the generated source archive; the incoming
check may report the first submission as a note.

With the package installed, `Rscript --vanilla dev/medical.R` runs an
offline example. Its optional first argument is the library that contains
dimcontrast, and it reads only the aggregate table shipped with the
package.

A change to a statistical method should state the target, the convention
for ties, the independent unit and the scope of simultaneous coverage. It
should come with an example on which the previous implementation fails, a
boundary case and a comparison with a direct solution on small inputs.
Public functions are documented with roxygen2 and tested with testthat,
and user-visible changes are recorded in NEWS.md.

Individual medical data, fitted predictions and credentials must never
appear in commits, issues, test fixtures or logs. Of the two workflows,
one checks the package and the other builds the pkgdown site, which it
publishes to GitHub Pages from main; neither publishes a release.

## Checking a single archive across platforms

The Package checks workflow builds one archive on Linux and verifies its
SHA-256 digest before running the complete R CMD check on each runner.
The matrix covers the current R release on Linux, Windows and macOS, plus
R-devel and the previous release series on Linux. All suggested packages
are required. The PDF and HTML reference manuals, examples, tests and the
rebuilding of vignettes are checked, and HTML is validated with a recent
HTML Tidy on Unix. The separate site workflow builds the pkgdown site for
every pull request and every push to main, keeps it as a build artefact
for seven days and, on main, publishes it to GitHub Pages.

To reproduce a run locally, copy the source archive and the dev folder
into an empty directory. A complete R installation is needed, with Pandoc,
TeX, V8, the packages listed in DESCRIPTION and, on Unix, a current HTML
Tidy.

```sh
R CMD check --as-cran --run-donttest dimcontrast_*.tar.gz
Rscript --vanilla dev/ci-verify.R dimcontrast.Rcheck
Rscript --vanilla dev/medical.R dimcontrast.Rcheck
```

The log verifier fails on skipped tests, warnings and errors, and on any
note other than the incoming one. That note may flag a new submission, an
update within a week of the last release, the development version number
between releases and the surnames cited in DESCRIPTION as possibly
misspelled. Each job uploads 00check.log, testthat.Rout, the session
information and the source digest, and GitHub keeps them for seven days.
