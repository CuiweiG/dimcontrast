# Working on dimcontrast

Start in the package root. R 4.5.3 and roxygen2 7.3.3 were used to generate
the documentation. The installed package imports only graphics, stats and
utils. The test suite and vignettes use the suggested packages. Development
additionally
requires devtools, roxygen2, Pandoc and, for the website, pkgdown. The PDF
reference manual requires a working TeX distribution.

```sh
Rscript --vanilla dev/check.R
R CMD Rd2pdf --no-preview --output=dev/reference.pdf .
```

Use `Rscript --vanilla dev/check.R site` to include the local documentation
site. The checker stores each run under dev/checks. It stops for skipped
tests, warnings, errors or notes. If an external time service fails, retain
the log and repeat the default check after it recovers. Run a separate
`R CMD check --as-cran` on the generated source archive before submission.
The incoming check may identify the first submission.

Run `Rscript --vanilla dev/medical.R` with the package installed for an
offline example. Its optional first argument is the library containing
dimcontrast. It reads only the aggregate table shipped with the package.

When changing a statistical method, state the target, tie convention,
independence unit and scope of simultaneous coverage. Include a failing
example for the previous implementation, a boundary case, and a comparison
with a direct solution on small inputs. Document public interfaces with
roxygen2 and use testthat. Record user-visible changes in NEWS.md.

Do not include individual medical data, fitted predictions or credentials
in commits, issues, test fixtures or logs. The two workflows check the
package and build a downloadable site. Neither publishes a release.

## Checking a single archive across platforms

The Package checks workflow builds one archive on Linux and verifies its
SHA-256 digest before running the complete R CMD check on each runner.
The matrix covers the current R release on Linux, Windows and macOS, plus
R-devel and the previous release series on Linux. All suggested packages
are required. PDF and HTML reference manuals, examples, tests and vignette
rebuilding are checked. HTML validation uses a recent HTML Tidy on Unix.
The separate site workflow retains the rendered pkgdown site as a build
artefact. It does not deploy a website.

For a local reproduction in an empty directory, copy in the source archive
and the dev folder. Use a complete R installation with Pandoc, TeX, V8,
the packages listed in DESCRIPTION and a current HTML Tidy on Unix.

```sh
R CMD check --as-cran --run-donttest dimcontrast_*.tar.gz
Rscript --vanilla dev/ci-verify.R dimcontrast.Rcheck
Rscript --vanilla dev/medical.R dimcontrast.Rcheck
```

The log verifier rejects skipped tests and any warning or error. It accepts
a single note only when the incoming report identifies a new submission and,
at most, lists the surnames cited in DESCRIPTION as possibly misspelled. A
green check with this informational note must still be reported as one
note. A missing verification tool or service
requires an investigation and a fresh run. Inspect 00check.log and retain
testthat.Rout, the version record and the source digest from each job.
