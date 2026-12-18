## Submission

This is a new submission.

## Test environments

* Windows 11 x64, R 4.6.1
* Windows 11 x64, R 4.5.3

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE

  New submission. The words reported as possibly misspelled in DESCRIPTION
  (Clopper, Ramdas, Waudby) are the surnames of cited authors.

## Remarks

* The confidence limits adapt the method of Waudby-Smith and Ramdas (2024)
  and, in one function, use the limits of Clopper and Pearson (1934). Both
  are cited in DESCRIPTION. The calculation of compatible directions and
  tolerance ranges is derived in the vignettes. It has no published
  reference yet.
* `inst/extdata/medical-contrasts.csv` holds aggregate statistics computed
  by the maintainer from public data. It contains no individual records.
  The sources are listed in `inst/extdata/provenance.txt`.
* All examples run. Together they take less than one second.
