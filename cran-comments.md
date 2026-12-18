## Submission

This is a new submission. It replaces dimcontrast 0.10.0, which was
uploaded on 18 December 2026 and is still in the incoming queue. Version
0.10.1 puts the arguments of select_relations() in the order used by
compare_widths(), adds input checks, corrects the treatment of ties and of
a single site and revises the documentation; NEWS.md lists the changes.
Please disregard 0.10.0.

## Test environments

* Windows 11 x64, R 4.6.1
* Windows 11 x64, R 4.5.3

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE

  New submission. Clopper, Ramdas and Waudby, which may be reported as
  possibly misspelled in DESCRIPTION, are surnames of cited authors.

## Remarks

* The confidence limits adapt the method of Waudby-Smith and Ramdas (2024)
  and, in one function, use the limits of Clopper and Pearson (1934). Both
  are cited in DESCRIPTION. The calculation of compatible directions and
  tolerance ranges is derived in the vignettes; it has no published
  reference yet.
* `inst/extdata/medical-contrasts.csv` holds aggregate statistics computed
  by the maintainer from public data. It contains no individual records.
  `inst/extdata/provenance.txt` lists the sources, with the licences of the
  PhysioNet and UCI data.
* All examples run. Together they take less than one second.
