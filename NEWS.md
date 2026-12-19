# dimcontrast (development version)

* The `plot()` method for `compare_widths()` results names the decision in
  a strip above the bars, so the tolerances at which it is withheld can be
  read off directly. Bars that continue past an edge of the plot end in an
  arrowhead. The default colours now come from the Okabe-Ito palette,
  which remains distinguishable under the common forms of colour
  blindness. The title starts at the left end of the axis. The method
  draws its own axes, so `axes`, `ylim` and `type` given through `...` are
  ignored.
* `common_expansion()` now says what every element of `frontiers` must
  share when it rejects them.
* `margin` is described in the same words wherever it is a tolerance, and
  the package help page defines the menu of candidates.
* The package help page and the introductory vignette no longer list the
  tolerance among the conditions for the confidence limits, which do not
  depend on it, and add `alpha` to those conditions. They also state what
  the limits concern when units differ in distribution.

# dimcontrast 0.10.1

First release on CRAN.

## Breaking changes

* `select_relations()` now takes the reduced scores before the reference
  scores, in the order used by `compare_widths()`. Calls that pass these
  two arguments by position must swap them.
* `prediction_gain()`, `replacement_gain()` and `select_relations()` now
  check names as `compare_widths()` does: if any input is named, all must
  carry the same unique names in the same order. Scores named in a
  different order therefore give an error instead of a mispaired result.
  Scores from `predict()` are usually named, so give the outcome the same
  names or drop them with `unname()`.
* `replacement_bounds()` and `replacement_gain()` accept at most 41
  anchors, since their cost grows with the cube of that number.

## Bug fixes and improvements

* `paired_width_error()` checks that task names agree.
* `replacement_gain()` computes the size of the family in double
  precision, so a very large `paths` no longer overflows, and it stops if
  that size is not finite.
* The normal method of `prediction_gain()` and `replacement_gain()` warns
  when the paired differences are nearly constant within each class that
  carries weight, not only when they are exactly constant.
* `select_relations()` accepts a data frame of expanded scores. A loss
  within 1e-12 of the smallest now counts as tied when each rival and
  `standard` are chosen, and the intersection test allows the same 1e-12
  for rounding.
* With a single site, `common_expansion()` reports the tighter of its two
  sets of threshold limits in both rows.
* `relation_gain()` accepts numbers or factors in `sites` and `contexts`
  and compares all identifiers as text, with numbers written out in full,
  so that `100000` and `100000L` match. Missing or blank labels in
  `evidence` are reported as such.
* Several error messages now name the argument at fault. Duplicated,
  missing or blank names are reported separately from names that differ,
  and every function states the same condition on `alpha`.
* Printed results give the family error probability in full and use the
  singular for a single population. Printed regions state that their count
  of one-sided comparisons is that of the whole simultaneous family.

## Documentation

* The help pages, README and vignettes now state that the limits are
  conditional on the observed class labels: only the positive-class weight
  is fixed in advance, and the weight of each record depends on the number
  of records in its class.
* `paired_region()` states which mean its limits concern and how to
  target the mean over records.
* The replacement vignette uses an example in which a mixture beats the
  candidate. The medical vignette reports that the limits allowing for
  survey groups are too wide to settle the transfer question.
* `inst/extdata/provenance.txt` defines the survey groups behind
  `group_lower` and `group_upper`, gives the licence of the PhysioNet data,
  links both licences and adds the citation for PhysioNet.

# dimcontrast 0.10.0

First public version, released on GitHub only.

* `compare_widths()` compares a reduced, a reference and one or more
  expanded scores on the same held-out records. It reports every direction
  (reduce, retain or expand) compatible with a stated loss tolerance.
  Its `plot()` method shows the tolerances at which each direction remains
  compatible. `prediction_gain()` gives one paired contrast.
* `width_set()` and `width_frontier()` turn simultaneous loss contrasts into
  compatible directions and switching tolerances. `common_expansion()`,
  `width_decision()`, `width_window()` and `relation_gain()` combine sites.
* `select_relations()`, `replacement_gain()`, `replacement_bounds()` and
  `gain_geometry()` test an added block against mixtures of rival rules.
* `paired_region()`, `risk_region()`, `restrict_region()`, `family_gap()`
  and `decide_dimension()` compare families of candidates across
  populations.
* `paired_width_error()` bounds the difference in wrong choices between two
  policies. `refinement_risk()` compares conditional uncertainty and optimal
  squared loss on nested partitions.
