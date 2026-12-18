# dimcontrast 0.10.0

First release on CRAN.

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
