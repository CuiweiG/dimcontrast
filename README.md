# dimcontrast

[![R-CMD-check](https://github.com/CuiweiG/dimcontrast/actions/workflows/check.yaml/badge.svg)](https://github.com/CuiweiG/dimcontrast/actions/workflows/check.yaml)

Should a prediction rule use fewer features, keep the ones it has, or use
more? **dimcontrast** answers from held-out data. It compares frozen scores
on the same evaluation records, attaches simultaneous confidence limits
that hold at the sample size in hand, and reports every direction (reduce,
retain or expand) that the limits still allow. When the data cannot settle
the question, it says so.

## Installation

```r
install.packages("dimcontrast")
```

The development version is on GitHub.

```r
# install.packages("remotes")
remotes::install_github("CuiweiG/dimcontrast")
```

## A first comparison

Fit the rules on training data and freeze them. Score a held-out sample.
Choose the acceptable increase in loss before looking at its outcomes.

```r
library(dimcontrast)

set.seed(2026)
make <- function(n) {
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  x4 <- rnorm(n)
  p <- plogis(-0.4 + 0.9 * x1 + 0.6 * x2 + 0.8 * x1 * x2)
  data.frame(y = rbinom(n, 1, p), x1, x2, x3, x4)
}
train <- make(4000)
test <- make(4000)
fits <- list(
  R = glm(y ~ x1, binomial, train),
  B = glm(y ~ x1 + x2, binomial, train),
  pair = glm(y ~ x1 * x2, binomial, train),
  noise = glm(y ~ x1 + x2 + x3 + x4, binomial, train)
)
score <- function(fit) unname(predict(fit, newdata = test, type = "response"))
s <- sapply(fits, score)

compare_widths(test$y, reduced = s[, "R"], reference = s[, "B"],
               expanded = s[, c("pair", "noise")], margin = 0.01)
#> Held-out width comparison on 4000 records (4000 independent units with positive weight)
#> Tolerance 0.01, family error 0.05 over 5 two-sided contrasts
#>
#> Decision    withhold
#> Compatible  retain, expand
#> Empirical   expand
#>
#> Class-weighted Brier loss
#>      R      B   pair  noise
#> 0.2253 0.2070 0.1950 0.2071
#>
#> Switching tolerances with simultaneous limits
#>  threshold estimate  lower  upper
#>  expansion   0.0120 0.0064 0.0180
#>  reduction   0.0303 0.0219 0.0385
```

The rule prefers the simplest adequate score. Reduce if the reduced score
is within the tolerance of the smallest loss, otherwise retain the
reference if it is, otherwise expand. Here the expansion with the product
term has the smallest observed loss. Its advantage over the reference is
estimated at 0.012 with limits from 0.0064 to 0.018, so at a tolerance of
0.01 both retaining and expanding remain compatible and no decision is
made. At 0.005 the same data support expansion.

## What the limits assume

* Evaluation units are independent, and none was used to fit or tune a
  rule.
* Losses lie between zero and one.
* Class weights, clusters, the tolerance and the number of comparisons
  are fixed before the evaluation outcomes are seen.

Under these conditions all contrasts lie inside their limits at once with
probability at least one minus the family error. No large-sample
approximation is involved, and units need not share a distribution. The
construction adapts the betting approach of Waudby-Smith and Ramdas (2024)
to a fixed sample with unequal weights. The limits are wider than
normal-theory intervals. `vignette("dimcontrast")` shows how much wider,
and a case in which the normal interval misses far more often than its
nominal rate. With a few hundred records expect the answer to be
withheld. That is the intended behaviour.

## Choose the question

| Question | Function |
| --- | --- |
| Which direction do held-out scores support? | `compare_widths()` |
| How large is one paired gain in Brier loss? | `prediction_gain()` |
| Which directions fit a set of loss contrasts? | `width_set()` |
| At which tolerances does the answer change? | `width_frontier()` |
| Does one expansion hold at every site? | `common_expansion()` |
| Do several sites agree on a direction? | `width_decision()`, `width_window()` |
| Does an added block help in every context? | `relation_gain()` |
| Which added blocks deserve an independent test? | `select_relations()` |
| Can a mixture of rivals replace an expansion? | `replacement_gain()`, `replacement_bounds()`, `gain_geometry()` |
| Which family of candidates is best across populations? | `paired_region()`, `risk_region()`, `restrict_region()`, `family_gap()`, `decide_dimension()` |
| Which of two policies makes fewer wrong choices? | `paired_width_error()` |
| Does refining a partition lower the optimal loss? | `refinement_risk()` |

`compare_widths()`, `prediction_gain()`, `select_relations()` and
`replacement_gain()` take a binary outcome and use a class-weighted Brier
loss, with equal class weights by default.
`paired_region()` accepts any matrix of losses between zero and one.
`plot()` on the result of `compare_widths()` draws the tolerances at which
each direction remains compatible.

## Related packages

[MCS](https://CRAN.R-project.org/package=MCS) implements the model
confidence set of Hansen, Lunde and Nason (2011) with bootstrap tests of
equal predictive ability.
[seqcomp](https://CRAN.R-project.org/package=seqcomp) and
[seqbench](https://CRAN.R-project.org/package=seqbench) compare forecasters
or algorithms sequentially with anytime-valid confidence sequences.
**dimcontrast** answers a different question. The evaluation sample is
fixed, the candidates are ordered by size, and the result is a direction
together with the tolerances at which it holds.

## Vignettes

* `vignette("dimcontrast")` is the introduction.
* `vignette("medical-widths")` works through aggregate results from
  hospital and survey data. It needs no download.
* `vignette("directions")` compares families of candidates across
  populations.
* `vignette("tolerance")` and `vignette("replacement")` give the
  mathematics behind the tolerance ranges and the mixture bounds.

## Before analysing a medical study

The target is conditional on the submitted rules and the named populations.
Do not tune on the evaluation outcomes. Do not count beats, visits or cells
from one person as independent units. Pass the person as `cluster` instead.
A stratified case-control sample measures the loss under the stated class
weights and says nothing about calibration at another prevalence. A
decision from this package is a statistical statement under the conditions
above. It is not evidence of clinical benefit.

## Citation

Use `citation("dimcontrast")`. The confidence limits adapt the betting
method of

Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded random
variables by betting. *Journal of the Royal Statistical Society Series B*,
86(1), 1-27. <https://doi.org/10.1093/jrsssb/qkad009>

## Licence

MIT. See `LICENSE`.
