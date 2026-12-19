# dimcontrast <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->
[![Package checks](https://github.com/CuiweiG/dimcontrast/actions/workflows/check.yaml/badge.svg)](https://github.com/CuiweiG/dimcontrast/actions/workflows/check.yaml)
<!-- badges: end -->

**dimcontrast** uses held-out data to decide whether a prediction rule
for a binary outcome should use fewer features, keep its current features
or use more; the number of features a rule uses is its width. It compares
the class-weighted Brier losses of frozen scores on the same evaluation
records and attaches simultaneous confidence limits that hold at the
sample size in hand. The limits adapt the betting method of Waudby-Smith
and Ramdas (2024). The package then reports every direction (reduce,
retain or expand) that the limits still allow. If more than one direction
remains, the decision is withheld.

## Decisions and coverage in repeated samples

<img src="man/figures/README-decisions.png" width="100%" alt="Two line charts. a: share of 2,000 simulated samples per size, from 250 to 64,000 records, in which the chosen direction is wrong: 31% at 250 records and none from 16,000 for a choice from the observed losses alone, none at any size for compare_widths(); a dashed line marks the 5% error bound. b: share of the same samples in which compare_widths() withholds the decision: all of them up to 500 records, 36% at 16,000 and none at 64,000." />

Panel a repeats the example below on new evaluation samples from the same
population, 2,000 at each size. The example compares a reference rule with
two inputs, a reduction to one input and two expansions, which add either
the product of the two inputs or two inputs unrelated to the outcome. In
the population the expansion with the product lowers the loss by 0.013
against the better of the reduction and the reference. The tolerance
(`margin`), the largest increase in loss accepted in exchange for a
simpler rule, is 0.01, so expanding is correct, but only by 0.003, which
makes this a hard example. A choice made from the observed losses alone,
taking the simplest rule within the tolerance of the smallest loss,
pointed the wrong way in 31% of samples of 250 records and in 16% of
samples of 1,000. `compare_widths()` chose a wrong direction in none of
the 18,000 samples, against a bound of 5% marked by the dashed line; a
withheld decision does not count as wrong. Panel b counts the samples in
which it withheld the decision because the limits still allowed more than
one direction: every sample of up to 500 records and 36% of samples of
16,000. It chose expansion in the other 64% of samples of 16,000 records
and in 98% of samples of 32,000.

<img src="man/figures/README-coverage.png" width="100%" alt="Two line charts. c: share of the same samples in which the limits cover all five true contrasts at once: near 100% for the betting limits, 96% to 97% for normal-theory limits with a Bonferroni correction and 82% to 85% for unadjusted normal-theory limits; a dashed line marks the nominal 95%. d: coverage of the true gain against the number of positive records; the betting limits stay near 100%, while normal-theory limits cover 64% at 10 and come near the nominal 95% only from 160." />

Separate 95% intervals do not hold jointly. The five contrasts set the
reduction against the reference and each expansion against both simpler
rules. In panel c, normal-theory intervals, one per contrast, covered all
five at once in only 82% to 85% of the same samples; with a Bonferroni
correction (Dunn, 1961) they reached the nominal level in this example.
Panel d takes a single contrast in which the candidate improves on the
reference for only about one positive record in ten, the hard case from
`vignette("dimcontrast")`. There the normal-theory interval covered the
true gain in 64% of samples with 10 positive records, against a nominal
95%. The betting limits kept their level at every size in both
simulations. Coverage near 100% means that they are conservative here,
and in panel d they were on average 1.7 to 4.5 times as long as the
normal-theory intervals.

Panels a to d use simulated data only. The four rules are logistic
regressions fitted once to 4,000 training records and then held fixed.
At each of nine evaluation sizes, doubling from 250 to 64,000 records,
2,000 samples were drawn, each with its own seed, and the true contrasts
were computed from 100 million further records. The sparse case has
2,000 samples at each of seven sizes, doubling from 10 to 640 positive
records, and each sample holds ten negative records for every positive
one. The reference scores every record 0.1, and the candidate agrees
with it except that each positive record receives 1 with probability
0.1, so the true gain is 0.0405 at every size. Losses are squared
differences between predicted probabilities and outcomes, as in the
Brier (1950) score, averaged within each class and combined with equal
class weights. The betting limits of `compare_widths()` split the family
error probability of 0.05 over the five contrasts by the Bonferroni
inequality, as do the corrected normal-theory limits in panel c. The
normal-theory limits are the stratified normal intervals of
`prediction_gain(method = "normal")`. The shaded bands are 95% Wilson
(1927) intervals for the simulated proportions.
[`dev/figures.R`](https://github.com/CuiweiG/dimcontrast/blob/main/dev/figures.R)
produced the counts with R 4.6.1 (R Core Team, 2026) and dimcontrast
0.10.1.9000 and drew the figures with ggplot2 (Wickham, 2016) and
patchwork (Pedersen, 2025); the counts and the population losses are
stored beside it in `dev/`.

## Installation

The package is not yet on CRAN. Install it from GitHub:

```r
# install.packages("remotes")
remotes::install_github("CuiweiG/dimcontrast")
```

## Usage

Score the same held-out records with each frozen rule, then pass the
outcomes, the scores and the tolerance to `compare_widths()`:

```r
out <- compare_widths(y, reduced = p_small, reference = p_current,
                      expanded = cbind(rich = p_rich), margin = 0.01)
out
plot(out)
```

`y` holds the held-out outcomes, coded 0 and 1, and `p_small`,
`p_current` and `p_rich` the predicted probabilities of the three rules
for the same records, in the same order. `expanded` takes a matrix with
one named column per expansion. `margin` is the tolerance, the largest
increase in loss accepted in exchange for a simpler rule; fix it before
looking at the outcomes. Printing the result shows the decision, the
directions still compatible and the two switching tolerances with
simultaneous limits. The plot shows the range of tolerances over which
each direction remains compatible.

## A first comparison

The simulation below runs as it stands. The outcome depends on two inputs
and their product. Four logistic rules are fitted to a training sample and
scored on a separate held-out sample: the reference `B` uses both inputs,
the reduction `R` drops one, and the expansions add the product (`pair`)
or two inputs unrelated to the outcome (`noise`).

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

out <- compare_widths(test$y, reduced = s[, "R"], reference = s[, "B"],
                      expanded = s[, c("pair", "noise")], margin = 0.01)
out
#> Held-out width comparison on 4000 records (4000 independent units with positive weight)
#> Tolerance 0.01, family error probability 0.05 over 5 two-sided contrasts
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

`compare_widths()` prefers the simplest adequate rule: it reduces if the
loss of the reduced rule is within the tolerance of the smallest loss,
otherwise retains the reference if its loss is, and otherwise expands.
Here the expansion with the product term has the smallest observed loss.
The expansion threshold, the advantage of the best expansion over the
better of the two simpler rules, is estimated at 0.012 with limits from
0.0064 to 0.018. At a tolerance of 0.01 both retaining and expanding
therefore remain compatible, and the decision is withheld. Had the
tolerance been fixed at 0.005 beforehand, the same data would have
supported expansion.

`plot(out)` shows the answer at every tolerance at once:

<img src="man/figures/README-frontier.png" width="100%" alt="Three horizontal bars show the tolerances, from 0 to about 0.05, at which reduce, retain and expand remain compatible; the bar for reduce ends in an arrowhead at the right edge. A strip above them names the decision: expand below 0.0064, withhold from 0.0064 to 0.018, retain up to 0.0219, withhold again up to 0.0385 and reduce above. A dashed line marks the tolerance of 0.01, in the first withhold zone, and diamonds mark the observed switching tolerances, 0.012 and 0.030." />

Each bar covers the tolerances at which one direction remains compatible
with the limits; the bar for reduction has no upper end. Where only one
bar is present the strip names that direction, and where bars overlap it
reads "withhold". The diamonds mark the observed switching tolerances,
0.012 and 0.030.

## What the limits assume

* Evaluation units are independent, and none was used to fit or tune a
  rule.
* Losses lie between zero and one.
* The positive-class weight, clusters, the number of comparisons and the
  family error probability are fixed before the evaluation outcomes are
  seen. The limits are conditional on the observed class labels.

Under these conditions all contrasts lie inside their limits at once with
probability at least one minus the family error probability. No
large-sample approximation is involved. Units need not share a
distribution; if they do not, the limits concern the weighted mean of
their expected losses. The construction adapts the betting approach of
Waudby-Smith and Ramdas (2024) to a fixed sample with unequal weights.

The tolerance does not enter the limits. Every decision that `plot(out)`
shows rests on the same confidence event, so reading all tolerances costs
nothing in error probability; the tolerance is still fixed in advance so
that the reported decision answers a question posed before the outcomes
were seen. The limits are wider than normal-theory intervals, so a unique
decision needs switching tolerances well away from the chosen one, many
records or both. In the example above, where the true expansion
threshold exceeds the tolerance by only 0.003, the decision was still
withheld in 79% of samples of 8,000 records.

## Functions by question

| Question | Function |
| --- | --- |
| Which direction do held-out scores support? | `compare_widths()` |
| How large is one paired gain in Brier loss? | `prediction_gain()` |
| Which directions fit a set of loss contrasts? | `width_set()` |
| At which tolerances does the answer change? | `width_frontier()` |
| Does one expansion hold at every site? | `common_expansion()` |
| Do several sites agree on a direction? | `width_decision()` |
| For which positive-class weights does a direction hold at every site? | `width_window()` |
| Does an added block help in every context? | `relation_gain()` |
| Which expansion should go forward to an independent test? | `select_relations()` |
| Can a mixture of rivals replace an expansion? | `replacement_gain()`, `replacement_bounds()`, `gain_geometry()` |
| Which family of candidates is best across populations? | `paired_region()`, `risk_region()`, `restrict_region()`, `family_gap()`, `decide_dimension()` |
| Which of two policies makes fewer wrong choices? | `paired_width_error()` |
| Does refining a partition lower the optimal loss? | `refinement_risk()` |

`compare_widths()`, `prediction_gain()`, `select_relations()` and
`replacement_gain()` take a binary outcome and use a class-weighted Brier
loss, with equal class weights by default.
`paired_region()` accepts any matrix of losses between zero and one.

## Related packages

[MCS](https://CRAN.R-project.org/package=MCS) implements the model
confidence set of Hansen, Lunde and Nason (2011), a set that contains the
best model with a given probability, built from bootstrap tests of equal
predictive ability.
[seqcomp](https://CRAN.R-project.org/package=seqcomp) compares
probabilistic forecasters sequentially with anytime-valid confidence
sequences, and [seqbench](https://CRAN.R-project.org/package=seqbench)
does the same for algorithms on paired losses, declaring superiority or
equivalence within a practical-equivalence margin. **dimcontrast** asks a
narrower question of one evaluation sample: with candidates ordered by
width, which of reduce, retain and expand remain compatible, and at which
tolerances each holds. Unlike the bootstrap tests of MCS, its limits need
no large-sample approximation, and unlike confidence sequences they are
built for a sample of fixed size.

## Vignettes

The vignettes are also on the
[website](https://cuiweig.github.io/dimcontrast/articles/). An
installation from GitHub builds them only when `build_vignettes = TRUE`
is passed to `remotes::install_github()`.

* [`vignette("dimcontrast")`](https://cuiweig.github.io/dimcontrast/articles/dimcontrast.html)
  is the introduction.
* [`vignette("medical-widths")`](https://cuiweig.github.io/dimcontrast/articles/medical-widths.html)
  works through aggregate results from hospital and survey data. It needs
  no download; the sources are listed under Data sources below.
* [`vignette("directions")`](https://cuiweig.github.io/dimcontrast/articles/directions.html)
  compares families of candidates across populations.
* [`vignette("tolerance")`](https://cuiweig.github.io/dimcontrast/articles/tolerance.html)
  and [`vignette("replacement")`](https://cuiweig.github.io/dimcontrast/articles/replacement.html)
  give the mathematics behind the tolerance ranges and the mixture bounds.

## Before analysing a medical study

The target is conditional on the supplied rules and the named
populations. The evaluation outcomes must play no part in tuning.
Heartbeats, visits or cells from one person are not independent units.
`compare_widths()` accepts the person as `cluster`, and `paired_region()`
expects losses averaged within each person; `prediction_gain()` does not
handle repeated observations. A stratified case-control sample measures
the loss under the stated class weights and says nothing about
calibration at another prevalence. A decision from this package is a
statistical statement under the conditions above, not evidence of
clinical benefit.

## Data sources

Every figure in this README uses simulated data, generated by the code
shown or linked beside it. The aggregate results in
`vignette("medical-widths")` were computed from the public data listed
below.
[`inst/extdata/provenance.txt`](https://github.com/CuiweiG/dimcontrast/blob/main/inst/extdata/provenance.txt)
describes the columns of the bundled table, the licences of the PhysioNet
and UCI data and the changes made. The data providers bear no
responsibility for these analyses or their interpretation.

* National Health Interview Survey, Sample Adult public-use files, 2021
  to 2024, and National Health and Nutrition Examination Survey,
  public-use files of cycles G, H, I and P (2011 to March 2020). National
  Center for Health Statistics, Centers for Disease Control and
  Prevention.
* Behavioral Risk Factor Surveillance System, public-use file, 2023.
  Centers for Disease Control and Prevention.
* PhysioNet/Computing in Cardiology Challenge 2012, version 1.0.0 (Silva
  et al., 2012), distributed by PhysioNet (Pollard et al., 2026) under the
  Open Data Commons Attribution License v1.0.
* SUPPORT2 (Knaus et al., 1995), obtained from hbiostat.org courtesy of
  the Vanderbilt University Department of Biostatistics.
* Diabetes 130-US Hospitals for Years 1999-2008 (Clore et al., 2014), UCI
  Machine Learning Repository, under the Creative Commons Attribution 4.0
  International licence.

## Citation

Use `citation("dimcontrast")`, and cite Waudby-Smith and Ramdas (2024)
for the betting method that the confidence limits adapt.

## References

Brier, G. W. (1950). Verification of forecasts expressed in terms of
probability. *Monthly Weather Review*, 78, 1-3.
<https://doi.org/10.1175/1520-0493(1950)078%3C0001:VOFEIT%3E2.0.CO;2>

Clore, J., Cios, K., DeShazo, J. and Strack, B. (2014). Diabetes 130-US
Hospitals for Years 1999-2008 [data set]. UCI Machine Learning Repository.
<https://doi.org/10.24432/C5230J>

Dunn, O. J. (1961). Multiple comparisons among means. *Journal of the
American Statistical Association*, 56, 52-64.
<https://doi.org/10.1080/01621459.1961.10482090>

Hansen, P. R., Lunde, A. and Nason, J. M. (2011). The model confidence
set. *Econometrica*, 79, 453-497. <https://doi.org/10.3982/ECTA5771>

Knaus, W. A., Harrell, F. E., Jr., Lynn, J., Goldman, L., Phillips, R. S.,
Connors, A. F., Jr. et al. (1995). The SUPPORT prognostic model: objective
estimates of survival for seriously ill hospitalized adults. *Annals of
Internal Medicine*, 122, 191-203.
<https://doi.org/10.7326/0003-4819-122-3-199502010-00007>

Pedersen, T. L. (2025). *patchwork: The Composer of Plots*. R package
version 1.3.2. <https://doi.org/10.32614/CRAN.package.patchwork>

Pollard, T., Moody, B. E., Lehman, L.-W. H., Gow, B. J., Fernandes, C.,
Xie, C., Johnson, A., Mark, R. G. and Heldt, T. (2026). PhysioNet as a
global platform for biomedical research. *Nature Health*, 1, 792-795.
<https://doi.org/10.1038/s44360-026-00096-z>

R Core Team (2026). *R: A Language and Environment for Statistical
Computing*. R Foundation for Statistical Computing, Vienna, Austria.
<https://doi.org/10.32614/R.manuals>

Silva, I., Moody, G., Scott, D. J., Celi, L. A. and Mark, R. G. (2012).
Predicting in-hospital mortality of ICU patients: the PhysioNet/Computing
in Cardiology Challenge 2012. *Computing in Cardiology*, 39, 245-248.
PMCID: PMC3965265.

Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded random
variables by betting. *Journal of the Royal Statistical Society Series B:
Statistical Methodology*, 86, 1-27. <https://doi.org/10.1093/jrsssb/qkad009>

Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis*.
Springer. <https://doi.org/10.1007/978-3-319-24277-4>

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical Association*,
22, 209-212. <https://doi.org/10.1080/01621459.1927.10502953>

## Licence

MIT. The full text is in `LICENSE.md` in the GitHub repository.
