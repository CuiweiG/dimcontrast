#' Compare paired Brier losses for two fixed prediction rules
#'
#' Estimate the difference in class-weighted Brier loss between a reference
#' and a candidate rule on the same records, with simultaneous confidence
#' limits. A positive gain favours the candidate. Evaluate on independent
#' records that took no part in fitting or tuning. The positive-class weight
#' is fixed in advance and is not estimated from the sample.
#'
#' @param y Binary numeric observed labels, with at least two records in
#'   each class.
#' @param reference,candidate Numeric vectors of fixed scores in [0, 1].
#' @param positive_weight Prespecified positive-class weight in [0, 1]. The
#'   default 0.5 gives a class-balanced Brier loss.
#' @param comparisons Number of two-sided intervals in the family. Include
#'   every site, task and comparison to be covered together.
#' @param alpha Family error probability in (0, 1). It is guaranteed for
#'   the betting method and nominal for the normal method.
#' @param method \code{"betting"} for the fixed-sample betting limits, or
#'   \code{"normal"} for an approximate stratified normal interval. Both
#'   use a Bonferroni correction.
#' @details The mean reduction in loss is twice the weighted mean product
#'   of reference residual and prediction change, less the weighted mean
#'   squared change. The betting method is conditional on the observed
#'   class labels and the class weights. It requires independent units and
#'   predictions fixed by training, but not that the units share a
#'   distribution. The normal approximation uses independent sampling
#'   within each class and needs adequate counts and non-degenerate
#'   variance. Its error probability can far exceed \code{alpha} when few
#'   records differ between the two rules. If the differences are constant
#'   within each class that carries weight, or nearly so, the normal
#'   interval has essentially zero length and a warning is given. Neither
#'   method handles repeated observations of a patient or training
#'   dependence between cross-validation folds. Fix the size of the family
#'   (\code{comparisons}) before looking at the results. If any of
#'   \code{y}, \code{reference} and \code{candidate} carries names, all
#'   three must carry the same unique names in the same order.
#' @return A one-row data frame with columns
#'   \describe{
#'     \item{gain}{Weighted mean loss of the reference less that of the
#'       candidate.}
#'     \item{lower, upper}{Simultaneous confidence limits for the gain.}
#'     \item{g0, g1}{Mean gain among records with outcome zero and one.}
#'     \item{alignment}{Weighted mean product of the reference residual
#'       and the change in prediction.}
#'     \item{displacement}{Weighted mean squared change in prediction.}
#'     \item{se}{Stratified standard error, used by the normal method.}
#'   }
#' @references
#' Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded
#' random variables by betting. \emph{Journal of the Royal Statistical
#' Society Series B}, 86, 1--27. \doi{10.1093/jrsssb/qkad009}
#' @seealso \code{\link{compare_widths}} for a complete comparison and
#'   \code{\link{width_decision}} for a decision across sites.
#' @examples
#' y <- c(0, 0, 1, 1)
#' prediction_gain(y, rep(0.5, 4), c(0, 0.2, 0.7, 1))
#' @export
prediction_gain <- function(y, reference, candidate, positive_weight = 0.5,
                            comparisons = 1L, alpha = 0.05,
                            method = c("betting", "normal")) {
  method <- match.arg(method)
  # paired_gain() checks the types first, so a malformed input is reported
  # as such rather than as a naming problem.
  out <- paired_gain(y, reference, candidate, positive_weight, comparisons,
                     alpha, method)
  check_ids(list(y, reference, candidate), "y, reference and candidate",
            paste("Use the same unique names on all three, or drop them",
                  "with unname()."))
  if (method == "normal" && is_flat(out$se)) warn_flat()
  out
}

# Paired differences constant, or nearly so, within each weighted class.
is_flat <- function(se) se < 1e-10

warn_flat <- function() {
  warning("The normal interval has essentially zero length, because the ",
          "paired differences are constant, or nearly so, within each class ",
          "that carries weight. Use method = \"betting\" for limits that ",
          "remain valid.", call. = FALSE)
}

# One paired contrast. The exported wrappers decide how to report a
# degenerate normal interval.
paired_gain <- function(y, reference, candidate, positive_weight,
                        comparisons, alpha, method) {
  good <- function(x) {
    is.numeric(x) && is.null(dim(x)) && !is.object(x) && all(is.finite(x))
  }
  score <- function(x) {
    length(x) == length(y) && good(x) && all(x >= 0 & x <= 1)
  }
  if (!good(y) || !all(y %in% 0:1) || sum(y == 0) < 2 || sum(y == 1) < 2) {
    stop("y must be a numeric vector of zeros and ones with at least two ",
         "records in each class.", call. = FALSE)
  }
  if (!score(reference) || !score(candidate)) {
    stop("Supply paired scores in [0, 1], one per record of y.",
         call. = FALSE)
  }
  scalar_check(positive_weight, "positive_weight", 0, 1)
  scalar_check(comparisons, "comparisons", 1, int = TRUE)
  alpha_check(alpha)
  pos <- y == 1
  p <- positive_weight
  w <- ifelse(pos, p / sum(pos), (1 - p) / sum(!pos))
  h <- candidate - reference
  u <- (y - reference) * h
  d <- (y - reference)^2 - (y - candidate)^2
  m <- sum(w * d)
  se <- sqrt(p^2 * stats::var(d[pos]) / sum(pos) +
             (1 - p)^2 * stats::var(d[!pos]) / sum(!pos))
  threshold <- log(2) + log(comparisons) - log(alpha)
  if (method == "betting") {
    keep <- w > 0
    lo <- -bet_upper(-d[keep], w[keep], threshold)
    hi <- bet_upper(d[keep], w[keep], threshold)
  } else {
    z <- stats::qnorm(-threshold, lower.tail = FALSE, log.p = TRUE)
    lo <- max(-1, m - z * se)
    hi <- min(1, m + z * se)
  }
  data.frame(gain = m, lower = lo, upper = hi, g0 = mean(d[!pos]),
             g1 = mean(d[pos]), alignment = sum(w * u),
             displacement = sum(w * h^2), se = se)
}

#' Select a prediction width across held-out sites
#'
#' Combine simultaneous intervals for three paired gains at one or more
#' sites into a single choice. A direction is returned only if its
#' conditions hold at every site.
#'
#' @param eb,rb,er Data frames with numeric columns lower and upper such
#'   as results from \code{\link{prediction_gain}}. Supply one row per site in
#'   identical order. The gains are expanded over reference, reduced over
#'   reference and expanded over reduced, respectively. Use a common
#'   simultaneous confidence family containing all rows in all three tables.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule.
#' @details This is a pairwise rule. Retention requires the reduced rule
#'   to be worse than the reference itself by more than the margin.
#'   \code{\link{compare_widths}} and \code{\link{width_set}} compare each
#'   rule with the smallest loss in the menu instead, so they can retain
#'   the reference when the reduced rule is excluded only by an expansion.
#'   With scores at hand, prefer \code{\link{compare_widths}}.
#' @return One of \code{"expand"}, \code{"reduce"}, \code{"retain"} or
#'   \code{"withhold"}. Expansion requires superiority by more than the
#'   margin over both alternatives at every site. Reduction requires
#'   non-inferiority within the margin to both. Retention requires
#'   superiority over reduction and non-inferiority to expansion. A
#'   supported reduction can still have a higher loss, by at most the
#'   margin.
#' @seealso \code{\link{prediction_gain}}, \code{\link{width_window}}
#' @examples
#' a <- data.frame(lower = 0.02, upper = 0.05)
#' b <- data.frame(lower = -0.04, upper = -0.02)
#' c1 <- data.frame(lower = 0.04, upper = 0.09)
#' width_decision(a, b, c1)
#' @export
width_decision <- function(eb, rb, er, margin = 0.01) {
  check_width_inputs(eb, rb, er, margin)
  if (all(eb$lower > margin, er$lower > margin)) return("expand")
  if (all(rb$lower >= -margin, er$upper <= margin)) return("reduce")
  if (all(rb$upper < -margin, eb$upper <= margin)) return("retain")
  "withhold"
}

check_width_inputs <- function(eb, rb, er, margin) {
  valid <- function(a) {
    is.data.frame(a) && nrow(a) > 0 && !anyDuplicated(names(a)) &&
      all(c("lower", "upper") %in% names(a)) &&
      all(vapply(a[c("lower", "upper")], function(x) {
        is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) && all(abs(x) <= 1)
      }, logical(1))) && all(a$lower <= a$upper)
  }
  if (!all(vapply(list(eb, rb, er), valid, logical(1))) ||
      nrow(eb) != nrow(rb) || nrow(rb) != nrow(er) ||
      length(margin) != 1L || !is.numeric(margin) || !is.finite(margin) ||
      margin < 0) {
    stop("eb, rb and er must be interval tables with equal numbers of ",
         "rows and numeric columns lower <= upper within [-1, 1], and ",
         "margin must be a single non-negative number.", call. = FALSE)
  }
  if (any(eb$upper + 1e-12 < rb$lower + er$lower |
          eb$lower - 1e-12 > rb$upper + er$upper)) {
    stop("Incompatible paired intervals. Check the sign and ordering.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Compute the interval of class weights supporting a width choice
#'
#' The choice made by \code{\link{width_decision}} can depend on the weight
#' given to the positive class. Starting from intervals computed at weights
#' zero and one, find the weights at which each direction is supported.
#'
#' @param negative,positive Lists named eb, rb and er with paired interval
#'   tables as for \code{\link{width_decision}}, at positive-class weights 0 and
#'   1 respectively. Use simultaneous limits covering both classes. Each
#'   row must denote the same site across all six tables.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule.
#' @details Limits at intermediate weights are obtained by linear
#'   interpolation between those supplied for the two classes. The returned
#'   intervals solve the resulting inequalities exactly in real arithmetic,
#'   subject to rounding in the endpoint calculations. A weight inside a
#'   returned range supports the direction at every listed site, with the
#'   same positive-class weight at all of them. Changing the weight changes
#'   how the loss is weighted, not the class-conditional distributions.
#' @return A data frame with one row for each of expand, reduce and retain
#'   and columns \code{direction}, \code{lower} and \code{upper} (the
#'   range of positive-class weights supporting it), \code{lower_closed}
#'   and \code{upper_closed} (whether each endpoint belongs to the range)
#'   and \code{empty}. Weights outside all three ranges imply withholding
#'   a choice.
#' @seealso \code{\link{width_decision}}
#' @examples
#' z <- data.frame(lower = 0, upper = 0)
#' a <- list(eb = z, rb = z, er = z)
#' width_window(a, a)
#' @export
width_window <- function(negative, positive, margin = 0.01) {
  form <- function(x) {
    if (!is.list(x) || !identical(sort(names(x)), c("eb", "er", "rb"))) {
      stop("Provide named lists with eb, rb and er.", call. = FALSE)
    }
    check_width_inputs(x$eb, x$rb, x$er, margin)
    list(expand = c(x$eb$lower, x$er$lower) - margin,
         reduce = c(x$rb$lower, -x$er$upper) + margin,
         retain = c(-x$rb$upper - margin, margin - x$eb$upper))
  }
  a <- form(negative)
  b <- form(positive)
  if (length(a$expand) != length(b$expand)) {
    stop("negative and positive must describe the same number of sites.",
         call. = FALSE)
  }
  n <- length(a$expand) / 2
  solve_one <- function(key) {
    lo <- 0
    hi <- 1
    lc <- hc <- TRUE
    strict <- switch(key, expand = rep(TRUE, 2 * n),
                     reduce = rep(FALSE, 2 * n), retain = seq_len(2 * n) <= n)
    v <- a[[key]]
    slope <- b[[key]] - v
    empty <- any(slope == 0 & (v < 0 | (v == 0 & strict)))
    for (i in which(slope != 0)) {
      root <- -v[i] / slope[i]
      if (slope[i] > 0 && root >= lo) {
        lc <- !strict[i] && (root > lo || lc)
        lo <- root
      }
      if (slope[i] < 0 && root <= hi) {
        hc <- !strict[i] && (root < hi || hc)
        hi <- root
      }
    }
    empty <- empty || lo > hi || (lo == hi && !(lc && hc))
    data.frame(direction = key, lower = if (empty) NA_real_ else lo,
               upper = if (empty) NA_real_ else hi, lower_closed = !empty && lc,
               upper_closed = !empty && hc, empty = empty)
  }
  do.call(rbind, lapply(names(a), solve_one))
}
