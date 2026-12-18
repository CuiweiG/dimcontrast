#' Find compatible width choices from simultaneous loss contrasts
#'
#' Apply the reduce, retain or expand rule to every vector of losses that
#' satisfies a set of simultaneous loss contrasts, and return each
#' direction that can result.
#'
#' @param models Distinct model names, including the reduced and reference
#'   rules and at least one expanded rule.
#' @param contrasts Data frame with columns \code{from}, \code{to},
#'   \code{lower} and \code{upper}. Bounds apply to loss(to) minus
#'   loss(from). Losses are in the unit interval.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule.
#' @param reduced,reference Names of the single reduced and reference rules.
#' @param pad Non-negative outward padding of each edge, to absorb rounding.
#'   Use zero for exact binary fractions in small examples. With positive
#'   padding, boundary ties may give more than one direction.
#' @details The reduced rule is chosen if its loss is within the margin of
#'   the smallest loss, otherwise the reference if its loss is, otherwise an
#'   expansion. The bounds are combined by a shortest-path closure, which
#'   tightens each bound using the others. If the intervals are
#'   simultaneous, the result is a confidence set, valid under their
#'   assumptions.
#'   Feasibility concerns the difference constraints alone. Missing pairs are
#'   allowed. An inconsistent input is rejected. The result agrees with the
#'   ranges of \code{\link{width_frontier}} at every margin.
#'
#'   Each rule is compared with the smallest loss in the menu. The pairwise
#'   rule of \code{\link{width_decision}} is stricter about retention.
#' @return A list with \code{possible}, the compatible direction codes (R
#'   reduce, B retain, E expand), and \code{upper}, the matrix of upper
#'   bounds on loss(column) minus loss(row) after closure.
#'   \code{\link{risk_region}} stores its matrices the other way round.
#' @seealso \code{\link{width_frontier}} for all tolerances at once and
#'   \code{\link{compare_widths}} to compute the contrasts from scores.
#' @examples
#' ci <- data.frame(from = "E", to = c("R", "B"),
#'                  lower = c(.05, .04), upper = c(.2, .3))
#' width_set(c("R", "B", "E"), ci)$possible
#' @export
width_set <- function(models, contrasts, margin = 0.01, reduced = "R",
                      reference = "B", pad = 1e-12) {
  scalar_check(margin, "margin", 0)
  h <- closed_contrasts(models, contrasts, reduced, reference, pad)
  iv <- frontier_ranges(h, reduced, reference)$intervals
  possible <- iv$direction[!iv$empty & iv$lower <= margin & margin < iv$upper]
  if (!length(possible)) {
    stop("No direction is compatible with the contrasts. Increase pad.",
         call. = FALSE)
  }
  list(possible = possible, upper = h)
}

# Validate the menu and its contrasts, then close the differences by
# shortest paths. Entry (i, j) bounds loss(j) minus loss(i).
closed_contrasts <- function(models, contrasts, reduced, reference, pad) {
  scalar_check(pad, "pad", 0)
  one <- function(x) is.character(x) && length(x) == 1L && x %in% models
  if (!is.character(models) || !is.null(dim(models)) || length(models) < 3L ||
      anyNA(models) || !all(nzchar(models)) || anyDuplicated(models) ||
      !one(reduced) || !one(reference) || reduced == reference) {
    stop("models must hold at least three distinct names, including ",
         "reduced and reference.", call. = FALSE)
  }
  a <- contrasts
  lab <- function(x) is.character(x) && is.null(dim(x)) && all(x %in% models)
  num <- function(x) is.numeric(x) && is.null(dim(x)) &&
    all(is.finite(x) & abs(x) <= 1)
  if (!is.data.frame(a) || anyDuplicated(names(a)) ||
      !all(c("from", "to", "lower", "upper") %in% names(a)) ||
      !lab(a$from) || !lab(a$to) || !num(a$lower) || !num(a$upper) ||
      any(a$lower > a$upper)) {
    stop("contrasts needs character columns from and to naming entries of ",
         "models, and numeric columns lower <= upper within [-1, 1].",
         call. = FALSE)
  }
  # Pairwise ranges of one suffice, since all risks can be translated.
  n <- length(models)
  h <- matrix(1, n, n, dimnames = list(models, models))
  diag(h) <- 0
  for (i in seq_len(nrow(a))) {
    l <- a$from[i]
    r <- a$to[i]
    h[l, r] <- min(h[l, r], a$upper[i] + pad)
    h[r, l] <- min(h[r, l], -a$lower[i] + pad)
  }
  close_paths <- function(d) {
    for (i in seq_len(n)) {
      d <- pmin(d, outer(d[, i], d[i, ], "+"))
      if (any(diag(d) < 0)) return(NULL)
    }
    d
  }
  h <- close_paths(h)
  if (is.null(h)) stop("Inconsistent loss contrasts.", call. = FALSE)
  h
}

# Tolerances at which each direction is compatible with the closed bounds.
# At row i all rivals are as costly as possible relative to i, and every
# row is attained by one vector of losses. If B can beat R, the row with
# the largest regret of R has minimum zero, which gives the whole range of
# B. The derivation is in vignette("tolerance").
frontier_ranges <- function(h, reduced, reference) {
  added <- setdiff(rownames(h), c(reduced, reference))
  simple <- c(reduced, reference)
  r_lo <- max(0, -min(h[reduced, ]))
  r_hi <- max(h[, reduced])
  b_lo <- max(0, -min(h[reference, ]))
  lower <- -apply(h[simple, added, drop = FALSE], 2L, max)
  upper <- apply(h[added, simple, drop = FALSE], 1L, min)
  e_lo <- max(0, min(-apply(h[simple, added, drop = FALSE], 1L, min)))
  e_hi <- max(0, max(upper))
  intervals <- data.frame(
    direction = c("R", "B", "E"),
    lower = c(r_lo, b_lo, 0),
    upper = c(Inf, r_hi, e_hi),
    empty = c(FALSE, h[reference, reduced] <= 0 || b_lo >= r_hi, e_hi <= 0)
  )
  bounds <- data.frame(threshold = c("expansion", "reduction"),
                       lower = c(e_lo, r_lo), upper = c(e_hi, r_hi))
  fixed <- data.frame(model = added, lower = unname(lower),
                      upper = unname(upper))
  list(intervals = intervals, thresholds = bounds, fixed = fixed)
}

#' Bound the paired difference in wrong width choices
#'
#' Two policies each name a direction on every task. The correct direction
#' on a task is unknown but lies in a given set. Bound the weighted
#' difference in the proportion of wrong choices between the policies.
#'
#' @param possible Non-empty list with one vector of compatible direction
#'   codes per task.
#' @param proposed,comparator One decision per task, coded R, B or E. If a
#'   policy withholds a decision on a task, substitute its prespecified
#'   fallback direction first.
#' @param weights Non-negative relative task weights with positive sum.
#' @details Both choices face the same unknown target on each task.
#'   The bounds are attained on the Cartesian product of the supplied sets.
#'   Correlations across tasks do not invalidate simultaneous input coverage,
#'   and the bounds describe these tasks only. Names are optional. Where two
#'   or more of \code{possible}, \code{proposed}, \code{comparator} and
#'   \code{weights} carry names, the names must agree, so that every input
#'   lists the tasks in the same order.
#' @return A list with \code{lower} and \code{upper}, the limits of the
#'   weighted proportion of wrong choices under the proposed policy less
#'   that under the comparator, and \code{tasks}, a data frame with the
#'   normalised weight and the limits for each task. Negative values favour
#'   the proposed policy.
#' @seealso \code{\link{width_set}} for the sets of compatible directions.
#' @examples
#' paired_width_error(list(c("R", "B"), "E"), c("R", "E"), c("R", "B"))
#' @export
paired_width_error <- function(possible, proposed, comparator,
                               weights = rep(1, length(possible))) {
  n <- length(possible)
  valid <- function(x) is.character(x) && is.null(dim(x)) && length(x) > 0 &&
    all(x %in% c("R", "B", "E"))
  if (!is.list(possible) || n == 0 || !is.null(dim(possible)) ||
      !all(vapply(possible, valid, logical(1))) ||
      !valid(proposed) || !valid(comparator) || length(proposed) != n ||
      length(comparator) != n) stop("Supply R, B or E codes for every task.",
                                    call. = FALSE)
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) != n ||
      !is.finite(sum(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("weights must be non-negative, one per task, with a positive sum.",
         call. = FALSE)
  }
  tags <- Filter(Negate(is.null), list(names(possible), names(proposed),
                                       names(comparator), names(weights)))
  if (length(tags) > 1L &&
      !all(vapply(tags, identical, logical(1), tags[[1L]]))) {
    stop("Task names differ between possible, proposed, comparator and ",
         "weights. List the tasks in the same order, or drop the names.",
         call. = FALSE)
  }
  z <- vapply(seq_len(n), function(i) {
    u <- possible[[i]]
    range((proposed[i] != u) - (comparator[i] != u))
  }, numeric(2))
  w <- weights / sum(weights)
  list(lower = sum(w * z[1, ]), upper = sum(w * z[2, ]),
       tasks = data.frame(weight = w, lower = z[1, ], upper = z[2, ]))
}
