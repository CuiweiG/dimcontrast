#' Check whether three Brier moments can occur together
#'
#' Given the mean gains of a candidate over two comparators and the mean
#' squared difference between the comparators, decide whether some joint
#' law of scores in the unit interval and a binary outcome produces them.
#'
#' @param left,right Mean gains over two comparators, in [-1, 1].
#' @param disagreement Mean squared difference between their scores.
#' @details Scores lie in the unit interval. For given gains the unknown
#'   candidate risk determines both comparator risks. For risks x and z
#'   the attainable disagreement ranges from (sqrt(x) - sqrt(z))^2 to
#'   min(x + z, 2 - x - z). The calculation allows any joint law of the
#'   scores and a binary outcome. A feasible law need not coincide with
#'   any particular study population.
#' @return A list with \code{feasible}, a logical flag, and \code{lower}
#'   and \code{upper}, the range of candidate risks under which the three
#'   moments can occur together. Both are \code{NA} for an infeasible
#'   triple.
#' @seealso \code{\link{replacement_bounds}}
#' @examples
#' gain_geometry(0.25, 0.25, 1)
#' @export
gain_geometry <- function(left, right, disagreement) {
  scalar_check(left, "left", -1, 1)
  scalar_check(right, "right", -1, 1)
  scalar_check(disagreement, "disagreement", 0, 1)
  s <- left + right
  d <- left - right
  q <- disagreement
  eps <- 128 * .Machine$double.eps
  need <- if (q == 0) {
    if (abs(d) <= eps) 0 else Inf
  } else {
    max(q, (q + (d / q) * d) / 2)
  }
  lo <- max(0, -left, -right, (need - s) / 2)
  hi <- min(1, 1 - left, 1 - right, (2 - q - s) / 2)
  ok <- lo <= hi + eps
  list(feasible = ok, lower = if (ok) max(0, min(lo, hi)) else NA_real_,
       upper = if (ok) max(0, hi) else NA_real_)
}

segment_basis <- function(t) cbind(1 - t, t, -t * (1 - t))

# The vertex search visits every triple of constraints.
max_anchors <- 41L

# Enumerate intersections in a bounded, three-dimensional half-space system.
moment_corners <- function(axis, lo, hi, q) {
  v <- rbind(segment_basis(axis), c(0, 0, 1))
  low <- c(lo, q[1])
  high <- c(hi, q[2])
  faces <- utils::combn(nrow(v), 3)
  corners <- list()
  for (id in seq_len(ncol(faces))) {
    rows <- faces[, id]
    a <- v[rows, , drop = FALSE]
    if (rcond(a) < 1e-11) next
    b <- as.matrix(expand.grid(lapply(rows, function(i) unique(c(low[i], high[i])))))
    pts <- solve(a, t(b))
    w <- v %*% pts
    use <- colSums(w < low - 1e-11 | w > high + 1e-11) == 0
    if (any(use)) corners[[length(corners) + 1L]] <- t(pts[, use, drop = FALSE])
  }
  if (!length(corners)) stop("Empty or ill-conditioned moment region.",
                             call. = FALSE)
  x <- do.call(rbind, corners)
  x[, 3] <- pmax(0, pmin(1, x[, 3]))
  x[, 1:2] <- pmax(-1, pmin(1, x[, 1:2, drop = FALSE]))
  x <- x[!duplicated(round(x, 13)), , drop = FALSE]
  dimnames(x) <- list(NULL, c("left", "right", "disagreement"))
  x
}

# p(t) = c + b*t + a*t^2. Stable quadratic formula, including zero roots.
segment_roots <- function(z) {
  a <- z[3]
  b <- z[2] - z[1] - a
  c0 <- z[1]
  if (a == 0) return(if (b == 0) numeric() else -c0 / b)
  disc <- b^2 - 4 * a * c0
  if (disc < -1e-14) return(numeric())
  h <- -0.5 * (b + if (b < 0) -sqrt(max(0, disc)) else sqrt(max(0, disc)))
  if (h == 0) return(-b / (2 * a))
  c(h / a, c0 / h)
}

segment_argmin <- function(l, r, q) {
  t <- as.numeric(r < l)
  ok <- q > 0
  t[ok] <- pmin(1, pmax(0, 0.5 + (l[ok] - r[ok]) / (2 * q[ok])))
  t
}

#' Bound the gain against the best fixed mixture of two trained rules
#'
#' Turn simultaneous gain intervals at a few mixing weights into limits
#' for the gain of a candidate over the best fixed mixture of two rival
#' rules, taken over all weights between zero and one.
#'
#' @param anchors Data frame with columns \code{weight}, \code{lower} and
#'   \code{upper}. The weight is the proportion assigned to the right
#'   predictor. Give simultaneous gain intervals at 2 to 41 weights,
#'   including zero and one, at least 0.0001 apart.
#' @param disagreement Length-two vector of simultaneous bounds on the mean
#'   squared difference of the two comparator predictions.
#' @details A positive gain means that the candidate has lower loss.
#'   Minimisation over all fixed weights in [0, 1] gives the gain against
#'   the best mixture. The bounds are sharp for the stated linear interval
#'   constraints in exact arithmetic. They can be conservative for actual
#'   squared losses. Inspect the feasibility of the two extremal witnesses.
#'   The vertices are found from every triple of constraints, so the time
#'   grows with the cube of the number of anchors, reaching a few seconds
#'   at the limit of 41 anchors. Floating-point enumeration also requires
#'   well-separated weights. A bound indistinguishable from a decision
#'   threshold should be treated as unresolved.
#' @return A list with
#'   \describe{
#'     \item{lower, upper}{Limits for the gain over the best fixed mixture.}
#'     \item{lower_weight, upper_weight}{Mixing weights at which the limits
#'       are attained.}
#'     \item{witnesses}{Matrix with rows \code{lower} and \code{upper}
#'       holding the two endpoint gains and the disagreement that attain
#'       each limit.}
#'     \item{feasible}{Whether each witness passes
#'       \code{\link{gain_geometry}}.}
#'     \item{vertices}{Matrix of the vertices of the linear region.}
#'   }
#' @seealso \code{\link{replacement_gain}}, \code{\link{gain_geometry}}
#' @examples
#' a <- data.frame(weight = c(0, 1), lower = c(0.1, 0.1),
#'                 upper = c(0.1, 0.1))
#' replacement_bounds(a, c(0.8, 0.8))$lower
#' @export
replacement_bounds <- function(anchors, disagreement) {
  fields <- c("weight", "lower", "upper")
  valid <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!is.data.frame(anchors) || anyDuplicated(names(anchors)) ||
      !all(fields %in% names(anchors)) || nrow(anchors) < 2 ||
      !all(vapply(anchors[fields], valid, logical(1))) ||
      any(anchors$lower < -1 | anchors$upper > 1 |
            anchors$lower > anchors$upper)) {
    stop("Supply finite ordered gain intervals within [-1, 1].", call. = FALSE)
  }
  w <- sort(anchors$weight)
  if (min(w) != 0 || max(w) != 1 || any(diff(w) < 1e-4)) {
    stop("The anchor weights must include 0 and 1 and be at least 0.0001 ",
         "apart.", call. = FALSE)
  }
  if (nrow(anchors) > max_anchors) {
    stop("Use at most ", max_anchors, " anchors. The search grows with the ",
         "cube of their number.", call. = FALSE)
  }
  if (!valid(disagreement) || length(disagreement) != 2L ||
      disagreement[1] < 0 || disagreement[2] > 1 || diff(disagreement) < 0) {
    stop("disagreement must hold two ordered numbers within [0, 1].",
         call. = FALSE)
  }
  v <- moment_corners(anchors$weight, anchors$lower, anchors$upper, disagreement)
  n <- nrow(v)
  tt <- segment_argmin(v[, 1], v[, 2], v[, 3])
  small <- rowSums(segment_basis(tt) * v)
  low <- which.min(small)
  roots <- if (n > 1L) {
    unlist(utils::combn(n, 2, function(i) segment_roots(v[i[1], ] - v[i[2], ]),
                        simplify = FALSE), use.names = FALSE)
  } else numeric()
  cuts <- sort(unique(c(0, 1, tt, roots[is.finite(roots) & roots > 0 & roots < 1])))
  top <- apply(segment_basis(cuts) %*% t(v), 1, max)
  k <- which.min(top)
  t0 <- cuts[k]
  y <- top[k]
  active <- which(abs(as.vector(v %*% t(segment_basis(t0))) - y) <= 1e-10)
  slopes <- v[, 2] - v[, 1] + (2 * t0 - 1) * v[, 3]
  a <- active[which.min(slopes[active])]
  b <- active[which.max(slopes[active])]
  if (t0 == 0) {
    high <- v[b, ]
  } else if (t0 == 1) {
    high <- v[a, ]
  } else {
    h <- slopes[b] - slopes[a]
    mix <- if (h > 0) min(1, max(0, -slopes[a] / h)) else 0
    high <- (1 - mix) * v[a, ] + mix * v[b, ]
  }
  t1 <- segment_argmin(high[1], high[2], high[3])
  if (abs(sum(segment_basis(t1) * high) - y) > 1e-8 ||
      y + 1e-9 < small[low]) stop("Could not verify the upper witness.",
                                  call. = FALSE)
  wit <- rbind(lower = v[low, ], upper = high)
  ok <- apply(wit, 1, function(m) gain_geometry(m[1], m[2], m[3])$feasible)
  list(lower = small[low], upper = max(y, small[low]),
       lower_weight = tt[low], upper_weight = t0,
       witnesses = wit, feasible = ok, vertices = v)
}

#' Test an added block against a continuum of substitutes
#'
#' A candidate can have a lower loss than each of two rival rules and still
#' a higher loss than a mixture of them. This function estimates the gain of
#' the candidate over the best fixed mixture on held-out records, with
#' simultaneous limits.
#'
#' @param y Numeric zero-one outcomes in independent evaluation units,
#'   with at least two records in each class.
#' @param candidate,left,right Fixed predicted scores in [0, 1].
#' @param weights Prespecified mixture weights including zero and one.
#'   Each weight is an anchor at which a gain interval is computed. Use at
#'   most 41 weights, at least 0.0001 apart.
#' @param positive_weight Fixed evaluation weight of the positive class.
#' @param paths Number of mixture segments in the simultaneous family,
#'   each using the same number of anchors.
#' @param extra Number of additional two-sided comparisons.
#' @param alpha Family error probability. It is guaranteed for the
#'   betting method and nominal for the normal method.
#' @param method \code{"betting"} for the fixed-sample betting limits, or
#'   \code{"normal"} for an approximate normal interval.
#' @details Fit and select all rules on independent training data.
#'   The same rows must be used for every prediction. The limits are
#'   conditional on the observed class labels. The default includes the
#'   disagreement and five anchor contrasts in one Bonferroni family.
#'   Interpolation is exact for squared loss on mixtures of scores, not on
#'   mixtures of logits. The normal method warns once if any of its
#'   intervals has essentially zero length. If any of \code{y},
#'   \code{candidate}, \code{left} and \code{right} carries names, all four
#'   must carry the same unique names in the same order.
#' @return A list with
#'   \describe{
#'     \item{gain}{Observed gain of the candidate over the best fixed
#'       mixture of \code{left} and \code{right}.}
#'     \item{weight}{Weight on \code{right} in that mixture.}
#'     \item{endpoint}{Smaller of the observed gains over \code{left} and
#'       \code{right} alone.}
#'     \item{anchors}{Data frame with the gain and its simultaneous limits
#'       at each mixing weight.}
#'     \item{disagreement, interval}{Mean squared difference between
#'       \code{left} and \code{right}, and its limits.}
#'     \item{comparisons}{Number of two-sided intervals in the family.}
#'     \item{bounds}{Result of \code{\link{replacement_bounds}}, with the
#'       limits for the gain over the best mixture.}
#'   }
#' @seealso \code{\link{select_relations}}, \code{\link{prediction_gain}}
#' @examples
#' y <- rep(c(0, 1), 5)
#' replacement_gain(y, y, rep(0, 10), rep(1, 10))$gain
#' @export
replacement_gain <- function(y, candidate, left, right,
                             weights = c(0, 0.25, 0.5, 0.75, 1),
                             positive_weight = 0.5, paths = 1L, extra = 0L,
                             alpha = 0.05, method = c("betting", "normal")) {
  method <- match.arg(method)
  scalar_check(paths, "paths", lower = 1, int = TRUE)
  scalar_check(extra, "extra", int = TRUE)
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights) < 2 ||
      any(!is.finite(weights)) || min(weights) != 0 || max(weights) != 1 ||
      any(diff(sort(weights)) < 1e-4)) {
    stop("weights must include 0 and 1 and be at least 0.0001 apart.",
         call. = FALSE)
  }
  if (length(weights) > max_anchors) {
    stop("Use at most ", max_anchors, " weights. The search grows with the ",
         "cube of their number.", call. = FALSE)
  }
  n <- (length(weights) + 1) * paths + extra
  if (!is.finite(n)) {
    stop("paths and extra make the family too large.", call. = FALSE)
  }
  compare <- function(p, a = candidate) {
    paired_gain(y, p, a, positive_weight, n, alpha, method)
  }
  # The first two comparisons check the types, so names are checked after.
  l <- compare(left)
  r <- compare(right)
  check_ids(list(y, candidate, left, right), "y, candidate, left and right",
            paste("Use the same unique names on all four, or drop them",
                  "with unname()."))
  at <- lapply(weights, function(t) {
    if (t == 0) l else if (t == 1) r else compare((1 - t) * left + t * right)
  })
  d <- do.call(rbind, Map(function(t, z) {
    data.frame(weight = t, z[c("gain", "lower", "upper")])
  }, weights, at))
  # The squared score distance is a paired gain relative to a perfect score.
  # Using |left-right| as a residual makes it a [0, 1] Brier contribution.
  delta <- abs(left - right)
  q <- compare(ifelse(y == 1, 1 - delta, delta), y)
  flat <- vapply(c(at, list(q)), function(z) is_flat(z$se), logical(1))
  if (method == "normal" && any(flat)) warn_flat()
  bounds <- c(max(0, q$lower), min(1, q$upper))
  t <- segment_argmin(l$gain, r$gain, q$gain)
  val <- (1 - t) * l$gain + t * r$gain - t * (1 - t) * q$gain
  fit <- replacement_bounds(d, bounds)
  list(gain = val, weight = t, endpoint = min(l$gain, r$gain),
       anchors = d, disagreement = q$gain, interval = bounds,
       comparisons = n, bounds = fit)
}
