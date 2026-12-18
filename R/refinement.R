#' Compare uncertainty and optimal squared loss on nested partitions
#'
#' Each element of the count vectors describes one state of a refined
#' partition. Its parent is the state observed before the refinement. Use
#' counts from fixed, outcome-blind partitions on separate evaluation
#' records.
#'
#' @param negative,positive Numeric vectors of non-negative integer counts
#'   in each refined state. Each class must have a positive total.
#' @param parent A vector of parent labels, one per refined state.
#' @param positive_weight Target probability of a positive outcome, strictly
#'   between zero and one. This is a fixed design choice.
#' @param alpha Family error probability, strictly between zero and one.
#' @param panels Number of separate analyses, for example sites or
#'   outcomes, among which \code{alpha} is divided equally.
#' @details Conditional on class totals, observations within a class must
#'   be independent draws from the same class distribution. The procedure
#'   uses simultaneous two-sided Clopper-Pearson limits for the class
#'   frequencies of all child and parent states. No independence between
#'   panels or between these intervals is required. Bounds are conservative.
#'
#'   For a binary outcome, write p and q for the parent and child event
#'   probabilities under the target weights. The change in conditional
#'   variance is q(1-q) - p(1-p). It may be positive. On this child the
#'   optimal prediction gains (q-p)^2 over continued use of p. The overall
#'   optimal gain is the weighted mean of these non-negative gains.
#'   Point estimates use the empirical law. They may overstate the
#'   population gain. No fitted model is evaluated by this calculation.
#'   Include all prespecified states, even those with zero observations.
#'   A missing empirical conditional probability is returned as NA.
#'   The overall gain limits sum bounds on pair contributions within each
#'   parent. Computation is quadratic in the largest family of children.
#' @return A list with
#'   \describe{
#'     \item{risk}{One-row data frame with the optimal squared loss before
#'       and after refinement, their difference \code{gain} and
#'       simultaneous limits for the gain.}
#'     \item{states}{Data frame with a row per refined state, giving its
#'       mass, the event probabilities of parent (\code{p}) and child
#'       (\code{q}) with limits for the latter, the conditional variances,
#'       their change with limits, and the gain.}
#'     \item{parents}{Data frame with the contribution of each parent to
#'       the gain and its limits.}
#'     \item{bands}{Data frame of class probability limits, children first
#'       and parents in order of appearance.}
#'     \item{alpha}{The family error probability.}
#'   }
#'   A variance change is child minus parent. A gain is old minus new loss.
#' @references
#' Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#' fiducial limits illustrated in the case of the binomial.
#' \emph{Biometrika}, 26, 404--413. \doi{10.1093/biomet/26.4.404}
#' @examples
#' z <- refinement_risk(c(30, 10, 4, 6), c(5, 5, 10, 30),
#'                      c("low", "low", "high", "high"))
#' z$risk
#' z$states
#' @export
refinement_risk <- function(negative, positive, parent,
                            positive_weight = 0.5, alpha = 0.05,
                            panels = 1L) {
  scalar <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  }
  count <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) > 0L &&
      all(is.finite(x)) && all(x >= 0 & x == floor(x)) &&
      sum(x) > 0 && sum(x) <= 2^53 - 1
  }
  n <- length(negative)
  if (!count(negative) || !count(positive) || length(positive) != n) {
    stop("Supply equally long count vectors with positive class totals.",
         call. = FALSE)
  }
  if (!is.atomic(parent) || !is.null(dim(parent)) || length(parent) != n ||
      anyNA(parent) || any(!nzchar(as.character(parent)))) {
    stop("Supply one non-missing parent label per state.", call. = FALSE)
  }
  if (!scalar(positive_weight) || positive_weight <= 0 || positive_weight >= 1 ||
      !scalar(alpha) || alpha <= 0 || alpha >= 1) {
    stop("positive_weight and alpha must each be a single number strictly ",
         "between 0 and 1.", call. = FALSE)
  }
  if (!scalar(panels) || panels < 1 || panels != floor(panels)) {
    stop("panels must be a positive integer.", call. = FALSE)
  }

  groups <- unique(parent)
  k <- length(groups)
  id <- match(parent, groups)
  rows <- split(seq_len(n), factor(id, levels = seq_len(k)))
  parent_row <- n + id
  tail_p <- alpha / (4 * panels * (n + k))
  if (tail_p == 0) stop("Error allocation is below numerical precision.",
                        call. = FALSE)
  aggregate_counts <- function(x) {
    c(as.numeric(x), unname(vapply(rows, function(i) sum(x[i]), numeric(1))))
  }
  band <- function(x) {
    total <- sum(x)
    a <- aggregate_counts(x)
    lo <- rep(0, length(a))
    hi <- rep(1, length(a))
    i <- a > 0
    lo[i] <- stats::qbeta(tail_p, a[i], total - a[i] + 1)
    i <- a < total
    hi[i] <- stats::qbeta(tail_p, a[i] + 1, total - a[i], lower.tail = FALSE)
    list(point = a / total, lo = lo, hi = hi)
  }
  neg <- band(negative)
  pos <- band(positive)
  bands <- data.frame(type = rep(c("child", "parent"), c(n, k)),
                      parent = c(parent, groups),
                      neg = neg$point, neg_lo = neg$lo, neg_hi = neg$hi,
                      pos = pos$point, pos_lo = pos$lo, pos_hi = pos$hi)
  w <- positive_weight
  mass <- function(a, b) (1 - w) * a + w * b
  posterior <- function(a, b) {
    den <- mass(a, b)
    ifelse(den > 0, w * b / den, NA_real_)
  }
  m <- mass(neg$point, pos$point)
  ml <- mass(neg$lo, pos$lo)
  mh <- mass(neg$hi, pos$hi)
  q <- posterior(neg$point, pos$point)
  lo <- posterior(neg$hi, pos$lo)
  hi <- posterior(neg$lo, pos$hi)
  variance <- function(p) p * (1 - p)
  v <- variance(q)
  vl <- pmin(variance(lo), variance(hi))
  vh <- variance(pmin(hi, pmax(lo, 0.5)))
  i <- seq_len(n)
  j <- parent_row
  single <- tabulate(id, nbins = k)[id] == 1L
  states <- data.frame(parent = parent, mass = m[i], p = q[j], q = q[i],
                       q_lo = lo[i], q_hi = hi[i],
                       coarse = v[j], refined = v[i], change = v[i] - v[j],
                       lower = ifelse(single, 0, vl[i] - vh[j]),
                       upper = ifelse(single, 0, vh[i] - vl[j]),
                       gain = (q[i] - q[j])^2)
  states$contribution <- ifelse(m[i] == 0, 0, m[i] * states$gain)

  part <- function(g) {
    r <- n + g
    index <- rows[[g]]
    lower <- 0
    upper <- min(mh[r] * vh[r], 0.25)
    if (length(index) == 1L) upper <- 0
    if (length(index) > 1L && ml[r] > 0) {
      pair_upper <- 0
      for (a in index[-length(index)]) {
        b <- index[index > a]
        near <- pmax(0, lo[a] - hi[b], lo[b] - hi[a])
        far <- pmax(hi[b] - lo[a], hi[a] - lo[b])
        lower <- lower + sum(ml[a] * ml[b] * near^2 / mh[r])
        pair_upper <- pair_upper + sum(mh[a] * mh[b] * far^2 / ml[r])
      }
      upper <- min(upper, pair_upper)
    }
    data.frame(parent = groups[g], mass = m[r], p = q[r],
               p_lo = lo[r], p_hi = hi[r],
               contribution = sum(states$contribution[index]),
               lower = lower, upper = upper)
  }
  parents <- do.call(rbind, lapply(seq_len(k), part))
  risk <- data.frame(coarse = sum(m[n + seq_len(k)] * v[n + seq_len(k)],
                                  na.rm = TRUE),
                     refined = sum(m[i] * v[i], na.rm = TRUE),
                     gain = sum(states$contribution),
                     lower = sum(parents$lower),
                     upper = min(variance(w), sum(parents$upper)))
  list(risk = risk, states = states, parents = parents, bands = bands,
       alpha = alpha)
}
