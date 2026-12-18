#' Find the tolerance range for each direction
#'
#' For each direction, find the tolerances at which it stays compatible
#' with a set of simultaneous loss contrasts. The result also bounds the
#' two tolerances at which the preferred direction switches.
#'
#' @inheritParams width_set
#' @details Let H[i,j] bound loss(j) minus loss(i) after shortest-path
#'   closure. The rule chooses R if its loss is within the tolerance of the
#'   smallest loss, otherwise B if its loss is, and otherwise an expansion.
#'   Each row of H can be attained simultaneously by translating that row
#'   into the unit interval. This gives exact bounds for the two switching
#'   thresholds over the difference constraints in real arithmetic.
#'   A positive pad widens individual edges before closure. All tolerance
#'   statements share the input coverage event. No independence between
#'   contrasts is needed. Marginal ranges need not form a joint rectangle.
#' @return A list with
#'   \describe{
#'     \item{intervals}{Data frame with a row for each direction (R reduce,
#'       B retain, E expand). The direction is compatible for tolerances
#'       from \code{lower}, inclusive, to \code{upper}, exclusive, unless
#'       \code{empty} is \code{TRUE}. An infinite upper endpoint means
#'       that no tolerance is too large.}
#'     \item{thresholds}{Data frame with limits for the expansion
#'       threshold, below which the rule expands, and the reduction
#'       threshold, from which it reduces.}
#'     \item{fixed}{Data frame with limits, for each expansion, on the
#'       smaller of its gains over the reduced and the reference rule.}
#'     \item{upper}{Matrix of upper limits on loss(column) minus loss(row)
#'       after closure.}
#'     \item{reduced, reference}{The names supplied.}
#'   }
#' @seealso \code{\link{width_set}} for one tolerance and
#'   \code{\link{common_expansion}} to combine sites.
#' @examples
#' ci <- data.frame(from = "P", to = c("B", "R"),
#'                  lower = c(.02, .03), upper = c(.04, .06))
#' width_frontier(c("R", "B", "P"), ci)$intervals
#' @export
width_frontier <- function(models, contrasts, reduced = "R", reference = "B",
                           pad = 1e-12) {
  h <- closed_contrasts(models, contrasts, reduced, reference, pad)
  c(frontier_ranges(h, reduced, reference),
    list(upper = h, reduced = reduced, reference = reference))
}

#' Assess a single fixed expansion across evaluation sites
#'
#' Ask whether a single fitted expansion improves on both simpler rules by
#' more than a margin at every site, and contrast this with letting each
#' site keep its own best expansion.
#'
#' @param frontiers A named list of results from
#'   \code{\link{width_frontier}}, with one element per site. Each model
#'   name must denote the same fitted model at every site, and the outcome
#'   definition, loss and class weights must be the same throughout. Use
#'   jointly valid input intervals that account for all sites and contrasts.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule. An expansion is supported
#'   when the lower limit of its gain over both simpler rules exceeds the
#'   tolerance at every site.
#' @details The common threshold is the largest, over expansions, of the
#'   smallest gain of that expansion over both simpler rules at all sites,
#'   or zero if this is negative. The adaptive threshold allows a different
#'   expansion at each site. The limits are simultaneous outer bounds. An
#'   inconclusive result does not establish equivalence. Names alone cannot
#'   verify that identical models were applied at different sites. With a
#'   single site the two thresholds are the same quantity, and both rows
#'   report the tighter of the two sets of limits.
#' @return A list with
#'   \describe{
#'     \item{fixed}{Data frame with limits, for each expansion, on its
#'       smallest gain over both simpler rules across all sites.}
#'     \item{supported}{Names of the expansions whose lower limit strictly
#'       exceeds the margin. Possibly empty.}
#'     \item{thresholds}{Data frame with limits on two non-negative
#'       thresholds. The common threshold requires the same expansion at
#'       every site. The adaptive threshold lets each site use its own.}
#'   }
#' @seealso \code{\link{width_frontier}}, \code{\link{relation_gain}}
#' @examples
#' ci <- data.frame(from = "A", to = c("R", "B"), lower = .04, upper = .06)
#' f <- width_frontier(c("R", "B", "A"), ci)
#' common_expansion(list(first = f, second = f))$supported
#' @export
common_expansion <- function(frontiers, margin = 0.01) {
  scalar_check(margin, "margin", 0)
  sites <- names(frontiers)
  if (!is.list(frontiers) || !length(frontiers) || is.null(sites) ||
      anyNA(sites) || any(!nzchar(sites)) || anyDuplicated(sites)) {
    stop("Supply a named list with one frontier per site.", call. = FALSE)
  }
  first <- frontiers[[1L]]
  valid <- function(z) {
    if (!is.list(z) || !is.data.frame(z$fixed) || !is.data.frame(z$thresholds) ||
        !all(c("model", "lower", "upper") %in% names(z$fixed)) ||
        !all(c("threshold", "lower", "upper") %in% names(z$thresholds)) ||
        !identical(z$thresholds$threshold, c("expansion", "reduction"))) {
      return(FALSE)
    }
    ok <- function(x) {
      is.numeric(x$lower) && is.numeric(x$upper) &&
        all(is.finite(x$lower) & is.finite(x$upper) & x$lower >= -1 &
              x$upper <= 1 & x$lower <= x$upper)
    }
    ids <- z$fixed$model
    length(ids) > 0L && is.character(ids) && !anyNA(ids) &&
      all(nzchar(ids)) && !anyDuplicated(ids) &&
      identical(first$reduced, z$reduced) && identical(first$reference, z$reference) &&
      setequal(first$fixed$model, ids) && ok(z$fixed) && ok(z$thresholds)
  }
  if (!all(vapply(frontiers, valid, logical(1)))) {
    stop("Each element of frontiers must be a width_frontier() result ",
         "with the same reduced rule, reference and expansions.",
         call. = FALSE)
  }
  ids <- first$fixed$model
  limits <- function(key) {
    z <- lapply(frontiers, function(x) x$fixed[[key]][match(ids, x$fixed$model)])
    do.call(pmin, unname(z))
  }
  fixed <- data.frame(model = ids, lower = limits("lower"), upper = limits("upper"))
  threshold <- function(key) {
    c(max(0, fixed[[key]]),
      min(vapply(frontiers, function(x) x$thresholds[[key]][1L], numeric(1))))
  }
  lower <- threshold("lower")
  upper <- threshold("upper")
  if (length(frontiers) == 1L) {
    lower[] <- max(lower)
    upper[] <- min(upper)
  }
  list(fixed = fixed, supported = ids[fixed$lower > margin],
       thresholds = data.frame(rule = c("common", "adaptive"),
                               lower = lower, upper = upper))
}
