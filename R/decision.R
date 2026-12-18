# Recycle a single unnamed limit over the populations, or reorder a vector
# with one named limit per population. Every limit must lie in [0, 1].
expand_limit <- function(x, groups, name) {
  if (is.numeric(x) && length(x) == 1L && is.null(names(x))) {
    x <- stats::setNames(rep(x, length(groups)), groups)
  }
  if (!is.numeric(x) || !is.null(dim(x)) || !valid_ids(names(x), length(groups)) ||
      !setequal(groups, names(x)) || any(!is.finite(x)) || any(x < 0 | x > 1)) {
    stop(name, " must be a number in [0, 1] or a named value per ",
         "population.", call. = FALSE)
  }
  x[groups]
}

# Upper limit on each fixed candidate's score less the best score among
# the candidates in against.
fixed_limit <- function(region, rows, against) {
  out <- rep(-Inf, length(rows))
  for (c in against) {
    for (k in seq_along(region$d)) {
      v <- region$group_high[rows, k] - region$allowance[k] - region$lower[c]
      out <- pmax(out, pmin(v, region$d[[k]][rows, c]))
    }
  }
  out
}

#' Choose a direction among families of candidates
#'
#' The function first compares the best score within each direction with
#' the best score outside it, where the score of a candidate is its worst
#' excess risk across populations. It then checks whether a fixed candidate
#' of the favoured direction also beats every other direction and meets
#' the harm limits relative to the reference in every population. Each
#' comparison must clear its threshold by more than 1e-10, so a limit that
#' only reaches a threshold certifies nothing. The reference compared with
#' itself is the one exception.
#' @param direction Named character vector assigning each fitted candidate
#'   to a direction. Supply at least two non-empty families. Use labels
#'   such as expand, reduce and retain, assigned before evaluation.
#' @param reference Name of the unchanged reference candidate.
#' @param margin Required strict improvement in the family score. Unlike
#'   the tolerance of \code{\link{compare_widths}}, which favours the simpler
#'   rule, this is a margin of superiority that the favoured direction must
#'   clear.
#' @param harm Maximum permitted loss increase over the reference within
#'   each population, as a number or named vector. The default is zero.
#' @param equivalence Optional non-negative tolerance in the family score.
#'   The returned flag requires that all families be within this amount
#'   of the best. This check is distinct from strict superiority.
#' @inheritParams family_gap
#' @return An object of class \code{dimension_decision}, a list with
#'   \describe{
#'     \item{status}{\code{"certified"} if one candidate of the superior
#'       direction also clears the margin against every other direction and
#'       meets the harm limits, \code{"direction_only"} if a direction is
#'       superior but no fixed candidate qualifies, \code{"equivalent"} if
#'       all directions are within \code{equivalence}, otherwise
#'       \code{"undecided"}.}
#'     \item{direction}{The superior direction, or \code{NA}.}
#'     \item{action}{The certified candidate, or \code{NA}.}
#'     \item{reference}{Name of the reference candidate.}
#'     \item{compatible}{Directions that have not been ruled out.}
#'     \item{equivalent}{Logical flag, \code{NA} without a tolerance.}
#'     \item{families}{Data frame with a row per direction. \code{score}
#'       and \code{difference} are empirical. \code{lower} and
#'       \code{upper} bound the best score in the direction less the best
#'       score outside it. \code{exact}, \code{compatible} and
#'       \code{superior} are logical.}
#'     \item{candidates}{Data frame with a row per candidate, giving its
#'       direction, empirical score, score limits, the largest possible
#'       difference against other directions (\code{fixed_upper}), the
#'       largest increase over the harm limit (\code{max_over_limit}) and
#'       whether it is certified.}
#'     \item{harm_bounds}{Matrix of upper limits for the risk of each
#'       candidate less that of the reference, by population.}
#'     \item{comparisons}{Named list with the \code{\link{family_gap}}
#'       result for each direction.}
#'     \item{margin, harm, equivalence, alpha, method}{The settings used.}
#'   }
#' @details The candidate table reports the largest possible difference
#'   against other families for each fixed model and its largest increase
#'   over the harm limits. The reference compared with itself is known to
#'   meet a zero tolerance. Among qualifying models the rule prefers the
#'   smallest upper score, then the smallest fixed upper gap, then input
#'   order. Several models may qualify; the \code{certified} column of
#'   \code{candidates} marks each of them.
#'   A compatible direction has not been ruled out. It may be unattainable if
#'   the search stopped early or the region is itself a relaxation.
#' @seealso \code{\link{paired_region}}, \code{\link{family_gap}}
#' @examples
#' x <- cbind(raw = rep(.3, 500), wide = rep(.15, 500), pc = rep(.4, 500))
#' directions <- c(raw = "retain", wide = "expand", pc = "reduce")
#' decide_dimension(paired_region(x), directions, "raw")
#' @export
decide_dimension <- function(region, direction, reference, margin = 0, harm = 0,
                             equivalence = NULL, max_nodes = 100000) {
  validate_region(region)
  models <- region$models
  if (!is.character(direction) || !is.null(dim(direction)) ||
      !valid_ids(names(direction), length(models)) ||
      !setequal(names(direction), models) || anyNA(direction) ||
      any(!nzchar(trimws(direction))) || length(unique(direction)) < 2L) {
    stop("Use distinct model names and at least two direction labels.",
         call. = FALSE)
  }
  if (length(reference) != 1L) stop("Choose one reference.", call. = FALSE)
  j <- select_ids(reference, models, "reference")
  margin <- scalar_check(margin, "margin", upper = 1)
  harm <- expand_limit(harm, region$groups, "harm")
  if (!is.null(equivalence)) {
    equivalence <- scalar_check(equivalence, "equivalence", upper = 1)
  }
  direction <- direction[models]
  families <- unique(unname(direction))
  tol <- 1e-10
  n <- length(models)
  upper <- vapply(region$d, function(x) x[, j], numeric(n))
  dimnames(upper) <- list(models, region$groups)
  excess <- apply(sweep(upper, 2, harm, "-"), 1, max)
  # The reference compared with itself is a known zero.
  safe <- excess < -tol
  safe[j] <- TRUE
  fixed <- numeric(n)
  h <- if (is.null(region$estimate)) rep(NA_real_, n) else {
    scores(region$estimate, region$allowance)
  }
  proofs <- stats::setNames(vector("list", length(families)), families)
  summary <- vector("list", length(families))
  for (i in seq_along(families)) {
    name <- families[i]
    keep <- which(direction == name)
    out <- which(direction != name)
    gap <- family_gap(region, models[keep], models[out], max_nodes)
    proofs[[name]] <- gap
    fixed[keep] <- fixed_limit(region, keep, out)
    summary[[i]] <- data.frame(
      direction = name, count = length(keep), score = min(h[keep]),
      difference = min(h[keep]) - min(h[out]), lower = gap$lower,
      upper = gap$upper, exact = gap$exact, compatible = gap$lower <= tol,
      superior = gap$upper < -margin - tol, stringsAsFactors = FALSE
    )
  }
  family <- do.call(rbind, summary)
  pick <- family$direction[family$superior]
  same <- if (is.null(equivalence)) NA else {
    all(pmax(family$upper, 0) < equivalence - tol)
  }
  deploy <- safe & fixed < -margin - tol & direction %in% pick
  candidates <- data.frame(
    model = models, direction = unname(direction), score = unname(h),
    score_lower = unname(region$lower), score_upper = unname(region$upper),
    fixed_upper = fixed, max_over_limit = unname(excess), certified = unname(deploy),
    row.names = NULL, stringsAsFactors = FALSE
  )
  if (length(pick) > 1L) stop("Incompatible superiority statements.",
                              call. = FALSE)
  action <- NA_character_
  if (any(deploy)) {
    ok <- which(deploy)
    first <- order(region$upper[ok], fixed[ok], ok)[1L]
    action <- models[ok[first]]
  }
  status <- if (!is.na(action)) {
    "certified"
  } else if (length(pick)) {
    "direction_only"
  } else if (isTRUE(same)) {
    "equivalent"
  } else {
    "undecided"
  }
  structure(list(status = status,
                 direction = if (length(pick)) pick else NA_character_,
                 action = action, reference = unname(reference),
                 compatible = family$direction[family$compatible],
                 equivalent = same, families = family, candidates = candidates,
                 harm_bounds = upper, comparisons = proofs,
                 margin = margin, harm = harm, equivalence = equivalence,
                 alpha = region$alpha, method = region$method),
            class = "dimension_decision")
}

#' @export
print.dimension_decision <- function(x, ...) {
  cat("Decision ", x$status, "\n", sep = "")
  if (!is.na(x$direction)) cat("Direction ", x$direction, "\n", sep = "")
  if (!is.na(x$action)) cat("Fixed candidate ", x$action, "\n", sep = "")
  if (!is.null(x$alpha)) {
    cat("Simultaneous coverage at least ", format(100 * (1 - x$alpha)),
        "% under the stated design\n", sep = "")
  }
  cat("A negative difference favours the displayed direction.\n")
  print(x$families, row.names = FALSE)
  invisible(x)
}
