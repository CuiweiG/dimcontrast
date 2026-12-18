# Paired risks. Edges are upper bounds on row loss minus column loss.

valid_ids <- function(x, n) {
  is.character(x) && length(x) == n && !anyNA(x) &&
    all(nzchar(trimws(x))) && !anyDuplicated(x)
}

# Inputs that describe the same records carry no identifiers, or the same
# unique ones in the same order.
check_ids <- function(x, what, fix) {
  ids <- lapply(x, function(v) if (is.null(dim(v))) names(v) else rownames(v))
  first <- ids[[1L]]
  if (!all(vapply(ids, identical, logical(1), first))) {
    stop("Row identifiers differ between ", what, ". ", fix, call. = FALSE)
  }
  if (!is.null(first) && !valid_ids(first, length(first))) {
    stop("Row identifiers on ", what, " must be unique, non-missing and ",
         "non-blank. ", fix, call. = FALSE)
  }
  invisible(first)
}

select_ids <- function(x, universe, what) {
  if (!length(x) || !valid_ids(x, length(x)) || !all(x %in% universe)) {
    stop(what, " must contain distinct, known candidate names.", call. = FALSE)
  }
  match(x, universe)
}

scalar_check <- function(x, name, lower = 0, upper = Inf, int = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (int && x != floor(x))) {
    what <- if (int) "whole number" else "number"
    rule <- if (is.finite(upper)) {
      paste("a single", what, "between", format(lower), "and", format(upper))
    } else if (lower == 0) {
      paste("a single non-negative", what)
    } else {
      paste("a single", what, "of at least", format(lower))
    }
    stop(name, " must be ", rule, ".", call. = FALSE)
  }
  as.numeric(x)
}

alpha_check <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }
  as.numeric(alpha)
}

# A tolerance covers floating-point arithmetic only. Tested directions use
# an additional comparison tolerance. Risk units are fixed on [0, 1].
close_dist <- function(x) {
  n <- nrow(x)
  tol <- 256 * .Machine$double.eps * n
  if (any(x < -1 - tol) || any(diag(x) < -tol)) {
    stop("Contradictory bounds for losses in [0, 1].", call. = FALSE)
  }
  x <- pmin(x, 1)
  diag(x) <- 0
  for (i in seq_len(n)) {
    z <- outer(x[, i], x[i, ], "+")
    x <- pmin(x, z)
    if (any(diag(x) < -tol)) {
      stop("Inconsistent risk differences (negative cycle).", call. = FALSE)
    }
    diag(x) <- 0
  }
  x
}

#' Construct the simultaneous region for risk differences
#'
#' Give one square matrix per named population. Entry (i, j) is an upper
#' bound on risk i less risk j. The diagonal is set to zero after checking
#' feasibility. The function closes all differences by shortest paths.
#' @param upper A named list of finite numeric matrices on the loss scale
#'   from zero to one, one per population, or a single matrix, which is
#'   treated as one population called \code{"overall"}. Give identical candidate
#'   row and column names.
#' @param allowance Non-negative allowance, in loss units, for each
#'   population.
#'   Use a single value or a named vector. The score subtracts this amount
#'   from each local excess before taking the maximum.
#' @return An object of class \code{risk_region}, a list with
#'   \describe{
#'     \item{d}{Named list with one closed matrix per population. Entry
#'       (i, j) is an upper limit for risk i less risk j.}
#'     \item{allowance}{Named vector of allowances by population.}
#'     \item{group_low, group_high}{Matrices with a row per candidate and a
#'       column per population. They give the smallest and the largest
#'       possible excess risk over the best candidate in that population.}
#'     \item{lower, upper}{Named vectors with the smallest and the largest
#'       possible value of each candidate's worst excess across
#'       populations, after subtracting the allowances.}
#'     \item{models, groups}{Candidate and population names.}
#'   }
#' @details Each matrix represents inequalities between risks. The
#'   supplied bounds are capped at one and closed by shortest paths; a
#'   negative cycle indicates conflicting inequalities.
#'   Simultaneous coverage of supplied limits is the caller's responsibility.
#'   \code{\link{width_set}} stores its closed matrix the other way round,
#'   with entry (i, j) bounding loss j less loss i.
#' @seealso \code{\link{paired_region}} to build a region from losses.
#' @examples
#' a <- c(narrow = .14, current = .18, wide = .22)
#' risk_region(outer(a, a, "-"))
#' @export
risk_region <- function(upper, allowance = 0) {
  if (is.matrix(upper)) upper <- list(overall = upper)
  ng <- length(upper)
  groups <- names(upper)
  if (!is.list(upper) || !ng || !valid_ids(groups, ng)) {
    stop("Supply a named list of risk difference matrices.", call. = FALSE)
  }
  a <- rownames(upper[[1]])
  n <- length(a)
  if (n < 2L || !valid_ids(a, n)) {
    stop("At least two distinct candidate names are required.", call. = FALSE)
  }
  ok <- function(x) {
    is.matrix(x) && is.numeric(x) && all(is.finite(x)) &&
      identical(a, rownames(x)) && identical(a, colnames(x))
  }
  if (!all(vapply(upper, ok, logical(1)))) {
    stop("Every matrix must be finite, with matching candidate names, in ",
         "the same order, on its rows and columns.", call. = FALSE)
  }
  if (!is.numeric(allowance) || !is.null(dim(allowance)) ||
      any(!is.finite(allowance)) || any(allowance < 0 | allowance > 1)) {
    stop("Allowances must be between 0 and 1.", call. = FALSE)
  }
  if (length(allowance) == 1L && is.null(names(allowance))) {
    allowance <- stats::setNames(rep(allowance, ng), groups)
  } else if (valid_ids(names(allowance), ng) &&
             setequal(names(allowance), groups)) {
    allowance <- allowance[groups]
  } else {
    stop("Allowances must be scalar or match the population names.",
         call. = FALSE)
  }
  d <- lapply(upper, close_dist)
  ell <- vapply(d, function(x) -apply(x, 2, min), numeric(n))
  high <- vapply(d, function(x) apply(x, 1, max), numeric(n))
  dimnames(ell) <- dimnames(high) <- list(a, groups)
  lower <- apply(sweep(ell, 2, allowance, "-"), 1, max)
  higher <- apply(sweep(high, 2, allowance, "-"), 1, max)
  structure(list(d = d, allowance = allowance, group_low = ell,
                 group_high = high, lower = lower, upper = higher,
                 models = a, groups = groups),
            class = "risk_region")
}

validate_region <- function(x) {
  if (!inherits(x, "risk_region")) {
    stop("Use a region returned by risk_region() or paired_region().",
         call. = FALSE)
  }
}

# For a fixed challenger, minimise its score first. In a binding
# population a single column dominates all of its alternatives.
column_choices <- function(region, challenger, rows) {
  h <- region$lower[challenger] + region$allowance
  lapply(seq_along(region$d), function(k) {
    d <- region$d[[k]]
    low <- region$group_low[, k]
    # Restrict to possible local best models. Retaining extra columns when
    # rounded is harmless when we subtract their actual minimum.
    best <- which(low <= 1e-12)
    if (!length(best)) stop("No feasible local minimiser.", call. = FALSE)
    rel <- sweep(d[rows, best, drop = FALSE], 2, low[best], "+") - h[k]
    ans <- pmin(rel, d[rows, challenger])
    colnames(ans) <- as.character(best)
    ans
  })
}

# Remove a column only when the same group offers a dominating column
# simultaneously for every row. Ties retain the first available index.
pare_columns <- function(x) {
  if (ncol(x) == 1L) return(x)
  mx <- apply(x, 1, max)
  all_best <- which(colSums(x == mx) == nrow(x))
  if (length(all_best)) return(x[, all_best[1], drop = FALSE])
  keep <- rep(TRUE, ncol(x))
  for (j in seq_len(ncol(x))) {
    if (keep[j]) {
      rivals <- which(keep & seq_along(keep) != j)
      if (length(rivals) && any(colSums(x[, rivals, drop = FALSE] >= x[, j]) ==
                                 nrow(x))) {
        keep[j] <- FALSE
      }
    }
  }
  x[, keep, drop = FALSE]
}

# Evaluate each worst excess in a fully specified risk table.
scores <- function(x, allowance) {
  opt <- apply(x, 2L, min)
  apply(sweep(x, 2L, opt + allowance, "-"), 1L, max)
}

# A node stores lower bounds already secured by earlier columns. Its
# upper bound lets each row choose its own remaining reference columns.
# Traverse only branches that can improve the current common certificate.
column_search <- function(choices, max_nodes) {
  z <- lapply(choices, pare_columns)
  n <- nrow(z[[1]])
  sizes <- vapply(z, ncol, integer(1))
  order0 <- order(sizes, seq_along(sizes))
  z <- z[order0]
  pick <- vapply(z, function(x) which.max(apply(x, 2, min)), integer(1))
  current <- rep(-Inf, n)
  singletons <- sum(sizes == 1L)
  if (singletons) {
    for (j in seq_len(singletons)) current <- pmax(current, z[[j]][, 1])
  }
  m <- length(z)
  allocation <- function(w) {
    v <- integer(m)
    for (k in seq_len(m)) {
      v[order0[k]] <- as.integer(colnames(z[[k]])[w[k]])
    }
    v
  }
  if (singletons == m) {
    val <- min(current)
    return(list(value = val, upper = val, arg = allocation(pick),
                visited = 1L, exact = TRUE))
  }
  start <- singletons + 1L
  suf <- vector("list", m + 1L)
  suf[[m + 1L]] <- rep(-Inf, n)
  vals <- current
  for (j in m:start) {
    suf[[j]] <- pmax(suf[[j + 1L]], apply(z[[j]], 1L, max))
    vals <- pmax(vals, z[[j]][, pick[j]])
  }
  # walk() updates these fields in place.
  st <- new.env(parent = emptyenv())
  st$best <- min(vals)
  st$result <- pick
  st$unvisited <- -Inf
  st$visits <- 0
  walk <- function(j, values, path) {
    ub <- min(pmax(values, suf[[j]]))
    if (ub <= st$best) return(NULL)
    if (st$visits >= max_nodes) {
      st$unvisited <- max(st$unvisited, ub)
      return(NULL)
    }
    st$visits <- st$visits + 1
    if (j > m) {
      st$best <- ub
      st$result <- path
      return(NULL)
    }
    x <- z[[j]]
    look <- apply(pmax(x, pmax(values, suf[[j + 1L]])), 2, min)
    for (u in order(look, decreasing = TRUE)) {
      if (look[u] <= st$best) break
      path[j] <- u
      walk(j + 1L, pmax(values, x[, u]), path)
      if (st$best >= ub) break
    }
    NULL
  }
  # Each population that keeps more than one column after paring adds one
  # level of recursion to walk(). With more than 120 such populations the
  # search is skipped as a guard against deep recursion; the bound at the
  # root is then reported as the upper limit and the initial choice as the
  # attained value.
  if (m - singletons > 120L) {
    st$unvisited <- min(pmax(current, suf[[start]]))
  } else {
    walk(start, current, pick)
  }
  list(value = st$best, upper = max(st$best, st$unvisited),
       arg = allocation(st$result), visited = st$visits,
       exact = st$unvisited <= st$best)
}

# A witness is an admissible table of risks. Its columns need not equal
# the empirical probabilities or the fitted predictions.
make_witness <- function(region, j, ix) {
  w <- matrix(0, length(region$models), length(region$groups),
              dimnames = list(region$models, region$groups))
  for (g in seq_along(region$d)) {
    x <- region$d[[g]]
    cut <- region$lower[j] + region$allowance[g]
    a <- x[, ix[g]] + region$group_low[ix[g], g]
    col <- pmin(a, x[, j] + cut)
    w[, g] <- col - min(col)
  }
  w
}

upper_gap <- function(region, rows, others, max_nodes) {
  best <- limit <- -Inf
  visited <- 0
  for (j in others) {
    z <- column_choices(region, j, rows)
    a <- column_search(z, max_nodes)
    limit <- max(limit, a$upper)
    visited <- visited + a$visited
    if (a$value > best) {
      who <- j
      arg <- a$arg
      best <- a$value
    }
  }
  w <- make_witness(region, who, arg)
  h <- scores(w, region$allowance)
  val <- min(h[rows]) - min(h[others])
  if (val < best - 1e-10 || val > limit + 1e-10) {
    stop("Witness not compatible with computed endpoints.", call. = FALSE)
  }
  list(bound = unname(max(limit, val)), attained = unname(val),
       exact = val >= limit - 1e-12, witness = w, nodes = visited)
}

#' Bound the advantage of a family of candidates
#'
#' Compare the lowest worst excess among candidates in two families.
#' Negative values favour the first family. Excess risk in each population
#' is always measured against the best of all candidates in the region,
#' not only those in the two families.
#' @param region An object of class \code{risk_region} from
#'   \code{\link{risk_region}} or \code{\link{paired_region}}.
#' @param family,against Non-empty vectors of candidate names. By default
#'   the second family is the complement of the first.
#' @param max_nodes Maximum search nodes per challenger. If the limit is
#'   reached, an outer bound is returned together with an attained inner
#'   value.
#' @return A list with
#'   \describe{
#'     \item{lower, upper}{Limits for the best score in \code{family} less
#'       the best score in \code{against}. The score of a candidate is its
#'       worst excess risk across populations after allowances.}
#'     \item{exact}{\code{TRUE} if both limits are attained inside the
#'       region, up to floating-point error. \code{FALSE} if the search
#'       stopped at \code{max_nodes}.}
#'     \item{attained}{Named vector with the inner endpoints that were
#'       reached by explicit tables of risks.}
#'     \item{witness}{List with two matrices of risks, \code{lower} and
#'       \code{upper}, that attain the inner endpoints. Rows are
#'       candidates and columns are populations.}
#'     \item{nodes}{Named vector with the number of search nodes visited
#'       for each endpoint.}
#'   }
#' @details The score of a family is the score of its best candidate, where
#'   each candidate is one model used in every population. The two families
#'   may share candidates. A positive lower bound
#'   excludes the first family. At a search limit the reported range can be
#'   conservative. The witnesses attain the inner limits, which need not be
#'   identified by the data.
#' @seealso \code{\link{decide_dimension}}
#' @examples
#' x <- c(narrow = .14, current = .18, wide = .22)
#' r <- risk_region(outer(x, x, "-"))
#' family_gap(r, "narrow")$upper
#' @export
family_gap <- function(region, family, against = NULL, max_nodes = 100000) {
  validate_region(region)
  max_nodes <- scalar_check(max_nodes, "max_nodes", int = TRUE)
  if (is.null(against)) against <- setdiff(region$models, family)
  ix <- select_ids(family, region$models, "family")
  jx <- select_ids(against, region$models, "against")
  lo <- upper_gap(region, jx, ix, max_nodes)
  hi <- upper_gap(region, ix, jx, max_nodes)
  list(lower = -lo$bound, upper = hi$bound,
       exact = lo$exact && hi$exact,
       attained = c(lower = -lo$attained, upper = hi$attained),
       witness = list(lower = lo$witness, upper = hi$witness),
       nodes = c(lower = lo$nodes, upper = hi$nodes))
}
