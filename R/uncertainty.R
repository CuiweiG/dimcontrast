# Fixed evaluation sample, one row per independent unit.

bet_grid <- function() {
  lambda <- c(.999, .88, .65, .45, .30, .20, .125, .08, .05,
              .03, .02, .01, .005, .002, .001)
  prior <- c(5, 3, 3, 3, 3, 2, 2, 2, 1, 1, 1, .5, .5, .25, .25)
  list(lambda = lambda, log_prior = log(prior / sum(prior)))
}

# AM-GM bound on the product of expectations. We test the upper end of
# the contrast. Inverting the mixture from above preserves coverage.
bet_upper <- function(delta, w, log_inv, rule = bet_grid()) {
  n <- length(w)
  cap <- max(w)
  y <- delta * (w / cap)
  grid <- rule$lambda
  score <- colSums(log1p(-outer(y, grid))) + rule$log_prior - log_inv
  ratio <- grid / (n * cap)
  reject <- function(mu) {
    f <- score - n * log1p(-ratio * mu)
    any(f > 0) || sum(exp(f)) >= 1
  }
  top <- 1
  if (!reject(top)) return(top)
  low <- max(-1, sum(w * delta))
  for (k in seq_len(46L)) {
    mid <- (top + low) / 2
    if (reject(mid)) top <- mid else low <- mid
  }
  min(1, top + 1e-13)
}

loss_matrix <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || nrow(x) < 1L || ncol(x) < 2L ||
      any(!is.finite(x)) || min(x) < 0 || max(x) > 1 ||
      !valid_ids(colnames(x), ncol(x))) {
    stop("Use a finite numeric loss matrix in [0, 1] with distinct column names.",
         call. = FALSE)
  }
  x
}

# A row can belong to several groups. Independence is used within each
# column separately. Weights are fixed by the evaluation design.
weights_for <- function(group, weights, n) {
  if (is.null(group)) {
    group <- matrix(TRUE, n, 1L, dimnames = list(NULL, "overall"))
  } else if (is.matrix(group)) {
    if (!is.logical(group) || nrow(group) != n || ncol(group) < 1L ||
        anyNA(group) || !valid_ids(colnames(group), ncol(group))) {
      stop("A group matrix must be logical with named, non-missing columns.",
           call. = FALSE)
    }
  } else {
    if (!(is.character(group) || is.factor(group)) ||
        length(group) != n || anyNA(group) ||
        any(!nzchar(trimws(as.character(group))))) {
      stop("group must be a character vector or factor with one ",
           "population label per row, or a named logical membership matrix.",
           call. = FALSE)
    }
    labels <- if (is.factor(group)) levels(group) else unique(group)
    if (!valid_ids(labels, length(labels))) {
      stop("Population labels must be distinct and non-empty.", call. = FALSE)
    }
    group <- outer(as.character(group), labels, "==")
    colnames(group) <- labels
  }
  if (is.null(weights)) weights <- rep(1, n)
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    stop("Weights must be finite and non-negative.", call. = FALSE)
  }
  if (!is.null(dim(weights))) {
    if (!identical(dim(weights), dim(group)) ||
        !identical(colnames(weights), colnames(group))) {
      stop("Matrix weights must match the groups in size and order.",
           call. = FALSE)
    }
  } else if (length(weights) != n) {
    stop("Use one weight per row.", call. = FALSE)
  }
  w <- group * weights
  totals <- colSums(w)
  if (any(!is.finite(totals)) || any(totals <= 0)) {
    stop("Each named group must have finite positive weight.", call. = FALSE)
  }
  sweep(w, 2L, totals, "/")
}

paired_matrix <- function(x, w, log_inv, method) {
  estimates <- as.vector(crossprod(w, x))
  d <- outer(estimates, estimates, "-")
  n <- ncol(x)
  dimnames(d) <- list(colnames(x), colnames(x))
  if (method == "hoeffding") {
    d <- pmin(d + sqrt(2 * sum(w^2) * log_inv), 1)
    diag(d) <- 0
  } else {
    for (a in seq_len(n)) {
      for (b in seq_len(n)) {
        if (a != b) {
          d[a, b] <- bet_upper(x[, a] - x[, b], w, log_inv)
        }
      }
    }
  }
  d
}

#' Compare frozen predictions simultaneously across populations
#'
#' Supply paired losses computed on data independent of training and tuning.
#' Each row represents an independent unit within every population to which
#' it belongs. Weights and memberships must be fixed by design, or valid
#' conditional on prespecified strata with independent draws within them.
#' The limits concern the weighted mean of the units' expected losses,
#' conditional on the evaluation design.
#' @param loss Numeric matrix with rows for independent units, columns for
#'   candidates, values in [0, 1] and unique candidate names.
#' @param group Population labels as a character vector or factor with
#'   one entry per row, or a named logical membership matrix with a column
#'   per population. With no labels a single population is used. These are
#'   populations to be compared, each with its own share of \code{alpha}.
#'   They are not clusters of dependent records. Average the losses within
#'   each independent unit before calling the function. With equal weights
#'   the target is then the mean over units. To target the mean over
#'   records, as \code{\link{compare_widths}} does with \code{cluster}, pass
#'   the number of records in each unit as \code{weights}.
#' @param weights Optional non-negative vector of weights or matrix matching
#'   the group columns. Normalised within each population.
#' @param alpha Family error probability in (0, 1).
#' @param method \code{"betting"} for the fixed-sample betting limits, or
#'   \code{"hoeffding"} for a weighted Hoeffding bound. Choose before
#'   inspecting the evaluation outcomes.
#' @inheritParams risk_region
#' @return An object of class \code{risk_region} with the elements
#'   described for \code{\link{risk_region}} and, in addition,
#'   \describe{
#'     \item{estimate}{Matrix of weighted mean losses with a row per
#'       candidate and a column per population.}
#'     \item{n}{Number of units with positive weight in each population.}
#'     \item{n_eff}{Effective sample size, the reciprocal of the sum of
#'       squared normalised weights.}
#'     \item{alpha, comparisons, method}{Family error probability, number
#'       of one-sided comparisons sharing it and the method used.}
#'   }
#'   Entry (i, j) of \code{d[[g]]} is a simultaneous upper limit for the
#'   mean loss of candidate i less that of candidate j in population g.
#' @details Row order must agree across all inputs. Within each
#'   population the betting method inverts a fixed mixture of one-sided
#'   product tests of weighted paired differences. It applies at a fixed
#'   evaluation design. Simultaneous validity uses a union bound over
#'   all ordered pairs and populations. Repeated assessments of the same
#'   independent unit are not independent evaluation rows.
#' @references
#' Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded
#' random variables by betting. \emph{Journal of the Royal Statistical
#' Society Series B}, 86, 1--27. \doi{10.1093/jrsssb/qkad009}
#'
#' Hoeffding, W. (1963). Probability inequalities for sums of bounded random
#' variables. \emph{Journal of the American Statistical Association}, 58,
#' 13--30. \doi{10.1080/01621459.1963.10500830}
#' @seealso \code{\link{decide_dimension}}, \code{\link{family_gap}},
#'   \code{\link{restrict_region}}
#' @examples
#' x <- cbind(raw = rep(.3, 200), wide = rep(.15, 200))
#' z <- paired_region(x)
#' z$d$overall
#' @export
paired_region <- function(loss, group = NULL, weights = NULL, alpha = 0.05,
                          method = c("betting", "hoeffding"), allowance = 0) {
  x <- loss_matrix(loss)
  alpha <- alpha_check(alpha)
  method <- match.arg(method)
  w <- weights_for(group, weights, nrow(x))
  m <- ncol(x)
  count <- as.double(m) * (m - 1) * ncol(w)
  log_inv <- log(count) - log(alpha)
  limits <- lapply(seq_len(ncol(w)), function(g) {
    i <- w[, g] > 0
    paired_matrix(x[i, , drop = FALSE], w[i, g], log_inv, method)
  })
  names(limits) <- colnames(w)
  r <- risk_region(limits, allowance)
  r$estimate <- crossprod(x, w)
  r$n <- colSums(w > 0)
  r$n_eff <- 1 / colSums(w^2)
  r$alpha <- alpha
  r$comparisons <- count
  r$method <- method
  r
}
