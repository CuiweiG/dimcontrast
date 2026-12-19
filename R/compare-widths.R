#' Compare reduced, reference and expanded predictions on the same records
#'
#' Evaluate one reduced score, one reference score and one or more expanded
#' scores on a held-out sample with a binary outcome. The function estimates
#' the class-weighted Brier loss of every score, gives simultaneous
#' confidence limits for the loss contrasts and reports which of the three
#' directions (reduce, retain or expand) remain compatible with the stated
#' tolerance.
#'
#' @param y Numeric zero-one outcome vector with at least two records in
#'   each class.
#' @param reduced,reference Numeric vectors of frozen scores in [0, 1].
#' @param expanded Numeric matrix or data frame with one named column per
#'   expansion. Names must be distinct and cannot be R or B. For one model
#'   use \code{cbind(A = x)}.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule.
#' @param positive_weight Prespecified weight of the positive class in
#'   [0, 1]. The default 0.5 gives a class-balanced Brier loss, the mean of
#'   the two class-specific mean squared errors. Use the prevalence of the
#'   target population for the usual Brier score. If that prevalence is
#'   estimated from these records, its uncertainty is not reflected in the
#'   limits.
#' @param cluster Optional vector of cluster identifiers, one per record
#'   and aligned with \code{y}, such as a patient identifier. Records in one
#'   cluster may be dependent. Different clusters must be independent. Use
#'   a single vector of character, numeric or factor labels. This is not a
#'   population label as in \code{\link{paired_region}}.
#' @param comparisons Total number of two-sided contrasts to cover jointly.
#'   Default is one plus twice the number of expansions for this assessment.
#'   Increase it to include all other planned sites, outcomes and contrasts.
#' @param alpha Family error probability in (0, 1).
#' @details Fit and freeze all rules before evaluation. The rows of all
#'   inputs must refer to the same records in the same order. If any of
#'   \code{y}, \code{reduced}, \code{reference} and \code{expanded} carries
#'   names (row names for \code{expanded}), all four must carry the same
#'   unique names in the same order. Scores returned by \code{predict()} are
#'   often named after the rows of the data; give \code{y} the same names,
#'   or drop them with \code{unname()} on the vectors and
#'   \code{rownames(expanded) <- NULL} on the matrix. \code{cluster} refers
#'   to the rows in the same order and, if named, must carry the names of
#'   \code{y}.
#'
#'   The rule prefers the simplest adequate score: reduce if the loss of
#'   the reduced score is within \code{margin} of the smallest loss,
#'   otherwise retain the reference if its loss is within \code{margin},
#'   otherwise expand. The function applies this rule to every vector of
#'   losses allowed by the simultaneous limits and returns each direction
#'   that can result.
#'
#'   The limits come from the betting method, conditional on the observed
#'   class labels and the class weights. If \code{cluster} is supplied, the
#'   basic observations are cluster averages, each carrying the total weight
#'   of its records, so the limits still concern the losses reported in
#'   \code{loss}. Dependence within a cluster may be arbitrary; independence
#'   is needed only between clusters. This is not a survey-weighted analysis.
#'   Do not use pooled cross-validation scores for confirmatory inference.
#' @return An object of class \code{width_comparison}, a list with
#'   \describe{
#'     \item{decision}{\code{"reduce"}, \code{"retain"} or \code{"expand"}
#'       if exactly one direction is compatible, otherwise
#'       \code{"withhold"}.}
#'     \item{possible}{Compatible direction codes. R means reduce, B retain
#'       and E expand.}
#'     \item{empirical}{Direction code chosen by the observed losses.}
#'     \item{loss}{Named vector of class-weighted Brier losses.}
#'     \item{thresholds}{Observed switching tolerances for expansion and
#'       reduction.}
#'     \item{frontier}{Result of \code{\link{width_frontier}} for these
#'       contrasts.}
#'     \item{contrasts}{Data frame of simultaneous contrasts with columns
#'       \code{from}, \code{to}, \code{gain}, \code{lower} and
#'       \code{upper}. A positive gain means that loss(to) exceeds
#'       loss(from).}
#'     \item{margin, positive_weight, comparisons, alpha}{The settings
#'       used.}
#'     \item{records, units}{Number of records, and number of independent
#'       units with positive weight.}
#'   }
#'   A unique direction may still leave uncertainty about which expansion
#'   to use.
#' @references
#' Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded
#' random variables by betting. \emph{Journal of the Royal Statistical
#' Society Series B}, 86, 1--27. \doi{10.1093/jrsssb/qkad009}
#' @seealso \code{\link{plot.width_comparison}} to draw the result,
#'   \code{\link{prediction_gain}} for a single contrast,
#'   \code{\link{width_frontier}} for the tolerance ranges,
#'   \code{\link{common_expansion}} for several sites and
#'   \code{\link{replacement_gain}} for the gain over the best fixed mixture
#'   of two rival rules.
#' @examples
#' y <- rep(0:1, 6)
#' out <- compare_widths(y, rep(.5, 12), .4 + .2 * y,
#'                       cbind(A = .3 + .4 * y))
#' out
#' out$possible
#' out$frontier$thresholds
#' @export
compare_widths <- function(y, reduced, reference, expanded, margin = 0.01,
                           positive_weight = 0.5, cluster = NULL,
                           comparisons = NULL, alpha = 0.05) {
  scalar_check(margin, "margin", 0)
  scalar_check(positive_weight, "positive_weight", 0, 1)
  alpha_check(alpha)
  n <- length(y)
  plain <- function(x) {
    is.numeric(x) && !is.object(x) && is.null(dim(x)) &&
      length(x) == n && all(is.finite(x))
  }
  if (!plain(y) || !all(y %in% 0:1) || min(sum(y == 1), sum(y == 0)) < 2) {
    stop("y must be a numeric vector of zeros and ones with at least two ",
         "records in each class.", call. = FALSE)
  }
  if (!plain(reduced) || !plain(reference) ||
      any(c(reference, reduced) < 0 | c(reference, reduced) > 1)) {
    stop("reduced and reference must be numeric vectors of scores in [0, 1], ",
         "one per record.", call. = FALSE)
  }
  if (is.data.frame(expanded)) expanded <- as.matrix(expanded)
  added <- colnames(expanded)
  if (!is.matrix(expanded) || !is.numeric(expanded) || nrow(expanded) != n ||
      !ncol(expanded) || is.null(added) || anyNA(added) || anyDuplicated(added) ||
      any(!nzchar(trimws(added))) || any(added %in% c("B", "R")) ||
      any(!is.finite(expanded) | expanded < 0 | expanded > 1)) {
    stop("expanded must be a numeric matrix or data frame of scores in ",
         "[0, 1] with one row per record and distinct column names other ",
         "than R and B.", call. = FALSE)
  }
  id <- check_ids(list(y, reduced, reference, expanded),
                  "y, reduced, reference and expanded",
                  paste("Use the same unique names on all four, or drop them",
                        "with unname() on the vectors and",
                        "rownames(expanded) <- NULL on the matrix."))
  m <- 1 + 2 * ncol(expanded)
  if (is.null(comparisons)) comparisons <- m
  scalar_check(comparisons, "comparisons", m, int = TRUE)
  p <- positive_weight
  w <- ifelse(y == 1, p / sum(y == 1), (1 - p) / sum(y == 0))
  z <- cbind(R = reduced, B = reference, expanded)
  losses <- (z - y)^2
  risk <- colSums(losses * w)
  keep <- w > 0
  x <- losses[keep, , drop = FALSE]
  u <- w[keep]
  if (!is.null(cluster)) {
    if (!(is.character(cluster) || is.numeric(cluster) || is.factor(cluster)) ||
        !is.null(dim(cluster)) || length(cluster) != n || anyNA(cluster) ||
        any(!nzchar(trimws(as.character(cluster)))) ||
        (is.numeric(cluster) && any(!is.finite(cluster)))) {
      stop("cluster must hold one non-missing label per record, in the ",
           "order of y.", call. = FALSE)
    }
    if (!is.null(names(cluster)) && !identical(names(cluster), id)) {
      stop("cluster carries names that differ from those of y. Use the ",
           "same names, or drop them with unname().", call. = FALSE)
    }
    g <- match(cluster[keep], unique(cluster[keep]))
    if (max(g) < 2L) {
      stop("Use at least two clusters with positive weight.", call. = FALSE)
    }
    x <- rowsum(x * u, g, reorder = FALSE)
    u <- as.vector(rowsum(u, g, reorder = FALSE))
    x <- x / u
  }
  threshold <- log(2) + log(comparisons) - log(alpha)
  from <- c("R", rep(added, each = 2L))
  to <- c("B", rep(c("R", "B"), length(added)))
  pairs <- lapply(seq_along(from), function(i) {
    diff <- x[, to[i]] - x[, from[i]]
    data.frame(from = from[i], to = to[i], gain = sum(u * diff),
               lower = -bet_upper(-diff, u, threshold),
               upper = bet_upper(diff, u, threshold))
  })
  ci <- do.call(rbind, pairs)
  frontier <- width_frontier(names(risk), ci)
  ranges <- frontier$intervals
  possible <- with(ranges, direction[!empty & lower <= margin & margin < upper])
  if (!length(possible)) {
    stop("No direction is compatible with the contrasts at this margin.",
         call. = FALSE)
  }
  a <- min(risk[1:2]) - min(risk)
  b <- risk[[1L]] - min(risk)
  point <- if (b <= margin) "R" else if (a <= margin) "B" else "E"
  decision <- if (length(possible) > 1L) "withhold" else {
    c(R = "reduce", B = "retain", E = "expand")[[possible]]
  }
  structure(list(decision = decision, possible = possible, empirical = point,
                 loss = risk, thresholds = c(expansion = a, reduction = b),
                 frontier = frontier, contrasts = ci, margin = margin,
                 records = n, units = length(u), positive_weight = positive_weight,
                 comparisons = comparisons, alpha = alpha),
            class = "width_comparison")
}

#' @export
print.width_comparison <- function(x, digits = 4L, ...) {
  label <- c(R = "reduce", B = "retain", E = "expand")
  cat("Held-out width comparison on ", x$records, " records (", x$units,
      " independent units with positive weight)\n", sep = "")
  cat("Tolerance ", format(x$margin), ", family error probability ",
      format(x$alpha), " over ", x$comparisons, " two-sided contrasts\n\n",
      sep = "")
  cat("Decision    ", x$decision, "\n", sep = "")
  cat("Compatible  ", paste(label[x$possible], collapse = ", "), "\n", sep = "")
  cat("Empirical   ", label[[x$empirical]], "\n\n", sep = "")
  cat("Class-weighted Brier loss\n")
  print(round(x$loss, digits))
  cat("\nSwitching tolerances with simultaneous limits\n")
  bounds <- x$frontier$thresholds
  tab <- data.frame(threshold = bounds$threshold,
                    estimate = round(unname(x$thresholds), digits),
                    lower = round(bounds$lower, digits),
                    upper = round(bounds$upper, digits))
  print(tab, row.names = FALSE)
  invisible(x)
}

#' Plot the tolerances at which each direction remains compatible
#'
#' Draw one bar per direction over the tolerances at which the simultaneous
#' limits still allow it. A strip above the bars names the decision: the
#' direction itself where only one bar is present, and "withhold" where
#' several overlap. A dashed line marks the tolerance used in the call, and
#' diamonds mark the two observed switching tolerances.
#'
#' @param x Result of \code{\link{compare_widths}}.
#' @param xlim Range of tolerances to show. The default covers every finite
#'   endpoint.
#' @param col Three colours, for reduce, retain and expand. The defaults
#'   come from the Okabe-Ito palette, which remains distinguishable under
#'   the common forms of colour blindness.
#' @param ... Further arguments for \code{\link[graphics]{plot.default}},
#'   such as \code{main}, \code{sub} or \code{xlab}. The method draws its
#'   own axes and fixes the vertical layout, so \code{axes}, \code{ylim} and
#'   \code{type} are ignored.
#' @details A bar starts at the smallest tolerance at which the direction
#'   is compatible and stops just before the tolerance at which it is
#'   excluded. Bars that continue past an edge of the plot end in an
#'   arrowhead there; the bar for reduction has no upper end. A direction
#'   without a bar is excluded at every tolerance in the plotted range.
#'   Zones of the strip too narrow for their word are shaded but not named,
#'   and the dashed line is left out when the tolerance of the call lies
#'   outside \code{xlim}. The decision is unique where the dashed line
#'   crosses a single bar, and the strip then names it.
#' @return \code{x}, invisibly. The function is called to draw a plot.
#' @seealso \code{\link{width_frontier}} for the numbers behind the bars.
#' @examples
#' y <- rep(0:1, 200)
#' out <- compare_widths(y, rep(.5, 400), .4 + .2 * y,
#'                       cbind(A = .3 + .4 * y))
#' plot(out)
#' @export
plot.width_comparison <- function(x, xlim = NULL,
                                  col = c("#009E73", "#0072B2", "#D55E00"),
                                  ...) {
  if (length(col) != 3L) stop("col must give three colours.", call. = FALSE)
  iv <- x$frontier$intervals
  show <- !iv$empty
  ends <- c(iv$lower[show], iv$upper[show & is.finite(iv$upper)], x$margin,
            x$thresholds)
  if (is.null(xlim)) {
    top <- max(ends)
    xlim <- c(0, if (top > 0) 1.25 * top else 0.01)
  }
  ink <- "#3A3A3A"
  given <- list(...)
  given <- given[setdiff(names(given), c("", "axes", "ylim", "type"))]
  base <- list(x = xlim, y = c(0.55, 4), type = "n", axes = FALSE,
               ylab = "", xlab = "Tolerance on the loss scale",
               main = "Compatible directions by tolerance")
  base[names(given)] <- given
  # The title is drawn below, flush with the left end of the axis.
  main <- base$main
  base$main <- NULL
  do.call(graphics::plot.default, base)
  style <- base[intersect(names(base),
                          c("cex.main", "col.main", "font.main", "family"))]
  do.call(graphics::title, c(list(main = main, adj = 0), style))
  usr <- graphics::par("usr")
  ticks <- graphics::axTicks(1L)
  graphics::segments(ticks, usr[3L], ticks, 3.4, col = "#E5E5E5", lwd = 0.8)
  graphics::axis(1L, at = ticks, col = NA, col.ticks = ink, col.axis = ink)
  graphics::axis(2L, at = 3:1, labels = c("reduce", "retain", "expand"),
                 las = 1, tick = FALSE, col.axis = ink)
  graphics::mtext("decision", side = 2, at = 3.67, las = 1, line = 1,
                  adj = 1, cex = 0.8, font = 3, col = ink)
  zones <- decision_zones(iv, max(0, usr[1L]), usr[2L])
  pad <- 0.01 * diff(usr[1:2])
  for (j in seq_len(nrow(zones))) {
    lab <- zones$label[j]
    l <- zones$left[j]
    r <- zones$right[j]
    k <- match(lab, c("reduce", "retain", "expand"))
    fill <- if (is.na(k)) "#E9E9E9" else tint(col[k], 0.25)
    graphics::rect(l, 3.5, r, 3.84, col = fill, border = "white", lwd = 1.5)
    wide <- graphics::strwidth(lab, cex = 0.8)
    if (wide >= 0.9 * (r - l)) next
    at <- (l + r) / 2
    # Keep the label clear of the dashed line where the zone leaves room.
    if (l < x$margin && x$margin < r && abs(at - x$margin) < wide / 2 + pad) {
      room <- c(x$margin - l, r - x$margin)
      if (wide + 2 * pad < max(room)) {
        at <- if (room[1L] > room[2L]) (l + x$margin) / 2 else
          (x$margin + r) / 2
      }
    }
    # An explicit vertical adjustment puts every word on the same baseline.
    graphics::text(at, 3.67, lab, adj = c(0.5, 0.5), cex = 0.8, col = ink)
  }
  tip <- 0.012 * diff(usr[1:2])
  bars <- bar_extents(iv, usr[1L], usr[2L])
  for (j in seq_len(nrow(bars))) {
    i <- bars$row[j]
    y <- 4 - i
    left <- bars$left[j]
    right <- bars$right[j]
    if (bars$open_left[j]) left <- min(left + tip, right)
    if (bars$open_right[j]) right <- max(right - tip, left)
    if (right > left) {
      graphics::rect(left, y - 0.13, right, y + 0.13, col = col[i],
                     border = NA)
    }
    if (bars$open_left[j]) {
      graphics::polygon(c(left, usr[1L], left), y + c(-0.2, 0, 0.2),
                        col = col[i], border = NA)
    }
    if (bars$open_right[j]) {
      graphics::polygon(c(right, usr[2L], right), y + c(-0.2, 0, 0.2),
                        col = col[i], border = NA)
    }
  }
  if (usr[1L] <= x$margin && x$margin <= usr[2L]) {
    graphics::segments(x$margin, usr[3L], x$margin, 3.9, lty = 2, col = ink)
    graphics::text(x$margin, 3.93, paste("tolerance", format(x$margin)),
                   adj = c(0.5, 0), cex = 0.8, col = ink, xpd = NA)
  }
  graphics::points(unname(x$thresholds[c("reduction", "expansion")]),
                   c(2.5, 1.5), pch = 23, bg = ink, col = "white", cex = 1.2)
  invisible(x)
}

# Mix a colour with white; `amount` is the share of the colour.
tint <- function(colour, amount) {
  grDevices::rgb(t(amount * grDevices::col2rgb(colour) / 255 + 1 - amount))
}

# Clip the range of each shown direction to the plotted range [from, to].
# `row` indexes `intervals`; `open_left` and `open_right` mark ends that
# continue out of view.
bar_extents <- function(intervals, from, to) {
  keep <- which(!intervals$empty & intervals$lower < to &
                  intervals$upper > from)
  data.frame(row = keep,
             left = pmax(intervals$lower[keep], from),
             right = pmin(intervals$upper[keep], to),
             open_left = intervals$lower[keep] < from,
             open_right = intervals$upper[keep] > to)
}

# Split the tolerances from `from` to `to` into runs on which the same
# directions are compatible. A run is named after its only compatible
# direction, or "withhold" when several remain; runs with none are dropped.
decision_zones <- function(intervals, from, to) {
  show <- !intervals$empty
  cuts <- c(from, to, intervals$lower[show], intervals$upper[show])
  cuts <- sort(unique(cuts[is.finite(cuts) & cuts >= from & cuts <= to]))
  none <- data.frame(left = numeric(0), right = numeric(0),
                     label = character(0))
  if (length(cuts) < 2L) return(none)
  word <- c(R = "reduce", B = "retain", E = "expand")[
    as.character(intervals$direction)]
  mids <- (cuts[-1L] + cuts[-length(cuts)]) / 2
  label <- vapply(mids, function(t) {
    k <- which(show & intervals$lower <= t & t < intervals$upper)
    if (length(k) == 1L) word[[k]] else if (length(k)) "withhold" else ""
  }, character(1))
  runs <- rle(label)
  last <- cumsum(runs$lengths)
  out <- data.frame(left = cuts[last - runs$lengths + 1L],
                    right = cuts[last + 1L], label = runs$values)
  out <- out[nzchar(out$label), , drop = FALSE]
  rownames(out) <- NULL
  out
}
