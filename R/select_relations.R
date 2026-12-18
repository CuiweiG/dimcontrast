#' Select an expansion by its smallest validation gain against substitutes
#'
#' Rank expanded models on development data by the gain that survives when
#' each added block is removed and replaced by the best remaining rival.
#' The selected model and its rivals can then be assessed on evaluation
#' data not used for the selection, with \code{\link{replacement_gain}}.
#'
#' @param y Vector of binary validation outcomes. Include both classes.
#' @param reduced,reference Scores of the reduced and the reference rule on
#'   these rows. The two arguments come in the order used by
#'   \code{\link{compare_widths}}.
#' @param expanded Numeric matrix or data frame with one named column per
#'   expanded model. All scores must lie between zero and one. B is reserved
#'   for the reference.
#' @param blocks Named list of the character identifiers of added blocks for
#'   each column of expanded. Do not include the reference features.
#' @param widths Named positive integer widths for B and every expansion.
#' @param margin Non-negative diagnostic margin. It does not affect the
#'   ranking.
#' @param positive_weight Weight on the average loss of positive records.
#' @details Supply predictions obtained by validation within development
#'   data. Fit every screen and transformation using training rows only.
#'   For each added block the rival is the model with the smallest loss
#'   among B and the expansions that omit the block. Losses within 1e-12 of
#'   the smallest count as tied, and ties go to the smaller width, then to
#'   the first name in radix order. The candidate is compared with every
#'   mixture of the reduced score and each rival, and with mixtures of the
#'   reduced score and B. The selected expansion is the one whose smallest
#'   gain is largest, with ties broken in the same way. A model can be
#'   selected even if its smallest gain is negative.
#'
#'   The intersection test considers every model, B included, whose loss
#'   is at most the candidate loss plus the margin, again allowing 1e-12
#'   for rounding. Every block of the candidate must belong to their
#'   intersection if its gain over every removal endpoint is to exceed the
#'   margin. This is necessary but not sufficient for improvement over all
#'   mixtures. No inference is made on selection data. If any of \code{y},
#'   \code{reduced}, \code{reference} and \code{expanded} carries names (row
#'   names for \code{expanded}), all must carry the same unique names in the
#'   same order.
#' @return A list with
#'   \describe{
#'     \item{selected}{Name of the expansion with the largest minimum gain.}
#'     \item{standard}{Name of the expansion with the smallest loss, with
#'       ties resolved as for the rivals.}
#'     \item{candidates}{Data frame with a row per expansion, giving its
#'       loss, the result of the intersection test, the smallest gain at
#'       the removal endpoints and the smallest gain over all mixtures.}
#'     \item{common}{Named list of the blocks shared by all models within
#'       the margin of each expansion.}
#'     \item{paths}{Data frame with a row for each expansion and omitted
#'       block, and one row per expansion, with \code{omitted} set to
#'       \code{NA}, for the comparison with B. It gives the rival, the
#'       minimising mixture weight, the endpoint gain, the disagreement and
#'       the minimum gain.}
#'   }
#' @seealso \code{\link{replacement_gain}}
#' @examples
#' y <- rep(0:1, 4)
#' m <- cbind(U = 0.2 + 0.6 * y, V = 0.3 + 0.4 * y)
#' select_relations(y, rep(0.5, 8), 1 - y, m, list(U = "a", V = "b"),
#'                  c(B = 4L, U = 6L, V = 5L))$selected
#' @export
select_relations <- function(y, reduced, reference, expanded, blocks, widths,
                             margin = 0, positive_weight = 0.5) {
  scalar_check(margin, "margin", 0)
  scalar_check(positive_weight, "positive_weight", 0, 1)
  if (!is.numeric(y) || !is.null(dim(y)) || !setequal(y, 0:1)) {
    stop("y must be a numeric vector containing both zeros and ones.",
         call. = FALSE)
  }
  n <- length(y)
  if (is.data.frame(expanded)) expanded <- as.matrix(expanded)
  ok_names <- function(v) {
    is.character(v) && length(v) > 0 && !anyNA(v) &&
      all(nzchar(v)) && !anyDuplicated(v)
  }
  ok <- function(v) {
    is.numeric(v) && is.null(dim(v)) && length(v) == n &&
      all(is.finite(v) & v >= 0 & v <= 1)
  }
  tags <- colnames(expanded)
  if (!is.matrix(expanded) || !is.numeric(expanded) ||
      nrow(expanded) != n || !ok_names(tags) || "B" %in% tags ||
      any(!is.finite(expanded) | expanded < 0 | expanded > 1) ||
      !ok(reduced) || !ok(reference)) {
    stop("reduced, reference and expanded must hold scores in [0, 1], one ",
         "row per record, and the columns of expanded need distinct names ",
         "other than B.", call. = FALSE)
  }
  check_ids(list(y, reduced, reference, expanded),
            "y, reduced, reference and expanded",
            paste("Use the same unique names on all four, or drop them",
                  "with unname() on the vectors and",
                  "rownames(expanded) <- NULL on the matrix."))
  if (!is.list(blocks) || !ok_names(names(blocks)) ||
      !setequal(names(blocks), tags) ||
      !all(vapply(blocks, ok_names, logical(1)))) {
    stop("blocks must be a named list with one character vector per column ",
         "of expanded.", call. = FALSE)
  }
  keys <- c("B", tags)
  if (!is.numeric(widths) || !is.null(dim(widths)) || !ok_names(names(widths)) ||
      !setequal(names(widths), keys) ||
      any(!is.finite(widths) | widths <= 0 | widths != floor(widths))) {
    stop("widths must be a named vector of positive whole numbers, one ",
         "for B and one per column of expanded.", call. = FALSE)
  }
  sets <- c(list(B = character()), blocks[tags])
  p <- cbind(B = reference, expanded)
  w <- ifelse(y == 1, positive_weight / sum(y == 1),
              (1 - positive_weight) / sum(y == 0))
  risk <- colSums((p - y)^2 * w)
  small <- sum(w * (reduced - y)^2)
  tie <- function(a) a[order(widths[a], a, method = "radix")[1]]
  best <- function(a) tie(a[risk[a] <= min(risk[a]) + 1e-12])
  path <- function(tag, block) {
    rival <- if (is.na(block)) "B" else {
      keep <- !vapply(sets, function(z) block %in% z, logical(1))
      best(keys[keep])
    }
    left <- small - risk[[tag]]
    right <- risk[[rival]] - risk[[tag]]
    q <- sum(w * (reduced - p[, rival])^2)
    t <- segment_argmin(left, right, q)
    data.frame(model = tag, omitted = block, rival = rival, weight = t,
               endpoint = min(left, right), disagreement = q,
               minimum = (1 - t) * left + t * right - q * t * (1 - t))
  }
  common <- lapply(tags, function(tag) {
    near <- risk <= risk[[tag]] + margin + 1e-12
    Reduce(intersect, sets[near])
  })
  names(common) <- tags
  paths <- do.call(rbind, lapply(tags, function(tag) {
    do.call(rbind, lapply(c(NA_character_, sets[[tag]]), function(j) path(tag, j)))
  }))
  summary <- do.call(rbind, lapply(tags, function(tag) {
    z <- paths[paths$model == tag, ]
    data.frame(model = tag, loss = risk[[tag]],
               intersection = all(sets[[tag]] %in% common[[tag]]),
               endpoint = min(z$endpoint), minimum = min(z$minimum))
  }))
  eligible <- summary$minimum >= max(summary$minimum) - 1e-12
  list(selected = tie(tags[eligible]), standard = best(tags),
       candidates = summary, common = common, paths = paths)
}
