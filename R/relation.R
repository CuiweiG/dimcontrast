#' Check the contribution of an additional feature block
#'
#' Compare the fit with and without one specified block in each context.
#' A context defines which other blocks are present. Positive paired gain
#' favours including the new block. Supply simultaneous intervals with
#' comparable error control across sites, contexts and inspected blocks.
#' This summary does not adjust raw intervals or test feature independence.
#'
#' @param evidence A data frame with columns site, context, lower and upper.
#'   Give one row per site and context. The lower and upper limits concern
#'   Brier gain, computed as loss without the block less loss with it.
#' @param margin Non-negative loss improvement required for inclusion.
#' @param sites,contexts Expected site and context identifiers. Pass these
#'   explicitly to check completeness against a predeclared study design.
#' @return A data frame with one row per context and columns
#'   \code{context}, \code{lower} (smallest lower limit across sites),
#'   \code{upper} (smallest upper limit), \code{limiting_site} (site with
#'   the smallest lower limit), \code{supported} (whether every lower
#'   limit in this context exceeds the margin) and \code{all_contexts}
#'   (whether this holds in every context). An upper limit at or below the
#'   margin at any site rules out the uniform claim in that context on the
#'   joint event.
#' @seealso \code{\link{prediction_gain}}, \code{\link{common_expansion}}
#' @examples
#' e <- data.frame(site = c("a", "b"), context = "reference",
#'                 lower = c(0.03, 0.01), upper = c(0.04, 0.03))
#' relation_gain(e, margin = 0.01)
#' @export
relation_gain <- function(evidence, margin = 0.01,
                          sites = unique(as.character(evidence$site)),
                          contexts = unique(as.character(evidence$context))) {
  if (!is.data.frame(evidence) || anyDuplicated(names(evidence)) ||
      !all(c("site", "context", "lower", "upper") %in% names(evidence)) ||
      !nrow(evidence)) {
    stop("Supply site, context, lower and upper for each comparison.",
         call. = FALSE)
  }
  scalar_check(margin, "margin")
  valid <- function(x) {
    is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) &&
      all(abs(x) <= 1)
  }
  if (!valid(evidence$lower) || !valid(evidence$upper) ||
      any(evidence$lower > evidence$upper)) {
    stop("lower and upper must be finite numbers within [-1, 1] with ",
         "lower <= upper.", call. = FALSE)
  }
  s <- as.character(evidence$site)
  a <- as.character(evidence$context)
  if (!valid_ids(sites, length(sites)) || !valid_ids(contexts, length(contexts)) ||
      !setequal(s, sites) || !setequal(a, contexts) ||
      !all(table(s, a) == 1L)) {
    stop("Provide exactly one row per expected site and context.",
         call. = FALSE)
  }
  rows <- lapply(contexts, function(value) {
    id <- which(a == value)
    j <- id[which.min(evidence$lower[id])]
    data.frame(context = value, lower = evidence$lower[j],
               upper = min(evidence$upper[id]), limiting_site = s[j])
  })
  out <- do.call(rbind, rows)
  out$supported <- out$lower > margin
  out$all_contexts <- all(out$supported)
  out
}
