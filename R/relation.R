#' Check the contribution of an additional feature block
#'
#' Compare the loss with and without one specified block in each context,
#' where a context defines which other blocks are present. A positive
#' paired gain favours including the added block. Supply limits from one
#' simultaneous family covering all sites, contexts and inspected blocks;
#' the function does not adjust the limits.
#'
#' @param evidence A data frame with columns \code{site}, \code{context},
#'   \code{lower} and \code{upper}.
#'   Give one row per site and context. The lower and upper limits concern
#'   Brier gain, computed as loss without the block less loss with it.
#' @param margin Non-negative tolerance: the largest increase in loss
#'   accepted in exchange for a simpler rule. The block is supported in a
#'   context when the lower limit of its gain exceeds the tolerance at
#'   every site.
#' @param sites,contexts Expected site and context identifiers. Pass these
#'   explicitly to check completeness against a predeclared study design.
#'   Numbers and factors are compared as text, with numbers written out in
#'   full.
#' @return A data frame with one row per context and columns
#'   \code{context}, \code{lower} (smallest lower limit across sites),
#'   \code{upper} (smallest upper limit), \code{limiting_site} (site with
#'   the smallest lower limit), \code{supported} (whether every lower
#'   limit in this context exceeds the margin) and \code{all_contexts}
#'   (whether this holds in every context). On the event that all
#'   intervals cover, an upper limit at or below the margin at any site
#'   excludes a gain above the margin at every site in that context.
#' @seealso \code{\link{prediction_gain}}, \code{\link{common_expansion}}
#' @examples
#' e <- data.frame(site = c("a", "b"), context = "reference",
#'                 lower = c(0.03, 0.01), upper = c(0.04, 0.03))
#' relation_gain(e, margin = 0.01)
#' @export
relation_gain <- function(evidence, margin = 0.01,
                          sites = unique(id_text(evidence$site)),
                          contexts = unique(id_text(evidence$context))) {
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
  labels <- function(x) {
    is.atomic(x) && is.null(dim(x)) && !anyNA(x) &&
      all(nzchar(trimws(id_text(x))))
  }
  if (!labels(evidence$site) || !labels(evidence$context)) {
    stop("evidence$site and evidence$context must hold non-missing, ",
         "non-blank labels.", call. = FALSE)
  }
  s <- id_text(evidence$site)
  a <- id_text(evidence$context)
  if (!is.atomic(sites) || !is.atomic(contexts) || !is.null(dim(sites)) ||
      !is.null(dim(contexts))) {
    stop("sites and contexts must be vectors of identifiers.", call. = FALSE)
  }
  sites <- id_text(sites)
  contexts <- id_text(contexts)
  if (!valid_ids(sites, length(sites)) ||
      !valid_ids(contexts, length(contexts))) {
    stop("sites and contexts must hold distinct, non-missing, non-blank ",
         "identifiers.", call. = FALSE)
  }
  if (!setequal(s, sites) || !setequal(a, contexts) ||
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

# Identifiers are compared as text. Numbers are written out in full, so that
# 100000 and 100000L give the same label.
id_text <- function(x) {
  if (!is.numeric(x)) return(as.character(x))
  out <- vapply(unname(x), format, character(1), scientific = FALSE,
                digits = 15L, trim = TRUE)
  out[is.na(x)] <- NA_character_
  out
}
