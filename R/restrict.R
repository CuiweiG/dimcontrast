#' Restrict a simultaneous comparison to selected candidates or populations
#'
#' The returned object retains the original comparison count and closure.
#' Restricting the candidates changes the best candidate against which
#' excess risk is measured.
#' Restricting the groups changes the target populations. Report any
#' exploratory restriction and avoid reusing the data to train a new rule.
#'
#' @param region A region from \code{\link{paired_region}} or
#'   \code{\link{risk_region}}.
#' @param models Names of at least two candidates in the original region.
#' @param groups One or more population names in the original region.
#' @return An object of class \code{risk_region}, as described for
#'   \code{\link{risk_region}}, for the selected candidates and
#'   populations. The family error probability, method and comparison
#'   count of the full region are kept, so its limits remain simultaneously
#'   valid. Populations absent from the original region cannot be added.
#' @seealso \code{\link{paired_region}}, \code{\link{decide_dimension}}
#' @examples
#' x <- cbind(first = rep(.2, 300), next_fit = rep(.4, 300), ref = rep(.5, 300))
#' z <- paired_region(x, rep(c("a", "b"), each = 150))
#' restrict_region(z, c("first", "ref"), "a")$comparisons
#' @export
restrict_region <- function(region, models = region$models, groups = region$groups) {
  validate_region(region)
  if (length(models) < 2L) stop("Keep at least two candidates.", call. = FALSE)
  select_ids(models, region$models, "models")
  select_ids(groups, region$groups, "groups")
  d <- lapply(region$d[groups], function(z) z[models, models, drop = FALSE])
  ans <- risk_region(d, region$allowance[groups])
  for (nm in c("alpha", "method", "comparisons")) {
    if (!is.null(region[[nm]])) ans[[nm]] <- region[[nm]]
  }
  for (nm in c("n", "n_eff")) {
    if (!is.null(region[[nm]])) ans[[nm]] <- region[[nm]][groups]
  }
  if (!is.null(region$estimate)) {
    ans$estimate <- region$estimate[models, groups, drop = FALSE]
  }
  ans
}

#' @export
print.risk_region <- function(x, ...) {
  k <- length(x$groups)
  cat(length(x$models), " candidates in ", k,
      if (k == 1L) " population\n" else " populations\n", sep = "")
  if (!is.null(x$comparisons)) {
    cat("One-sided comparisons in the simultaneous family: ",
        format(x$comparisons, scientific = FALSE), "\n", sep = "")
  }
  tab <- data.frame(model = x$models, lower = unname(x$lower),
                    upper = unname(x$upper))
  cat("Bounds on worst excess, after allowances\n")
  print(tab, row.names = FALSE)
  invisible(x)
}
