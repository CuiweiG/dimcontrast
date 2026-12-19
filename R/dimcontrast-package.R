#' Held-out comparison of reduced and expanded predictors
#'
#' Decide from held-out losses whether a prediction rule should use fewer
#' features, keep its current features or use more. Every rule is fitted and
#' frozen beforehand. The package compares the losses on the same records,
#' attaches simultaneous confidence limits that hold at the given sample
#' size and reports each direction that the limits still allow.
#'
#' @section Vocabulary:
#' The width of a rule is the number of features it uses. The reduced rule
#' uses fewer features than the reference and an expanded rule uses more.
#' A direction is one of reduce, retain or expand. The menu is the set of
#' candidate rules being compared. A block is a named set of added
#' features, such as products or differences of inputs. Function names
#' with \code{relation} concern such blocks. In
#' \code{\link{decide_dimension}}, \emph{dimension} has the same meaning as
#' width. The tolerance, called \code{margin} in the functions, is the
#' largest increase in loss that is accepted in exchange for a simpler
#' rule. Two functions use the name differently. In
#' \code{\link{decide_dimension}} it is the improvement that the favoured
#' family must show, and in \code{\link{select_relations}} it widens a
#' diagnostic set of near-best models.
#'
#' @section Where to start:
#' \describe{
#'   \item{One evaluation sample}{\code{\link{compare_widths}} takes a binary
#'   outcome with a reduced, a reference and one or more expanded scores and
#'   returns the decision at a stated tolerance.
#'   \code{\link{prediction_gain}} gives a single paired contrast.}
#'   \item{Every tolerance at once}{\code{\link{width_set}} and
#'   \code{\link{width_frontier}} turn simultaneous loss contrasts into the
#'   compatible directions and the tolerances at which they switch.}
#'   \item{Several sites}{\code{\link{common_expansion}},
#'   \code{\link{width_decision}} and \code{\link{relation_gain}} ask
#'   whether one frozen choice holds at every site.
#'   \code{\link{width_window}} finds the class weights at which it does.}
#'   \item{Substitutes for an added block}{\code{\link{select_relations}},
#'   \code{\link{replacement_gain}}, \code{\link{replacement_bounds}} and
#'   \code{\link{gain_geometry}} test an expansion against mixtures of rival
#'   rules.}
#'   \item{Many candidates and populations}{\code{\link{paired_region}},
#'   \code{\link{risk_region}}, \code{\link{restrict_region}},
#'   \code{\link{family_gap}} and \code{\link{decide_dimension}} compare
#'   families of candidates by their worst excess loss across populations.}
#'   \item{Policies and partitions}{\code{\link{paired_width_error}} bounds
#'   the difference in wrong choices between two policies.
#'   \code{\link{refinement_risk}} compares conditional uncertainty and
#'   optimal squared loss on nested partitions.}
#' }
#'
#' @section What the limits assume:
#' Rows are independent evaluation units that took no part in fitting or
#' tuning. Losses lie between zero and one. The positive-class weight,
#' clusters, populations, the number of comparisons and \code{alpha} are
#' fixed before the outcomes are inspected, and the limits are conditional
#' on the observed class labels. The default limits, called the betting
#' method in the arguments, invert a fixed mixture of product tests and are
#' valid under these conditions. This adapts the approach of Waudby-Smith and
#' Ramdas (2024) to a fixed sample with unequal weights. The limits need
#' neither a large sample nor identically distributed rows; if the rows
#' differ in distribution, the limits concern the weighted mean of their
#' expected losses. The tolerance does not enter the limits. It is fixed in
#' advance so that a decision answers a question posed before the outcomes
#' were seen. Every conclusion is relative to the menu, the loss and the
#' evaluation design, and none is evidence of clinical benefit.
#'
#' @references
#' Waudby-Smith, I. and Ramdas, A. (2024). Estimating means of bounded
#' random variables by betting. \emph{Journal of the Royal Statistical
#' Society Series B}, 86, 1--27. \doi{10.1093/jrsssb/qkad009}
#'
#' @keywords internal
"_PACKAGE"
