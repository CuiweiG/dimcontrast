test_that("medical aggregates reproduce the original assessment", {
  x <- read.csv(system.file("extdata", "medical-contrasts.csv", package = "dimcontrast"))
  expect_equal(nrow(x), 315)
  menu <- c("R", "B", "A", "D", "P", "AD", "AP", "DP", "ADP")
  groups <- split(x, interaction(x$task, x$panel, drop = TRUE))
  check <- function(z) {
    f <- width_frontier(menu, z)
    with(f$intervals, direction[!empty & lower <= .01 & upper > .01])
  }
  sets <- lapply(groups, check)
  expect_equal(length(sets), 21)
  expect_equal(sum(lengths(sets) == 1L), 14)
  expect_equal(sum(vapply(sets, function(x) "E" %in% x, logical(1))), 2)
  expect_identical(sets[["Shared.SUPPORT"]], c("R", "B", "E"))
  ids <- c("Diabetes.BRFSS", "Diabetes.NHANES")
  f <- lapply(groups[ids], function(z) width_frontier(menu, z))
  expect_identical(common_expansion(f, .001)$supported, "AD")
  expect_length(common_expansion(f, .01)$supported, 0L)
})
