test_that("conditional uncertainty and conditional decision value differ", {
  x <- refinement_risk(c(50, 40), c(50, 0), c("all", "all"),
                       positive_weight = 50 / 140)
  expect_gt(x$states$change[1], 0)
  expect_gt(x$states$gain[1], 0)
  expect_equal(x$risk$gain, x$risk$coarse - x$risk$refined)
  expect_equal(sum(x$states$mass * x$states$change), -x$risk$gain)
  expect_equal(x$states$q, c(0.5, 0))
})

test_that("all tables up to two per class obey both projections", {
  grid <- expand.grid(rep(list(0:2), 4L))
  for (j in seq_len(nrow(grid))) {
    a <- as.numeric(unlist(grid[j, ]))
    if (min(sum(a[1:2]), sum(a[3:4])) == 0) next
    x <- refinement_risk(a[1:2], a[3:4], c(1, 1), positive_weight = 0.19)
    z <- x$risk
    expect_equal(z$gain, z$coarse - z$refined)
    expect_true(z$lower <= z$gain + 1e-13 && z$upper >= z$gain - 1e-13)
    ok <- x$states$mass > 0
    with(x$states[ok, ], {
      expect_true(all(lower <= change + 1e-13 & upper >= change - 1e-13))
      expect_equal(gain, q * (1 - p)^2 + (1 - q) * p^2 - refined)
    })
  }
})

test_that("unused levels and empty cells do not imply certainty", {
  x <- refinement_risk(c(3, 1, 0, 0), c(0, 5, 0, 0),
                       factor(c("a", "b", "c", "c")))
  expect_true(all(is.na(x$states$q[3:4])))
  expect_equal(x$states$contribution, rep(0, 4))
  expect_equal(x$states$lower[1:2], c(0, 0))
  expect_gt(x$risk$upper, 0)
  expect_equal(refinement_risk(10, 10, "one")$risk$upper, 0)
})

test_that("the bounds handle unsorted families and allocated error", {
  a <- c(900, 1, 2, 5, 7)
  b <- c(10, 9, 200, 15, 2)
  p <- c(4, 7, 4, 4, 7)
  x <- refinement_risk(a, b, p)
  y <- refinement_risk(rev(a), rev(b), rev(p))
  expect_equal(x$risk, y$risk)
  z <- refinement_risk(a, b, p, panels = 3)
  expect_true(z$risk$lower <= x$risk$lower && z$risk$upper >= x$risk$upper)
  expect_equal(x$risk$gain, sum(x$parents$contribution))
  expect_gt(x$risk$lower, 0)
})

test_that("invalid counts and error allocations fail", {
  expect_error(refinement_risk(1, 0, 1), "count")
  expect_error(refinement_risk(c(1, 2), 1, 1), "count")
  expect_error(refinement_risk(0.1, 1, 1), "count")
  expect_error(refinement_risk(c(1, NA), 1:2, 1:2), "count")
  expect_error(refinement_risk(1, 1, NA), "parent")
  expect_error(refinement_risk(1, 1, 1, alpha = 0), "alpha")
  expect_error(refinement_risk(1, 1, 1, panels = 1.5), "panels")
  expect_error(refinement_risk(1, 1, 1, positive_weight = 1), "weight")
})
