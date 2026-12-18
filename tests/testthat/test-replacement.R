test_that("gain geometry detects incompatible moments at both extremes", {
  expect_true(gain_geometry(.25, .25, 1)$feasible)
  expect_equal(gain_geometry(.25, .25, 1)$lower, .25)
  expect_false(gain_geometry(0, .1, 0)$feasible)
  expect_false(gain_geometry(.99, .99, 1)$feasible)
  expect_false(gain_geometry(1, 0, .8)$feasible)
  expect_true(gain_geometry(1, 0, 1)$feasible)
  expect_error(gain_geometry(NA, 0, 0))
})

test_that("endpoint superiority does not establish superiority to mixtures", {
  y <- rep(0:1, 7)
  a <- rep(.5, length(y))
  r <- replacement_gain(y, a, a * 0, a * 2)
  expect_equal(r$endpoint, .25)
  expect_equal(r$weight, .5)
  expect_equal(r$gain, 0)
  expect_equal(r$disagreement, 1)
  expect_equal(r$comparisons, 6)
  expect_true(r$bounds$lower <= 0 && r$bounds$upper >= 0)
  x <- data.frame(weight = 0:1, lower = c(.1, .1), upper = c(.1, .1))
  z <- replacement_bounds(x, c(.8, .8))
  expect_equal(z$lower, -.10)
  expect_equal(z$upper, -.10)
  expect_true(all(z$feasible))
  expect_warning(zero <- replacement_gain(y, a, a, a, method = "normal"),
                 "zero length")
  expect_equal(zero$bounds$lower, 0)
  expect_equal(zero$bounds$upper, 0)
})

test_that("the upper witness may require mixing vertices", {
  x <- data.frame(weight = c(0, .5, 1), lower = c(-.1, 0, -.1),
                  upper = c(.3, 0, .3))
  z <- replacement_bounds(x, c(.4, .4))
  expect_equal(z$upper, 0, tolerance = 1e-10)
  expect_equal(z$lower, -.1, tolerance = 1e-10)
  expect_equal(z$upper_weight, .5, tolerance = 1e-10)
  expect_equal(unname(z$witnesses["upper", ]), c(.1, .1, .4))
  expect_true(nrow(z$vertices) == 2)
  expect_true(all(z$feasible))
})

test_that("analytic envelopes agree with a dense grid and contain true moments", {
  set.seed(161267)
  g <- seq(0, 1, length.out = 2501)
  for (i in 1:24) {
    y <- rep(0:1, 19)
    score <- matrix(stats::runif(3 * length(y)), ncol = 3)
    alpha <- (i %% 11) / 10
    w <- ifelse(y == 1, alpha, 1 - alpha) / 19
    loss <- function(a) sum(w * (a - y)^2)
    d <- sum(w * (score[, 2] - score[, 1])^2)
    e <- function(t) loss((1 - t) * score[, 1] + t * score[, 2]) - loss(score[, 3])
    r <- replacement_gain(y, score[, 3], score[, 1], score[, 2],
                          positive_weight = alpha, paths = 3, extra = 3)
    expect_equal(r$comparisons, 21)
    expect_equal(r$disagreement, d, tolerance = 1e-11)
    expect_equal(r$gain, e(r$weight), tolerance = 1e-11)
    geo <- gain_geometry(e(0), e(1), d)
    expect_true(geo$feasible)
    expect_true(loss(score[, 3]) >= geo$lower - 1e-12)
    expect_true(loss(score[, 3]) <= geo$upper + 1e-12)
    a <- r$anchors
    a$lower <- pmax(-1, a$gain - stats::runif(5, 0, .15))
    a$upper <- pmin(1, a$gain + stats::runif(5, 0, .15))
    z <- replacement_bounds(a, c(max(d - .1, 0), min(d + .1, 1)))
    expect_true(z$lower <= r$gain + 1e-11 && r$gain <= z$upper + 1e-11)
    curves <- segment_basis(g) %*% t(z$vertices)
    expect_lt(abs(z$lower - min(curves)), 1e-7)
    expect_lt(abs(z$upper - min(apply(curves, 1, max))), .0005)
    expect_equal(z$upper, replacement_bounds(a[5:1, ], c(max(d - .1, 0),
                 min(d + .1, 1)))$upper, tolerance = 1e-9)
  }
})

test_that("invalid, empty and nearly singular inputs fail closed", {
  x <- data.frame(weight = c(0, .5, 1), lower = c(1, -1, 1), upper = c(1, -1, 1))
  expect_error(replacement_bounds(x, 0:1), "region")
  expect_error(replacement_bounds(x[-3, ], 0:1))
  expect_error(replacement_bounds(x, c(.4, .1)), "two ordered numbers")
  expect_error(replacement_bounds(transform(x, lower = NA_real_), 0:1))
  expect_error(replacement_bounds(transform(x, weight = c(0, 1e-6, 1)), 0:1))
  expect_error(replacement_gain(0:1, 0:1, 0:1, 0:1))
  expect_error(replacement_gain(rep(0:1, 2), 1:4, 1:4, 1:4))
  expect_error(replacement_gain(rep(0:1, 2), 0:1, 0:1, 0:1, paths = 0))
  expect_error(replacement_gain(rep(0:1, 2), rep(.5, 4), rep(.4, 4), rep(.6, 4),
                                weights = c(0, .5)), "include 0 and 1")
})

test_that("anchors are limited, family sizes stay exact and names match", {
  x <- data.frame(weight = seq(0, 1, length.out = 42), lower = -0.05,
                  upper = 0.05)
  expect_error(replacement_bounds(x, c(0.1, 0.2)), "at most 41 anchors")
  y <- rep(0:1, 20)
  p <- rep(c(0.3, 0.7), 20)
  expect_error(replacement_gain(y, p, p * 0, p * 0 + 1,
                                weights = seq(0, 1, length.out = 42)),
               "at most 41 weights")
  big <- replacement_gain(y, p, p * 0, p * 0 + 1,
                          paths = .Machine$integer.max)
  expect_equal(big$comparisons, 6 * .Machine$integer.max)
  plain <- replacement_gain(y, p, p * 0, p * 0 + 1)
  tag <- function(v) stats::setNames(v, paste0("r", seq_along(y)))
  r <- replacement_gain(tag(y), tag(p), tag(p * 0), tag(p * 0 + 1))
  expect_equal(r$gain, plain$gain)
  expect_error(replacement_gain(tag(y), rev(tag(p)), tag(p * 0),
                                tag(p * 0 + 1)), "identifiers")
  expect_error(replacement_gain(tag(y), tag(p), tag(p * 0), tag(p * 0 + 2)),
               "scores")
  expect_error(replacement_gain(y, p, p * 0, p * 0 + 1, paths = 1e308),
               "too large")
})
