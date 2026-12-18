test_that("Brier gain equals the exact residual improvement", {
  y <- c(0, 0, 1, 1, 1)
  ref <- rep(0.5, 5)
  q <- c(0, 0, 0.5, 0.5, 0.5)
  g <- prediction_gain(y, ref, q)
  expect_equal(g$gain, 0.125)
  expect_equal(g$g0, 0.25)
  expect_equal(g$g1, 0)
  expect_equal(g$gain, 2 * g$alignment - g$displacement)
  h <- prediction_gain(y, q, ref)
  expect_equal(h$lower, -g$upper)
  expect_equal(h$upper, -g$lower)
  for (p in c(0, 0.25, 1)) {
    a <- prediction_gain(y, ref, q, p)
    expect_equal(a$gain, (1 - p) * 0.25)
    expect_true(a$lower <= a$gain && a$gain <= a$upper)
  }
  expect_error(prediction_gain(1:3, ref, q), "zeros and ones")
  expect_error(prediction_gain(data.frame(y = y), ref, q), "zeros and ones")
  expect_error(prediction_gain(y, ref[-1], q), "one per record of y")
  expect_error(prediction_gain(y, ref, 2 * q + 1), "scores")
  expect_error(prediction_gain(y, ref, q, 1.1), "positive_weight")
  expect_error(prediction_gain(y, ref, q, comparisons = 1.5), "whole number")
  expect_error(prediction_gain(y, ref, q, alpha = 1), "strictly between")
  a <- prediction_gain(y, ref, c(0, 0.3, 0.1, 0.9, 0.8), method = "normal")
  expect_equal(a$upper, min(1, a$gain + qnorm(0.975) * a$se))
  expect_error(prediction_gain(y, ref, q, method = "bounded"), "should be one of")
})

test_that("a degenerate normal interval triggers a warning", {
  y <- rep(0:1, 25)
  expect_warning(flat <- prediction_gain(y, y, y, method = "normal"),
                 "zero length")
  expect_equal(c(flat$lower, flat$upper), c(0, 0))
  safe <- prediction_gain(y, y, y)
  expect_lt(safe$lower, 0)
  expect_gt(safe$upper, 0)
  expect_silent(prediction_gain(y, .4 + .2 * y, .3 + .4 * y))
})

test_that("site requirements, strict superiority and tolerance are distinct", {
  d <- function(v) data.frame(lower = v, upper = v)
  expect_equal(width_decision(d(.03), d(0), d(.03)), "expand")
  expect_equal(width_decision(d(.01), d(0), d(.01)), "reduce")
  expect_equal(width_decision(d(0), d(-.04), d(.04)), "retain")
  expect_equal(width_decision(d(c(0, .03)), d(c(0, 0)), d(c(0, .03))),
               "withhold")
  expect_error(width_decision(d(.6), d(-.4), d(-.1)), "Incompatible")
  expect_error(width_decision(d(.6), d(-.4), d(1), -1), "margin")
  expect_error(width_decision(d(0), d(0), d(NA_real_)), "interval")
})

test_that("weight boundaries account for strict and constant inequalities", {
  d <- function(x) data.frame(lower = x, upper = x)
  a <- list(eb = d(.5), rb = d(0), er = d(.5))
  b <- list(eb = d(-.5), rb = d(0), er = d(-.5))
  x <- width_window(a, b, 0)
  expect_equal(x$upper[1], .5)
  expect_false(x$upper_closed[1])
  expect_equal(x$lower[2], .5)
  expect_true(x$lower_closed[2])
  expect_true(x$empty[3])
  expect_error(width_window(a, 0), "named")
  expect_error(width_window(a, lapply(b, function(z) rbind(z, z))),
               "same number of sites")
  set.seed(124)
  for (j in 1:12) {
    draw <- function() {
      e <- runif(2, -.25, .25)
      r <- runif(2, -.25, .25)
      list(eb = d(e), rb = d(r), er = d(e - r))
    }
    a <- draw()
    b <- draw()
    z <- width_window(a, b)
    correct <- vapply(seq(0, 1, by = .04), function(w) {
      mid <- Map(function(x, y) (1 - w) * x + w * y, a, b)
      label <- do.call(width_decision, mid)
      i <- !z$empty & (w > z$lower | (w == z$lower & z$lower_closed)) &
        (w < z$upper | (w == z$upper & z$upper_closed))
      identical(if (any(i)) z$direction[i] else "withhold", label)
    }, logical(1))
    expect_true(all(correct))
  }
})

test_that("named scores match and nearly flat intervals trigger a warning", {
  set.seed(2)
  y <- stats::rbinom(400, 1, 0.4)
  ref <- stats::plogis(stats::rnorm(400) + 2 * y - 1)
  cand <- stats::plogis(stats::rnorm(400, sd = 0.5) + 2.5 * y - 1.25)
  plain <- prediction_gain(y, ref, cand)
  names(y) <- names(ref) <- names(cand) <- paste0("r", seq_along(y))
  expect_equal(prediction_gain(y, ref, cand), plain)
  expect_error(prediction_gain(y, ref[sample(400)], cand), "identifiers")
  expect_error(prediction_gain(y, unname(ref), cand), "unname")
  dup <- rep(c("a", "b"), 200)
  named <- lapply(list(y, ref, cand), stats::setNames, dup)
  expect_error(do.call(prediction_gain, named), "unique, non-missing and non-blank")
  y <- rep(0:1, 500)
  p <- stats::plogis(stats::rnorm(1000) + 2 * y - 1)
  expect_warning(prediction_gain(y, p, p * (1 - 2e-15), method = "normal"),
                 "zero length")
  expect_silent(prediction_gain(y, p, p^2, method = "normal"))
  expect_error(prediction_gain(y, p, p, -1), "positive_weight must be a single")
  expect_error(prediction_gain(y, p, p, comparisons = 0),
               "comparisons must be a single whole number")
  expect_error(prediction_gain(y, p, p, alpha = 2), "alpha must be a single")
  expect_error(prediction_gain(y, p, p, alpha = 0), "strictly between")
})
