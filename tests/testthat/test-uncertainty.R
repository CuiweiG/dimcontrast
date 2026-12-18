# Enumerate all 64 outcomes to check the product inequality without a
# distributional approximation or identical distribution assumption.
test_that("heterogeneous Bernoulli outcomes obey the product inequality", {
  sums <- expand.grid(rep(list(c(0, 1)), 6))
  a <- as.matrix(sums)
  rule <- bet_grid()
  probs <- c(.11, .19, .65, .86, .38, .52)
  mass <- apply(a, 1, function(x) prod(ifelse(x == 1, probs, 1 - probs)))
  for (v in list(1:6, rep(1, 6), c(10, 2, 1, 1, 1, 2))) {
    w <- v / sum(v)
    target <- sum(w * (2 * probs - 1))
    test <- function(data, mu) {
      numerator <- apply(1 - outer((2 * data - 1) * w / max(w), rule$lambda),
                         2L, prod)
      denominator <- (1 - rule$lambda * mu / (6 * max(w)))^6
      sum(exp(rule$log_prior) * numerator / denominator)
    }
    expect_lte(sum(mass * apply(a, 1L, test, mu = target)), 1 + 1e-12)
    for (alpha in c(.1, .5, .9)) {
      end <- apply(a, 1, function(x) bet_upper(2*x-1, w, log(1/alpha)))
      expect_lte(sum(mass[end < target]), alpha)
      at <- vapply(seq_along(end), function(i) test(a[i, ], end[i]), numeric(1))
      expect_true(all(end >= 1 | abs(at*alpha - 1) < 1e-8))
    }
  }
})

test_that("simultaneous limits cover paired loss differences on a binary grid", {
  a <- c("A", "B", "C")
  count <- 32
  levels <- 0:count
  losses <- matrix(c(0, .2, 1, 1, .35, 0), nrow = 2, byrow = TRUE)
  colnames(losses) <- a
  regions <- lapply(levels, function(k) {
    i <- rep(c(1L, 2L), c(k, count-k))
    paired_region(losses[i, , drop = FALSE], alpha = .1)
  })
  for (p in seq(0, 1, .02)) {
    r <- drop(c(p, 1 - p) %*% losses)
    y <- outer(r, r, "-")
    wrong <- vapply(regions, function(d) any(y > d$d[[1]] + 1e-10), logical(1))
    expect_lte(sum(stats::dbinom(levels[wrong], count, p)), .1)
  }
})

test_that("population and weight specification preserves alignment", {
  a <- cbind(one = (1:8)/8, two = ((1:8) %% 2), three = (8:1)/8)
  grp <- rep(letters[1:2], each = 4L)
  m <- cbind(a = grp == "a", b = grp == "b")
  w <- seq_len(8L)
  b <- paired_region(a, grp, w)
  expect_equal(b, paired_region(a, m, cbind(a = w, b = w)))
  expect_equal(b, paired_region(a[8:1, ], m[8:1, ], 2 * w[8:1]))
  expect_equal(b$n, c(a = 4, b = 4))
  expect_equal(b$comparisons, 12)
  expect_equal(b$n_eff[1], c(a = 100 / 30))
  expect_equal(unname(b$estimate["one","b"]), weighted.mean(a[5:8, 1], 5:8))
  wide <- paired_region(a, cbind(m, all = TRUE), w)
  expect_equal(wide$comparisons, 18)
  expect_true(all(wide$d[[1]] >= b$d[[1]] - 1e-10))
  expect_equal(paired_region(a, weights = as.numeric(w < 5)),
               paired_region(a[1:4, ]))
  expect_equal(paired_region(a, alpha = .05, method = "hoeffding")$d[[1]][1,2],
               min(1, mean(a[,1] - a[,2]) + sqrt(2 * log(120) / 8)))
})

test_that("bounded mixtures allow constant differences without certainty", {
  n <- 1800
  a <- cbind(yes = rep(0, n), no = rep(.12, n), tied = rep(0, n))
  region <- paired_region(a)
  expect_lt(region$d[[1]][1, 2], 0)
  expect_gt(region$d[[1]][1, 3], 0)
  expect_equal(region$d[[1]][2, 1], region$d[[1]][2, 3])
  expect_lt(family_gap(region, c("yes", "tied"))$upper, -.10)
  single <- paired_region(rbind(c(A = 1, B = 0)))
  expect_equal(unname(single$d[[1]][1, 2]), 1)
  expect_gt(single$d[[1]][2, 1], 0)
})

test_that("malformed input and absent groups are rejected", {
  x <- cbind(raw = c(1, 0, .5), reduction = c(1, 0, .6))
  expect_error(paired_region(x * 2), "loss matrix")
  expect_error(paired_region(x - 1), "loss matrix")
  expect_error(paired_region(x, alpha = 1), "alpha")
  expect_error(paired_region(x, alpha = 0), "alpha")
  expect_error(paired_region(x, c("a", NA, "b")), "population label")
  expect_error(paired_region(x, 1:3), "population label")
  expect_error(paired_region(x, factor(c("a", "b", "a"), levels = c("a", "b", ""))),
               "distinct and non-empty")
  expect_error(paired_region(x, weights = c(1, -1, 1)), "Weights")
  expect_error(paired_region(x, weights = c(1, 1)), "weight")
  expect_error(paired_region(x, weights = matrix(1, 3, 1)), "match")
  expect_error(paired_region(x, matrix(1, 3, 1)), "logical")
  expect_error(paired_region(x, factor(rep("a", 3), levels = c("a", "b"))), "positive")
  expect_error(paired_region(x, weights = rep(0, 3)), "positive")
  inf <- x
  inf[3, 1] <- NaN
  expect_error(paired_region(inf), "finite")
})

test_that("unit sizes as weights give the mean over records", {
  set.seed(8)
  size <- rep(1:4, 10)
  unit <- rep(seq_along(size), size)
  loss <- cbind(R = stats::runif(length(unit)), B = stats::runif(length(unit)))
  means <- rowsum(loss, unit) / size
  expect_equal(c(paired_region(means, weights = size)$estimate),
               unname(colMeans(loss)))
  expect_false(isTRUE(all.equal(c(paired_region(means)$estimate),
                                unname(colMeans(loss)))))
})
