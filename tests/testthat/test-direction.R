# Exact comparisons for small integer-grid examples. Compute directly from
# risk vectors, without the column rule, closure or search code.
vectors <- function(mat, scale) {
  k <- nrow(mat)
  v <- as.matrix(expand.grid(rep(list((0:scale) / scale), k)))
  ok <- apply(v, 1, function(w) {
    min(w) == 0 && max(outer(w, w, "-") - mat) < 1e-12
  })
  v[ok, , drop = FALSE]
}

enumerate_gap <- function(ds, scale, left, right, tol) {
  cv <- lapply(ds, vectors, scale = scale)
  val <- cv[[1]] - tol[1]
  if (length(ds) > 1L) {
    for (g in 2:length(ds)) {
      ix <- expand.grid(seq_len(nrow(val)), seq_len(nrow(cv[[g]])))
      val <- unique(pmax(val[ix[[1]], , drop = FALSE],
                         cv[[g]][ix[[2]], , drop = FALSE] - tol[g]))
    }
  }
  lo <- apply(val[, left, drop = FALSE], 1L, min)
  hi <- apply(val[, right, drop = FALSE], 1L, min)
  range(lo - hi)
}

random_table <- function(k, scale) {
  x <- sample(0:scale, k, replace = TRUE)
  d <- outer(x, x, "-") + matrix(sample(0:scale, k^2, TRUE), k, k)
  a <- paste0("m", seq_len(k))
  dimnames(d) <- list(a, a)
  diag(d) <- 0
  pmin(d / scale, 1)
}

direct <- function(table) {
  lapply(table, function(x) outer(x, x, "-"))
}

test_that("a local winner may fail to identify the common direction", {
  ex <- list(
    A = c(up1 = 0, up2 = 0.3, same = 0.1, down = 0.2),
    B = c(up1 = 0.3, up2 = 0, same = 0.1, down = 0.2)
  )
  r <- risk_region(direct(ex))
  up <- c("up1", "up2")
  expect_equal(family_gap(r, up)$lower, 0.2)
  expect_equal(family_gap(r, up)$upper, 0.2)
  expect_equal(family_gap(r, "same")$upper, -0.1)
  for (v in direct(ex)) {
    expect_equal(family_gap(risk_region(v), up)$upper, -0.1)
  }
})

test_that("the best direction and an identified action are distinct", {
  a <- c("up1", "up2", "same", "down")
  m <- matrix(1, 4, 4, dimnames = list(a, a))
  m[1, 3] <- m[2, 4] <- -0.08
  r <- risk_region(m)
  expect_equal(family_gap(r, a[1:2])$upper, -0.08)
  expect_equal(family_gap(r, "up1", a[3:4])$upper, 0.84)
  expect_equal(family_gap(r, "up2", a[3:4])$upper, 0.84)
  expect_equal(r$d[[1]][1, 4], 1 - 0.08 - 0.08)
})

test_that("projection on the paired intervals is sharp on small grids", {
  set.seed(421101)
  for (i in seq_len(130)) {
    k <- sample(2:4, 1)
    s <- sample(2:4, 1L)
    g <- sample(1:3, 1)
    ds <- stats::setNames(replicate(g, random_table(k, s), simplify = FALSE),
                          paste0("site", seq_len(g)))
    budget <- stats::setNames(sample(0:s, g, TRUE)/s, names(ds))
    r <- risk_region(ds, budget)
    left <- sample.int(k, sample.int(k, 1L))
    right <- sample.int(k, sample.int(k, 1L))
    ans <- family_gap(r, r$models[left], r$models[right])
    expect_true(ans$exact)
    expect_equal(c(ans$lower, ans$upper),
                 enumerate_gap(ds, s, left, right, budget))
    expect_equal(ans$lower, unname(ans$attained["lower"]))
    expect_equal(ans$upper, unname(ans$attained["upper"]))
    for (name in c("lower", "upper")) {
      w <- ans$witness[[name]]
      for (j in seq_len(g)) {
        expect_lte(max(outer(w[, j], w[, j], "-") - ds[[j]]), 1e-10)
      }
      obj <- apply(t(t(w)-budget), 1L, max)
      expect_equal(min(obj[left]) - min(obj[right]), ans[[name]])
    }
    z <- family_gap(r, r$models[left], r$models[right], max_nodes = 0)
    expect_lte(z$lower, ans$lower + 1e-10)
    expect_gte(z$upper, ans$upper - 1e-10)
    expect_gte(z$attained[1], ans$lower - 1e-10)
    expect_lte(z$attained[2], ans$upper + 1e-10)
  }
})

test_that("an unconstrained comparison recovers the scalar formula", {
  set.seed(2811)
  for (k in 3:10) {
    d <- risk_region(random_table(k, 29))
    x <- d$d[[1]]
    a <- seq_len(k-1L)
    b <- 2:k
    expect_equal(family_gap(d, d$models[a], d$models[b])$upper,
                 max(apply(x[a, b], 2, min)))
  }
})

test_that("invalid estimates and inconsistent cycles fail explicitly", {
  a <- c("a", "b", "c")
  d <- matrix(1, 3, 3, dimnames = list(a, a))
  d[1, 2] <- -0.1
  d[2, 3] <- -0.2
  r <- risk_region(d)
  expect_equal(r$d[[1]][1, 3], -0.3)
  expect_error(family_gap(r, "x"), "candidate names")
  expect_error(family_gap(r, a), "candidate names")
  expect_error(family_gap(r, "a", max_nodes = 0.1), "whole number")
  expect_error(risk_region(d, c(B = 0.1)), "match")
  expect_error(risk_region(d, -0.1), "Allowances")
  expect_error(risk_region(list(d)), "named")
  expect_error(risk_region(d[3:1, ]), "matching")
  expect_error(risk_region(unname(d)), "names")
  d[3, 1] <- 0.22
  expect_error(risk_region(d), "negative cycle")
  d[3, 1] <- NA_real_
  expect_error(risk_region(d), "finite")
  d[3, 1] <- -2
  expect_error(risk_region(d), "Contradictory")
})
