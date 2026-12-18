label <- c(u1 = "expand", u2 = "expand", k = "retain", d = "reduce")
exact_risks <- function(x) {
  z <- lapply(x, function(v) {
    p <- stats::setNames(v, names(label))
    outer(p, p, "-")
  })
  risk_region(z)
}

test_that("a clear direction can have no certified member", {
  a <- names(label)
  d <- matrix(1, 4, 4, dimnames = list(a, a))
  d[1,3] <- d[2,4] <- -.08
  ans <- decide_dimension(risk_region(d), label, "k")
  expect_identical(ans$status, "direction_only")
  expect_identical(ans$direction, "expand")
  expect_true(is.na(ans$action))
  expect_equal(ans$candidates$fixed_upper[1:2], c(.84,.84))
  expect_equal(ans$families$upper[1], -.08)
  expect_equal(ans$compatible, "expand")
  expect_output(print(ans), "direction_only")
  expect_equal(decide_dimension(risk_region(d), label, "k", margin = .08)$status,
               "undecided")
})

test_that("declaring retention differs from failing to choose", {
  r <- exact_risks(list(A = c(0,.3,.1,.2), B = c(.3,0,.1,.2)))
  z <- decide_dimension(r, label, "k")
  expect_equal(z$direction, "retain")
  expect_equal(z$action, "k")
  expect_equal(z$status, "certified")
  x <- matrix(0, 1, 4, dimnames = list(NULL, names(label)))
  uncertain <- decide_dimension(paired_region(x), label, "k", equivalence = .15)
  expect_equal(uncertain$status, "undecided")
  expect_equal(uncertain$compatible, unique(unname(label)))
  expect_false(uncertain$equivalent)
  tie <- decide_dimension(exact_risks(list(g = rep(.2,4))), label, "k",
                          equivalence = .001)
  expect_equal(tie$status, "equivalent")
  expect_true(is.na(tie$direction))
  expect_equal(decide_dimension(r, label[4:1], "k"), z)
  expect_output(print(uncertain), "Simultaneous")
})

test_that("protect a group even when worst excess decreases", {
  r <- exact_risks(list(A = c(0,.35,.45,.8), B = c(.2,.2,.1,.45)))
  refused <- decide_dimension(r, label, "k")
  expect_equal(refused$status, "direction_only")
  expect_equal(refused$direction, "expand")
  expect_equal(refused$harm_bounds[1, 2], .1)
  yes <- decide_dimension(r, label, "k", harm = c(A = 0, B = .11))
  expect_equal(yes$status, "certified")
  expect_equal(yes$action, "u1")
  expect_identical(yes$direction, "expand")
  r <- exact_risks(list(A = c(.2,.25,.13,.01), B = c(.3,.22,.17,.02)))
  expect_equal(decide_dimension(r, label, "k")$direction, "reduce")
})

test_that("fixed candidates are equivalent to singleton comparisons", {
  set.seed(220327)
  for (i in seq_len(90)) {
    make <- function(j) {
      risk <- stats::setNames(runif(4), names(label))
      z <- outer(risk, risk, "-") + matrix(runif(16),4)
      diag(z) <- 0
      z
    }
    d <- lapply(letters[1:4], make)
    names(d) <- letters[1:4]
    r <- risk_region(d, stats::setNames(runif(4),names(d)))
    tab <- decide_dimension(r, label, "k")
    for (nm in names(label)) {
      v <- family_gap(r, nm, names(label)[label != label[nm]])
      ix <- match(nm, tab$candidates$model)
      expect_equal(tab$candidates$fixed_upper[ix], v$upper)
    }
  }
})

test_that("a safety or direction request must be well defined", {
  r <- exact_risks(list(A = c(.3,.31,.4,.45)))
  expect_error(decide_dimension(r, label[-1], "k"), "labels")
  expect_error(decide_dimension(r, label, "q"), "reference")
  expect_error(decide_dimension(r, label, names(label)), "one reference")
  expect_error(decide_dimension(r, label, "k", harm = c(B = .1)), "harm")
  expect_error(decide_dimension(r, label, "k", harm = NA), "harm")
  expect_error(decide_dimension(r, label, "k", margin = -1),
               "margin must be a single number between 0 and 1")
  expect_error(decide_dimension(r, label, "k", equivalence = 1.1),
               "equivalence must be a single number")
  expect_error(decide_dimension(list(), label, "k"), "region")
})
