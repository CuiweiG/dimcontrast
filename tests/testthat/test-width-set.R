test_that("closed ranges respect strict witnesses at equality", {
  menu <- c("R", "B", "P", "A")
  x <- data.frame(from = "A", to = menu[1:3], lower = c(.25, .125, 0))
  x$upper <- x$lower
  for (m in c(0, .125, .25, 1)) {
    ans <- width_set(menu, x, m, pad = 0)
    expect_equal(ans$possible, if (m < .125) "E" else if (m < .25) "B" else "R")
  }
  expect_equal(width_set(menu, x[0, ])$possible, c("R", "B", "E"))
  x <- rbind(x, data.frame(from = "B", to = "R", lower = .2, upper = .8))
  expect_error(width_set(menu, x), "Inconsistent")
  expect_error(width_set(menu[-1], x), "three distinct names")
  expect_error(width_set(c(menu, "A"), x), "three distinct names")
  expect_error(width_set(menu, x, pad = -1),
               "pad must be a single non-negative number")
  x$to <- factor(x$to)
  expect_error(width_set(menu, x), "character columns from and to")
})

test_that("graph witnesses agree with exhaustive integral potentials", {
  set.seed(770)
  menu <- c("R", "B", "D", "A")
  g <- as.matrix(expand.grid(rep(list((0:4) / 4), 4)))
  colnames(g) <- menu
  edges <- utils::combn(menu, 2)
  dif <- g[, edges[2, ]] - g[, edges[1, ]]
  for (i in 1:100) {
    v <- dif[sample.int(nrow(g), 1), ]
    d <- sample(0:4, 1) / 4
    lo <- pmax(-1, v - sample(0:4, 6, TRUE) / 4)
    hi <- pmin(1, v + sample(0:4, 6, TRUE) / 4)
    a <- data.frame(from = edges[1, ], to = edges[2, ], lower = lo, upper = hi,
                    row.names = NULL)
    ok <- colSums(t(dif) < lo | t(dif) > hi) == 0
    h <- g[ok, , drop = FALSE]
    b <- apply(h, 1, min) + d
    expected <- ifelse(h[, 1] <= b, "R", ifelse(h[, 2] <= b, "B", "E"))
    expect_setequal(width_set(menu, a, d, pad = 0)$possible, unique(expected))
  }
})

test_that("paired errors use the same truth for both policies", {
  u <- list(c("R", "B"), "E", c("R", "E"))
  p <- c("B", "E", "R")
  x <- paired_width_error(u, p, c("B", "R", "B"), c(5, 2, 1))
  expect_equal(x$lower, -3 / 8)
  expect_equal(x$upper, -2 / 8)
  expect_equal(paired_width_error(u, p, p)$lower, 0)
  expect_error(paired_width_error(u, p, "E"))
  expect_error(paired_width_error(u, p, p, rep(0, 3)), "positive sum")
  expect_error(paired_width_error(list("x"), "B", "B"))
  names(u) <- names(p) <- c("t1", "t2", "t3")
  expect_equal(paired_width_error(u, p, c("B", "R", "B"), c(5, 2, 1))$lower,
               -3 / 8)
  expect_error(paired_width_error(u[3:1], p, c("B", "R", "B")), "Task names")
  expect_error(paired_width_error(u, p, stats::setNames(p, c("a", "b", "c"))),
               "Task names")
})
