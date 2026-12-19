test_that("one call matches single comparisons and simultaneous decisions", {
  y <- rep(0:1, 12)
  base <- .35 + y / 4
  small <- rep(.45, 24)
  more <- cbind(U = .25 + .55 * y, V = .4 + .25 * y)
  x <- compare_widths(y, small, base, more)
  expect_s3_class(x, "width_comparison")
  expect_equal(x$comparisons, 5)
  expect_equal(x$units, 24)
  expect_equal(x$empirical, "E")
  expect_output(print(x), "Decision")
  z <- cbind(R = small, B = base, more)
  for (i in seq_len(nrow(x$contrasts))) {
    a <- x$contrasts[i, ]
    g <- prediction_gain(y, z[, a$to], z[, a$from], comparisons = 5)
    expect_equal(as.numeric(a[3:5]), as.numeric(g[1:3]), tolerance = 1e-10)
  }
  expect_identical(x$possible, width_set(colnames(z), x$contrasts)$possible)
  expect_equal(compare_widths(y, small, base, more, margin = 1)$decision, "reduce")
  y <- rep(0:1, 200)
  expect_equal(compare_widths(y, 1 - y, y, cbind(U = y))$decision, "withhold")
  y <- rep(0:1, 2000)
  expect_equal(compare_widths(y, 1 - y, y, cbind(U = y))$decision, "retain")
  expect_equal(compare_widths(y, 1 - y, 1 - y, cbind(U = y))$decision, "expand")
  expect_equal(compare_widths(y, y, y, cbind(U = y))$empirical, "R")
})

test_that("clusters and row names are handled and invalid input is rejected", {
  y <- rep(0:1, 8)
  ref <- .3 + y * .4
  red <- rep(.5, 16)
  m <- cbind(A = y * .9)
  x <- compare_widths(y, red, ref, m)
  z <- compare_widths(y, red, ref, m, cluster = rev(seq_along(y)))
  expect_equal(z$contrasts, x$contrasts)
  g <- compare_widths(y, red, ref, m, cluster = rep(1:4, each = 4))
  expect_equal(g$units, 4)
  expect_equal(g$contrasts$gain, x$contrasts$gain)
  expect_equal(compare_widths(y, red, ref, m, positive_weight = 0)$units, 8)
  expect_error(compare_widths(y, red, ref, m, cluster = y, positive_weight = 1),
               "two clusters")
  expect_error(compare_widths(y, red, ref, m, cluster = 1:2), "one non-missing")
  expect_error(compare_widths(y, red, ref, m, cluster = rep(NA, 16)),
               "one non-missing")
  named <- stats::setNames(rep(1:4, each = 4), paste0("k", 1:16))
  expect_error(compare_widths(y, red, ref, m, cluster = named),
               "differ from those of y")
  expect_equal(compare_widths(y, red, ref, m, cluster = unname(named))$units, 4)
  expect_error(compare_widths(y, red, ref, m, group = rep(1:4, each = 4)),
               "unused argument")
  expect_error(compare_widths(y, red, ref, m, comparisons = 2))
  expect_error(compare_widths(y, red, ref, m, alpha = 0))
  expect_error(compare_widths(y, red, ref, m, alpha = 1))
  expect_error(compare_widths(y, red, ref, m, margin = -1))
  expect_error(compare_widths(y, red, ref, cbind(B = y)))
  expect_error(compare_widths(y, red, ref, cbind(A = y, A = red)))
  expect_error(compare_widths(y, red, ref, y))
  expect_error(compare_widths(y, red, ref + 1, m))
  expect_error(compare_widths(1 - y / 2, red, ref, m))
  expect_error(compare_widths(y, red, ref, m[-1, , drop = FALSE]))
  names(y) <- paste0("id", seq_along(y))
  expect_error(compare_widths(y, red, ref, m), "identifiers")
  rownames(m) <- names(red) <- names(ref) <- names(y)
  expect_equal(compare_widths(y, red, ref, m)$possible, x$possible)
  expect_error(compare_widths(y, red, ref, m[16:1, , drop = FALSE]), "identifiers")
  rownames(m) <- names(red) <- names(ref) <- names(y) <- rep(c("a", "b"), 8)
  expect_error(compare_widths(y, red, ref, m), "unique, non-missing and non-blank")
})

test_that("the frontier matches enumeration of all quarter-grid potentials", {
  set.seed(135)
  ids <- c("R", "B", "U", "V")
  v <- as.matrix(expand.grid(rep(list((0:4) / 4), 4)))
  colnames(v) <- ids
  edges <- utils::combn(ids, 2)
  dif <- v[, edges[2, ]] - v[, edges[1, ]]
  for (i in seq_len(60)) {
    centre <- dif[sample.int(nrow(v), 1), ]
    low <- pmax(-1, centre - sample(0:3, 6, TRUE) / 4)
    high <- pmin(1, centre + sample(0:3, 6, TRUE) / 4)
    ci <- data.frame(from = edges[1, ], to = edges[2, ], lower = low, upper = high,
                     row.names = NULL)
    f <- width_frontier(ids, ci, pad = 0)
    ok <- colSums(t(dif) < low | t(dif) > high) == 0
    a <- v[ok, , drop = FALSE]
    loss <- apply(a, 1, min)
    s <- pmin(a[, 1], a[, 2])
    expect_equal(f$thresholds$lower, unname(c(min(s - loss), min(a[, 1] - loss))))
    expect_equal(f$thresholds$upper, unname(c(max(s - loss), max(a[, 1] - loss))))
    expect_equal(f$fixed$lower, unname(apply(s - a[, 3:4, drop = FALSE], 2, min)))
    expect_equal(f$fixed$upper, unname(apply(s - a[, 3:4, drop = FALSE], 2, max)))
    r <- f$intervals
    for (d in (0:4) / 4) {
      expected <- ifelse(a[, 1] <= loss + d, "R", ifelse(a[, 2] <= loss + d, "B", "E"))
      got <- with(r, direction[!empty & lower <= d & d < upper])
      expect_setequal(got, unique(expected))
      expect_identical(got, width_set(ids, ci, d, pad = 0)$possible)
    }
  }
})

test_that("different site winners do not certify a common expansion", {
  site <- function(winner, rival) {
    ci <- data.frame(from = c(winner, winner, rival, rival), to = rep(c("R", "B"), 2),
                     lower = c(.25, .25, 0, 0), upper = c(.25, .25, 0, 0))
    width_frontier(c("R", "B", winner, rival), ci, pad = 0)
  }
  x <- site("U", "V")
  y <- site("V", "U")
  out <- common_expansion(list(first = x, second = y))
  expect_length(out$supported, 0)
  expect_equal(out$thresholds$lower, c(0, .25))
  expect_equal(out$thresholds$upper, c(0, .25))
  expect_identical(common_expansion(list(a = x))$supported, "U")
  expect_length(common_expansion(list(a = x), .25)$supported, 0)
  expect_error(common_expansion(list(x)))
  expect_error(common_expansion(list(a = x, b = NULL)))
  expect_error(common_expansion(list(a = x, b = site("A", "V"))))
  expect_error(common_expansion(list(a = x, a = y)))
})

test_that("the printed summary names the decision and both thresholds", {
  y <- rep(0:1, 12)
  x <- compare_widths(y, rep(.45, 24), .35 + y / 4, cbind(U = .25 + .55 * y))
  out <- capture.output(seen <- withVisible(print(x)))
  expect_false(seen$visible)
  expect_identical(seen$value, x)
  expect_true(any(grepl("^Decision +withhold$", out)))
  expect_true(any(grepl("^Compatible +reduce, retain, expand$", out)))
  expect_true(any(grepl("^Empirical +expand$", out)))
  expect_true(any(grepl("24 records \\(24 independent units", out)))
  expect_equal(sum(grepl("^ +(expansion|reduction) ", out)), 2)
})

test_that("scores named by predict() are reported with a remedy", {
  y <- rep(0:1, 8)
  red <- stats::setNames(rep(.5, 16), seq_len(16))
  ref <- stats::setNames(.3 + y * .4, seq_len(16))
  m <- cbind(A = y * .9)
  rownames(m) <- seq_len(16)
  expect_error(compare_widths(y, red, ref, m), "unname")
  expect_error(compare_widths(y, unname(red), unname(ref), m), "rownames")
  bare <- m
  rownames(bare) <- NULL
  plain <- compare_widths(y, unname(red), unname(ref), bare)
  named <- compare_widths(stats::setNames(y, seq_len(16)), red, ref, m)
  expect_equal(plain$contrasts, named$contrasts)
})

test_that("limits from a region can be read as width contrasts", {
  set.seed(3)
  loss <- cbind(R = rbinom(300, 1, .4), B = rbinom(300, 1, .3),
                A = rbinom(300, 1, .2)) * 1
  h <- paired_region(loss)$d$overall
  ci <- data.frame(from = c("A", "A", "R"), to = c("R", "B", "B"))
  ci$lower <- -h[cbind(ci$from, ci$to)]
  ci$upper <- h[cbind(ci$to, ci$from)]
  w <- rep(1 / 300, 300)
  level <- log(6 / .05)
  for (i in seq_len(3)) {
    d <- loss[, ci$to[i]] - loss[, ci$from[i]]
    expect_lte(ci$upper[i], bet_upper(d, w, level) + 1e-12)
    expect_gte(ci$lower[i], -bet_upper(-d, w, level) - 1e-12)
    expect_lte(ci$lower[i], mean(d))
    expect_gte(ci$upper[i], mean(d))
  }
  expect_identical(width_set(colnames(loss), ci)$possible, "E")
})

test_that("a data frame of expanded scores gives the same comparison", {
  y <- rep(0:1, 12)
  red <- rep(.45, 24)
  ref <- .35 + y / 4
  m <- cbind(U = .25 + .55 * y, V = .4 + .25 * y)
  expect_equal(compare_widths(y, red, ref, as.data.frame(m)),
               compare_widths(y, red, ref, m))
  expect_error(compare_widths(y, red, ref, data.frame(U = letters[1:24])),
               "data frame")
})

test_that("the plot method draws on any device and returns its input", {
  y <- rep(0:1, 12)
  x <- compare_widths(y, rep(.45, 24), .35 + y / 4, cbind(U = .25 + .55 * y))
  grDevices::pdf(NULL)
  seen <- withVisible(plot(x))
  expect_false(seen$visible)
  expect_identical(seen$value, x)
  expect_silent(plot(x, xlim = c(0, .5), main = "Check", xlab = "d"))
  expect_silent(plot(x, main = NULL))
  expect_silent(plot(x, main = "Check", cex.main = 1.5, col.main = "grey40",
                     font.main = 1, family = "serif"))
  sure <- compare_widths(rep(0:1, 2000), rep(1:0, 2000), rep(0:1, 2000),
                         cbind(U = rep(0:1, 2000)))
  expect_identical(sure$decision, "retain")
  expect_silent(plot(sure))
  expect_silent(plot(x, xlim = c(0.2, 0.3)))
  expect_silent(plot(x, xlim = c(5, 6)))
  expect_silent(plot(x, axes = TRUE, ylim = c(0, 1), type = "p"))
  expect_error(plot(x, col = "black"), "three colours")
  grDevices::dev.off()
})

test_that("decision zones name the only compatible direction or withhold", {
  iv <- data.frame(direction = c("R", "B", "E"), lower = c(.02, .006, 0),
                   upper = c(Inf, .04, .018), empty = FALSE)
  z <- decision_zones(iv, 0, .05)
  expect_identical(z$label,
                   c("expand", "withhold", "retain", "withhold", "reduce"))
  expect_equal(z$left, c(0, .006, .018, .02, .04))
  expect_equal(z$right, c(.006, .018, .02, .04, .05))
  part <- decision_zones(iv, .01, .03)
  expect_identical(part$label, c("withhold", "retain", "withhold"))
  expect_equal(range(c(part$left, part$right)), c(.01, .03))
  iv$empty[2] <- TRUE
  expect_identical(decision_zones(iv, 0, .05)$label,
                   c("expand", "reduce"))
  expect_identical(nrow(decision_zones(iv, .05, .05)), 0L)
})

test_that("the strip names the decision compare_widths() makes there", {
  set.seed(1)
  n <- 3000
  y <- rbinom(n, 1, 0.3)
  red <- rep(0.3, n)
  ref <- plogis(qlogis(0.3) + 0.8 * (y - 0.3))
  big <- cbind(E = plogis(qlogis(0.3) + 1.2 * (y - 0.3)))
  x <- compare_widths(y, red, ref, big, margin = 0.06)
  z <- decision_zones(x$frontier$intervals, 0, 0.2)
  expect_setequal(z$label, c("reduce", "retain", "expand", "withhold"))
  here <- z$left <= x$margin & x$margin < z$right
  expect_identical(z$label[here], x$decision)
  for (j in seq_len(nrow(z))) {
    mid <- (z$left[j] + z$right[j]) / 2
    expect_identical(compare_widths(y, red, ref, big, margin = mid)$decision,
                     z$label[j])
  }
})

test_that("bars are clipped to the plotted range and marked where they go on", {
  iv <- data.frame(direction = c("R", "B", "E"), lower = c(.02, .006, 0),
                   upper = c(Inf, .04, .018), empty = FALSE)
  whole <- bar_extents(iv, -.002, .05)
  expect_identical(whole$row, 1:3)
  expect_identical(whole$open_left, rep(FALSE, 3))
  expect_identical(whole$open_right, c(TRUE, FALSE, FALSE))
  part <- bar_extents(iv, .01, .03)
  expect_identical(part$row, 1:3)
  expect_equal(part$left, c(.02, .01, .01))
  expect_equal(part$right, c(.03, .03, .018))
  expect_identical(part$open_left, c(FALSE, TRUE, TRUE))
  expect_identical(part$open_right, c(TRUE, TRUE, FALSE))
  iv$empty[2] <- TRUE
  expect_identical(bar_extents(iv, .019, .05)$row, 1L)
  expect_identical(nrow(bar_extents(iv, .05, .06)), 1L)
  expect_identical(nrow(bar_extents(iv[3, ], .02, .05)), 0L)
})

test_that("tint mixes a colour with white", {
  expect_identical(tint("#000000", 0), "#FFFFFF")
  expect_identical(tint("#0072B2", 1), "#0072B2")
  expect_identical(tint("#000000", .5), "#808080")
})

test_that("a direction is reported at the closed lower end of its range", {
  set.seed(4411)
  for (it in 1:77) {
    k <- sample(1:4, 1)
    m <- c("R", "B", paste0("A", seq_len(k)))
    x <- runif(length(m), 0, 0.6)
    p <- t(utils::combn(m, 2))
    tr <- x[match(p[, 2], m)] - x[match(p[, 1], m)]
    ci <- data.frame(from = p[, 1], to = p[, 2],
                     lower = pmax(-1, tr - rexp(nrow(p), 20)),
                     upper = pmin(1, tr + rexp(nrow(p), 20)))
    f <- width_frontier(m, ci)$intervals
    for (d in c(f$lower, f$upper[is.finite(f$upper)])) {
      expect_identical(width_set(m, ci, d)$possible,
                       with(f, direction[!empty & lower <= d & d < upper]))
    }
  }
  expect_false(f$empty[2])
  expect_true("B" %in% width_set(m, ci, f$lower[2])$possible)
  expect_false("B" %in% width_set(m, ci, f$upper[2])$possible)
})

test_that("the retention range agrees with a second closure of the paths", {
  set.seed(52)
  direct <- function(h, d) {
    g <- h
    g[, "B"] <- pmin(g[, "B"], d)
    for (i in seq_len(nrow(g))) g <- pmin(g, outer(g[, i], g[i, ], "+"))
    all(diag(g) >= 0) && max(g[, "R"]) > d
  }
  for (it in 1:150) {
    m <- c("R", "B", paste0("A", seq_len(sample(1:3, 1))))
    x <- runif(length(m), 0, 0.5)
    p <- t(utils::combn(m, 2))
    tr <- x[match(p[, 2], m)] - x[match(p[, 1], m)]
    ci <- data.frame(from = p[, 1], to = p[, 2],
                     lower = pmax(-1, tr - rexp(nrow(p), 15)),
                     upper = pmin(1, tr + rexp(nrow(p), 15)))
    f <- width_frontier(m, ci, pad = 0)
    ends <- with(f$intervals, c(lower, upper[is.finite(upper)]))
    for (d in runif(6, 0, 0.6)) {
      if (min(abs(d - ends)) < 1e-9) next
      expect_identical(direct(f$upper, d),
                       "B" %in% width_set(m, ci, d, pad = 0)$possible)
    }
  }
})

test_that("a single site has one expansion threshold", {
  ci <- data.frame(from = c("R", "R", "R", "B", "B", "U"),
                   to = c("B", "U", "V", "U", "V", "V"),
                   lower = c(-.5, -1, -.75, -1, -1, -.5),
                   upper = c(.25, -.25, -.75, -.5, 0, .5))
  f <- width_frontier(c("R", "B", "U", "V"), ci, pad = 0)
  expect_equal(max(f$fixed$lower), .25)
  expect_equal(f$thresholds$lower[1], .5)
  one <- common_expansion(list(only = f))$thresholds
  expect_equal(one$lower, c(.5, .5))
  expect_equal(one$upper, c(1, 1))
})
