test_that("intersection alone cannot guarantee a gain over mixtures", {
  y <- rep(0:1, 4)
  m <- matrix(.55, 8, 1, dimnames = list(NULL, "U"))
  s <- select_relations(y, y * 0 + 1, y * 0, m, list(U = "a"), c(B = 3, U = 4))
  expect_true(s$candidates$intersection)
  expect_equal(s$candidates$endpoint, .2475)
  expect_equal(s$candidates$minimum, -.0025)
  expect_equal(s$paths$weight, c(.5, .5))
  expect_equal(s$selected, "U")
})

test_that("omission reselects a survivor and screens every non-essential block", {
  y <- rep(0:1, 6)
  m <- cbind(A = .25 + .5 * y, V = .125 + .75 * y, AV = y)
  w <- c(V = 6, AV = 8, A = 5, B = 3)
  a <- list(A = "a", V = "v", AV = c("a", "v"))
  run <- function(t = 0, x = m, b = a, sizes = w) {
    select_relations(y, rep(.5, 12), 1 - y, x, b, sizes, t)
  }
  s <- run()
  expect_identical(s$standard, "AV")
  expect_identical(s$selected, "V")
  expect_equal(s$candidates$minimum[2:3], c(3, 1) / 64)
  expect_equal(s$paths$rival[s$paths$model == "AV"], c("B", "V", "A"))
  expect_equal(s$candidates$intersection, c(FALSE, TRUE, TRUE))
  expect_equal(run(1 / 64)$common$AV, "v")
  expect_false(run(1 / 64)$candidates$intersection[3])
  expect_equal(run(x = m[, 3:1])$selected, "V")
  expect_error(run(x = m[-1, ]), "one row per record")
  expect_error(run(b = list(A = "")), "named list")
  expect_error(run(sizes = w[-1]), "positive whole numbers")
  expect_error(run(t = -1), "margin must be a single non-negative number")
  expect_error(select_relations(rep(1, 12), rep(.5, 12), 1 - y, m, a, w),
               "both zeros and ones")
  m[] <- .5
  expect_identical(run()$selected, "A")
  w["V"] <- 5
  expect_identical(run()$selected, "A")
})

test_that("scores follow compare_widths() and may be named or a data frame", {
  expect_identical(names(formals(select_relations))[1:4],
                   names(formals(compare_widths))[1:4])
  y <- rep(0:1, 6)
  m <- cbind(A = .25 + .5 * y, V = .125 + .75 * y, AV = y)
  w <- c(V = 6, AV = 8, A = 5, B = 3)
  a <- list(A = "a", V = "v", AV = c("a", "v"))
  red <- rep(.5, 12)
  ref <- 1 - y
  s <- select_relations(y, red, ref, m, a, w)
  expect_identical(s$selected, "V")
  expect_equal(select_relations(y, red, ref, as.data.frame(m), a, w), s)
  id <- paste0("r", seq_along(y))
  named <- m
  rownames(named) <- id
  tag <- function(v) stats::setNames(v, id)
  expect_equal(select_relations(tag(y), tag(red), tag(ref), named, a, w)$paths,
               s$paths)
  expect_error(select_relations(tag(y), red, ref, m, a, w), "identifiers")
  expect_error(select_relations(tag(y), tag(red), tag(ref), named[12:1, ],
                                a, w), "identifiers")
})

test_that("losses equal up to rounding are tied and split by width", {
  y <- rep(0:1, 6)
  m <- cbind(A = rep(.4, 12), V = rep(.4 + 1e-14, 12), W = rep(.35, 12))
  s <- select_relations(y, rep(.5, 12), 1 - y, m,
                        list(A = "a", V = "v", W = "w"),
                        c(B = 3, A = 5, V = 6, W = 4))
  expect_lt(s$candidates$loss[2], s$candidates$loss[1])
  expect_identical(s$standard, "A")
  w_rows <- s$paths$model == "W" & s$paths$omitted %in% "w"
  expect_identical(s$paths$rival[w_rows], "A")
  expect_identical(s$common$V, character(0))
  expect_false(s$candidates$intersection[2])
})

test_that("the reduced score, not the reference, is mixed with each rival", {
  y <- rep(0:1, 6)
  m <- cbind(A = .45 + .1 * y, W = rep(1, 12))
  s <- select_relations(y, rep(0, 12), 1 - y, m, list(A = "a", W = "w"),
                        c(B = 3L, A = 4L, W = 4L))
  a <- s$paths[s$paths$model == "A" & s$paths$omitted %in% "a", ]
  expect_identical(a$rival, "W")
  expect_equal(a$weight, 0.5)
  expect_equal(s$candidates$minimum[s$candidates$model == "A"], 0.0475)
})
