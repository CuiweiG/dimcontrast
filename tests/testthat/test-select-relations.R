test_that("intersection alone cannot guarantee a gain over mixtures", {
  y <- rep(0:1, 4)
  m <- matrix(.55, 8, 1, dimnames = list(NULL, "U"))
  s <- select_relations(y, y * 0, y * 0 + 1, m, list(U = "a"), c(B = 3, U = 4))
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
    select_relations(y, 1 - y, rep(.5, 12), x, b, sizes, t)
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
  expect_error(run(t = -1), "margin must be a single number")
  expect_error(select_relations(rep(1, 12), 1 - y, rep(.5, 12), m, a, w),
               "both zeros and ones")
  m[] <- .5
  expect_identical(run()$selected, "A")
  w["V"] <- 5
  expect_identical(run()$selected, "A")
})
