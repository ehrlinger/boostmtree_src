# `predict(use.cv.flag = TRUE)` returns cross-validated curves on the time grid
# (`muhat`) as well as at the visit times (`mu`). At each step where a subject
# is out of bag, its grid curve takes the node coefficients refitted without
# it. These are not held-out curves: the trees share the fit's gradients.

cv.grid.fit <- function(family) {
  set.seed(11)
  d <- simLong(n = 30, n.time = 4, rho = 0.8, model = 2, family = "continuous", q = 0)$data.list
  y <- switch(family,
    continuous = d$y,
    binary = as.integer(d$y > stats::median(d$y)),
    ordinal = cut(d$y, stats::quantile(d$y, c(0, 1 / 3, 2 / 3, 1)),
                  labels = 0:2, include.lowest = TRUE, ordered_result = TRUE)
  )
  set.seed(12)
  boostmtree(d$features, d$time, d$id, y, family = family, M = 10, cv.flag = TRUE, verbose = FALSE)
}

# The grid is the training times, so each subject's visits sit on it exactly.
muhat.at.visits <- function(prediction, fit) {
  lapply(seq_len(fit$n), function(i) {
    prediction$muhat[[i]][match(fit$time[[i]], prediction$time.grid)]
  })
}

for (family in c("continuous", "binary")) {
  test_that(paste("cross-validated grid curves agree with cross-validated `mu` at the visits,", family), {
    fit <- cv.grid.fit(family)
    cv <- predict(fit, use.cv.flag = TRUE)
    ordinary <- predict(fit)

    expect_false(is.null(cv$muhat))
    expect_identical(cv$time.grid, fit$time.unique)
    expect_length(cv$muhat, fit$n)
    expect_equal(muhat.at.visits(cv, fit), cv$mu, tolerance = 1e-12)
    # The out-of-bag curves are not the ordinary ones.
    expect_gt(max(abs(unlist(cv$muhat) - unlist(ordinary$muhat))), 1e-3)
    # The ordinary path is untouched: its curves still pass through its `mu`.
    expect_equal(muhat.at.visits(ordinary, fit), ordinary$mu, tolerance = 1e-12)
    if (family == "binary") {
      expect_false(is.null(cv$prob.hat.class))
      expect_equal(cv$prob.hat.class[[2]], cv$muhat)
    }
  })
}

test_that("cross-validated grid curves agree with `mu` at the visits for an ordinal fit", {
  fit <- cv.grid.fit("ordinal")
  cv <- predict(fit, use.cv.flag = TRUE)
  ordinary <- predict(fit)
  expect_length(cv$muhat, fit$n.q)
  # The ordinal floor is taken on the running sum, as at the visit times, so
  # each threshold's curve passes through its `mu`.
  for (q in seq_len(fit$n.q)) {
    at.visits <- lapply(seq_len(fit$n), function(i) {
      cv$muhat[[q]][[i]][match(fit$time[[i]], cv$time.grid)]
    })
    expect_equal(at.visits, cv$mu[[q]], tolerance = 1e-12)
  }
  expect_false(is.null(cv$prob.hat.class))
  expect_gt(max(abs(unlist(cv$muhat) - unlist(ordinary$muhat))), 1e-3)
})

test_that("`.extrapolate = FALSE` still skips the grid curves under `use.cv.flag`", {
  fit <- cv.grid.fit("continuous")
  cv <- predict(fit, use.cv.flag = TRUE, .extrapolate = FALSE)
  expect_null(cv$muhat)
  expect_null(cv$time.grid)
})

test_that("cross-validated grid curves agree with the `partial = TRUE` route on a sub-grid", {
  # A common grid other than the training times is reached through
  # `partial = TRUE` with the fitted subjects; on training times the two
  # routes must give the same curves.
  fit <- cv.grid.fit("continuous")
  cv <- predict(fit, use.cv.flag = TRUE)
  grid <- fit$time.unique[seq(1L, length(fit$time.unique), by = 3L)]
  on.grid <- predict(fit, x = fit$x, tm = grid, partial = TRUE, use.cv.flag = TRUE)
  expect_true(on.grid$use.cv.flag)
  expect_equal(
    on.grid$mu,
    lapply(cv$muhat, function(curve) curve[match(grid, cv$time.grid)]),
    tolerance = 1e-12
  )
})
