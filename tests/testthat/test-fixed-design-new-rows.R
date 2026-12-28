# The fixed-effect design of new rows (R/ecosystem_support.R) is read as the fit
# read its own: the levels and contrasts of its factors, and the basis of a call
# such as scale(x) on the fit's rows. INLA predict(), model.matrix(fit, newdata),
# predict(classify = ), predict(allow_new_levels = TRUE), the ordinal methods,
# emmeans and marginaleffects all read it. Every expected design is written out
# here, not taken from model.matrix() on a formula.

# Thirty-six rows: a factor `N` with levels 0, 60 and 120, a covariate `N0` with
# the name a column of its first level would have, a factor `f`, `x`, and `e`.
nr_data <- function() {
  .fb_with_seed(526L, {
    n <- 36L
    d <- data.frame(
      N = factor(rep(c(0, 60, 120), each = 12L)),
      N0 = round(stats::rnorm(n, 40, 12)),
      f = factor(rep(1:3, length.out = n)),
      g = factor(rep(1:9, each = 4L)),
      x = round(stats::rnorm(n, 5, 2), 2),
      e = round(stats::runif(n, 0.5, 3), 2)
    )
    d$y <- 2 +
      c(0, 1, 1.5)[d$N] +
      0.05 * d$N0 +
      c(0, 2, 3)[d$f] +
      0.4 * d$x +
      stats::rnorm(9, 0, 0.5)[d$g] +
      stats::rnorm(n, 0, 0.2)
    d
  })
}

# The columns of a factor, from the matrix `C` of its contrasts, one row a
# level.
nr_coded <- function(f, C) {
  unname(C[match(as.character(f), rownames(C)), , drop = FALSE])
}

# Contrasts that can be set on `f`, and the matrix each stands for.
nr_contrasts <- function() {
  list(
    # Its columns have the names of the default ones, f2 and f3.
    "less a third" = list(
      contr.treatment(3) - 1 / 3,
      rbind("1" = c(0, 0), "2" = c(1, 0), "3" = c(0, 1)) - 1 / 3
    ),
    sum = list(contr.sum(3), rbind("1" = c(1, 0), "2" = c(0, 1), "3" = -1)),
    helmert = list(
      contr.helmert(3),
      rbind("1" = c(-1, -1), "2" = c(1, -1), "3" = c(0, 2))
    )
  )
}

nr_inla <- function(...) {
  suppressMessages(flexybayes(..., backend = "inla", verbose = FALSE))
}

nr_skip <- function(env = parent.frame()) {
  skip_if_not_installed("INLA")
  skip_on_cran() # INLA: heavy + core-limited under --as-cran
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1",
    .local_envir = env
  )
}

test_that("new rows are coded by the fit's levels, contrasts and bases", {
  d <- nr_data()
  design <- function(rhs, names, grid, data = d) {
    unname(.fb_fixef_model_matrix(stats::terms(rhs), grid, names, data))
  }
  # A covariate named like a column of the factor's first level.
  N <- rbind("0" = c(0, 0), "60" = c(1, 0), "120" = c(0, 1))
  names <- c("(Intercept)", "N60", "N120", "N0")
  grid <- d[c(1L, 14L, 30L), ]
  expected <- cbind(1, nr_coded(grid$N, N), grid$N0)
  expect_equal(design(~ N + N0, names, grid), expected)
  expect_equal(
    design(~ N0 + N, names[c(1L, 4L, 2:3)], grid),
    expected[, c(1L, 4L, 2:3)]
  )
  # Contrasts set on the fit's factor, whatever those of the new rows are.
  for (how in nr_contrasts()) {
    own <- d
    contrasts(own$f) <- how[[1L]]
    names <- colnames(stats::model.matrix(~ f + x, own))
    grid <- d[c(2L, 6L, 7L), ]
    expected <- cbind(1, nr_coded(grid$f, how[[2L]]), grid$x)
    text <- transform(grid, f = as.character(f))
    others <- grid
    contrasts(others$f) <- contr.sum(3)
    for (rows in list(grid, text, others)) {
      expect_no_warning(X <- design(~ f + x, names, rows, own))
      expect_equal(X, expected)
    }
  }
  # An ordered factor given as text, and a logical at one row.
  d$o <- factor(d$f, ordered = TRUE)
  d$l <- d$f == 2
  C <- rbind("1" = c(-1, 1), "2" = c(0, -2), "3" = c(1, 1))
  C <- C / rep(c(sqrt(2), sqrt(6)), each = 3L)
  expect_equal(
    design(~o, c("(Intercept)", "o.L", "o.Q"), data.frame(o = c("3", "1"))),
    cbind(1, nr_coded(c("3", "1"), C))
  )
  expect_equal(
    design(~l, c("(Intercept)", "lTRUE"), data.frame(l = TRUE)),
    matrix(1, 1L, 2L)
  )
  # Calls whose basis is that of the fit's rows, at one row and at several.
  rows <- c(3L, 20L, 31L)
  scaled <- (d$x - mean(d$x)) / stats::sd(d$x)
  names <- c("(Intercept)", "scale(x)")
  expect_equal(design(~ scale(x), names, d[rows, ]), cbind(1, scaled[rows]))
  expect_equal(design(~ scale(x), names, d[3L, ]), cbind(1, scaled[[3L]]))
  basis <- stats::poly(d$x, 2)
  at <- unname(unclass(stats::predict(basis, c(4, 9))))
  expect_equal(
    design(
      ~ poly(x, 2),
      c("(Intercept)", "poly(x, 2)1", "poly(x, 2)2"),
      data.frame(x = c(4, 9))
    ),
    cbind(1, at),
    ignore_attr = TRUE
  )
  # A factor made in the formula, at rows that hold one of its levels.
  d$k <- c(2, 5, 9)[d$f]
  expect_equal(
    design(
      ~ factor(k),
      c("(Intercept)", "factor(k)5", "factor(k)9"),
      data.frame(k = c(9, 9))
    ),
    cbind(1, c(0, 0), c(1, 1))
  )
  # A row with a missing value keeps its place.
  grid <- d[1:3, ]
  grid$x[[2L]] <- NA
  X <- design(~ N + x, c("(Intercept)", "N60", "N120", "x"), grid)
  expect_equal(dim(X), c(3L, 4L))
  expect_equal(X[, 4L], c(d$x[[1L]], NA, d$x[[3L]]))
  grid$N[[3L]] <- NA
  X <- design(~N, c("(Intercept)", "N60", "N120"), grid)
  expect_equal(nrow(X), 3L)
  expect_true(all(is.na(X[3L, 2:3])))
  # A level the fit did not see has no column.
  expect_error(
    design(~f, c("(Intercept)", "f2", "f3"), data.frame(f = "4")),
    "new level"
  )
})

test_that("predict() at rows of an INLA fit gives the fit's own values", {
  nr_skip()
  d <- nr_data()
  rows <- c(1L, 13L, 25L)
  as_fitted <- function(fit, X, data) {
    new <- data[rows, ]
    expect_no_warning(p <- predict(fit, newdata = new))
    expect_equal(p, drop(unname(X[rows, ]) %*% unname(coef(fit))))
    # The mean of the linear predictor as INLA reports it.
    expect_lt(max(abs(p - fitted(fit)[rows])), 0.02)
    expect_equal(unname(model.matrix(fit, new)), unname(X[rows, ]))
  }
  # `N0` is a covariate, and the name of a column of the first level of N.
  N <- rbind("0" = c(0, 0), "60" = c(1, 0), "120" = c(0, 1))
  as_fitted(nr_inla(y ~ N + N0, data = d), cbind(1, nr_coded(d$N, N), d$N0), d)
  # Contrasts set on a factor, those with the default column names first.
  for (how in nr_contrasts()) {
    own <- d
    contrasts(own$f) <- how[[1L]]
    fit <- nr_inla(y ~ N0 + f, data = own)
    as_fitted(fit, cbind(1, d$N0, nr_coded(d$f, how[[2L]])), own)
  }
  # A basis computed from the fit's rows.
  scaled <- (d$x - mean(d$x)) / stats::sd(d$x)
  as_fitted(nr_inla(y ~ scale(x), data = d), cbind(1, scaled), d)
})

test_that("every reader of the design takes scale(x) from the fit's rows", {
  nr_skip()
  d <- nr_data()
  own <- d
  contrasts(own$f) <- contr.sum(3)
  fit <- nr_inla(y ~ f + scale(x), random = ~g, data = own)
  b <- unname(coef(fit))
  C <- nr_contrasts()$sum[[2L]]
  z <- function(x) (x - mean(d$x)) / stats::sd(d$x)
  value <- function(f, x) drop(cbind(1, nr_coded(f, C), z(x)) %*% b)

  new <- d[c(2L, 17L, 30L), ]
  new$g <- factor("new")
  got <- predict(fit, newdata = new, allow_new_levels = TRUE)
  expect_equal(got$estimate, value(new$f, new$x), tolerance = 0.02)

  if (requireNamespace("emmeans", quietly = TRUE)) {
    # The table is taken at the mean of x, where scale(x) is zero.
    expect_equal(
      predict(fit, classify = "f")$estimate,
      value(1:3, mean(d$x)),
      tolerance = 1e-8
    )
    em <- as.data.frame(emmeans::emmeans(fit, ~f, at = list(x = 8)))
    expect_equal(em$emmean, value(1:3, 8), tolerance = 1e-8)
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    grid <- data.frame(f = factor(1:3), x = 8, g = d$g[[1L]])
    p <- marginaleffects::predictions(fit, newdata = grid, vcov = FALSE)
    expect_equal(p$estimate, value(1:3, 8), tolerance = 1e-8)
  }

  d$score <- cut(d$y, stats::quantile(d$y, c(0, 0.4, 0.7, 1)), FALSE, TRUE)
  d$score <- factor(d$score, ordered = TRUE)
  ord <- nr_inla(score ~ scale(x), data = d, family = "cumulative")
  X <- .fb_ordinal_design(ord, d[c(4L, 9L), ], names(coef(ord)))
  expect_equal(unname(X[, "scale(x)"]), z(d$x[c(4L, 9L)]))
  new <- d[c(4L, 9L, 12L), ]
  gone <- new
  gone$x[[2L]] <- NA
  p <- predict(ord, newdata = gone, seed = 1L)
  expect_identical(unname(is.na(p[, 1L])), c(FALSE, TRUE, FALSE))
  expect_equal(p[-2L, ], predict(ord, newdata = new, seed = 1L)[-2L, ])
})

test_that("predict() returns a value for every new row, missing ones as NA", {
  nr_skip()
  d <- nr_data()
  d$yo <- d$y + log(d$e)
  new <- d[c(2L, 9L, 17L, 26L, 33L), ]
  gone <- new
  gone$x[[2L]] <- NA
  for (fixed in list(y ~ f + x, yo ~ f + x + offset(log(e)))) {
    fit <- nr_inla(fixed, random = ~g, data = d)
    own <- predict(fit, newdata = new[-2L, ])
    expect_no_warning(p <- predict(fit, newdata = gone))
    expect_identical(is.na(p), c(FALSE, TRUE, FALSE, FALSE, FALSE))
    expect_equal(p[-2L], own, tolerance = 1e-12)
    expect_no_warning(p <- predict(fit, newdata = gone, se.fit = TRUE))
    expect_identical(unname(is.na(p$se.fit)), is.na(p$fit))
    expect_equal(p$fit[-2L], own, tolerance = 1e-12)
  }
  p <- predict(fit, newdata = gone, allow_new_levels = TRUE)
  expect_identical(is.na(p$estimate), c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(is.na(p$upper), is.na(p$estimate))
  # A mean over rows of which one is missing is missing.
  gone$side <- c("a", "a", "b", "b", "b")
  p <- predict(fit, newdata = gone, allow_new_levels = TRUE, mean_by = ~side)
  expect_identical(is.na(p$estimate), c(TRUE, FALSE))
})

test_that("marginaleffects returns the rows it was asked for", {
  nr_skip()
  skip_if_not_installed("marginaleffects")
  d <- nr_data()
  fit <- nr_inla(y ~ N + x + f, data = d)
  # Two rows with one level of N and two of f.
  new <- d[1:2, c("N", "x", "f")]
  X <- cbind(1, 0, 0, new$x, c(0, 1), 0)
  value <- drop(X %*% unname(coef(fit)))
  p <- marginaleffects::predictions(fit, newdata = new)
  expect_equal(nrow(p), 2L)
  expect_equal(p$estimate, value, tolerance = 1e-10)
  se <- sqrt(rowSums((X %*% unname(vcov(fit))) * X))
  expect_equal(p$std.error, se, tolerance = 1e-4)
  average <- marginaleffects::avg_predictions(fit, newdata = new, vcov = FALSE)
  expect_equal(average$estimate, mean(value), tolerance = 1e-10)
  # The slope of x is its coefficient at any rows.
  slope <- marginaleffects::avg_slopes(fit, variables = "x", newdata = new)
  expect_equal(slope$estimate, unname(coef(fit)[["x"]]), tolerance = 1e-6)
  gone <- new
  gone$x[[2L]] <- NA
  p <- marginaleffects::predictions(fit, newdata = gone, vcov = FALSE)
  expect_equal(p$estimate[[1L]], value[[1L]], tolerance = 1e-10)
})
