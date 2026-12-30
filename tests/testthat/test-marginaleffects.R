# Integration tests for the marginaleffects support
# (get_coef / set_coef / get_vcov / get_predict / insight::get_data).
#
# predictions(), avg_slopes() and avg_comparisons() are exercised
# end-to-end on real brms- and INLA-backed fits, with numeric sanity
# against the known data-generating process. Closes the E-emmeans /
# marginaleffects coverage gap: before these, the fit class was not in
# marginaleffects' support list and no get_predict method existed.

suppressPackageStartupMessages(library(testthat))

.mfx_data <- function(seed = 5L, N = 150L) {
  set.seed(seed)
  d <- data.frame(
    f = factor(sample(letters[1:3], N, replace = TRUE)),
    x = rnorm(N)
  )
  truef <- c(a = 0, b = 0.8, c = -0.5)
  d$y <- 1 + truef[as.character(d$f)] + 0.4 * d$x + rnorm(N, 0, 0.6)
  d
}

.mfx_silence <- function() {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_uniform_inla_approx = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE,
    flexyBayes.silence_auto_inla_missing_note = TRUE,
    .local_envir = parent.frame()
  )
}


# ---------------------------------------------------------------- #
# INLA backend (deterministic, cheap)                               #
# ---------------------------------------------------------------- #

test_that("marginaleffects accessors work on an INLA fit", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("marginaleffects")
  skip_on_cran() # INLA posterior sampling: heavy + core-limited under --as-cran
  skip_on_ci()
  skip_if_not_long_tier()
  .mfx_silence()
  d <- .mfx_data()
  fit <- suppressMessages(flexybayes(
    y ~ f + x,
    data = d,
    backend = "inla",
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))

  cf <- marginaleffects::get_coef(fit)
  expect_setequal(names(cf), c("(Intercept)", "fb", "fc", "x"))
  v <- marginaleffects::get_vcov(fit)
  expect_true(is.matrix(v) && all(dim(v) == length(cf)))
  # set_coef round-trips through get_predict (delta-method contract).
  fit2 <- marginaleffects::set_coef(
    fit,
    stats::setNames(rep(0, length(cf)), names(cf))
  )
  gp <- marginaleffects::get_predict(fit2, newdata = d)
  expect_true(all(gp$estimate == 0))
})

test_that("predictions() / avg_slopes() on an INLA fit recover the DGP", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("marginaleffects")
  skip_on_cran() # INLA posterior sampling: heavy + core-limited under --as-cran
  skip_on_ci()
  skip_if_not_long_tier()
  .mfx_silence()
  d <- .mfx_data()
  fit <- suppressMessages(flexybayes(
    y ~ f + x,
    data = d,
    backend = "inla",
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))

  pr <- as.data.frame(marginaleffects::predictions(fit))
  expect_identical(nrow(pr), nrow(d))
  expect_true(all(is.finite(pr$estimate)))

  sl <- as.data.frame(marginaleffects::avg_slopes(fit))
  xs <- sl[sl$term == "x", "estimate"]
  expect_length(xs, 1L)
  expect_true(abs(xs - 0.4) < 0.2) # true x slope 0.4

  cmp <- as.data.frame(marginaleffects::avg_comparisons(fit, variables = "f"))
  est <- stats::setNames(cmp$estimate, cmp$contrast)
  expect_true(abs(est[["b - a"]] - 0.8) < 0.4)
  expect_true(abs(est[["c - a"]] - (-0.5)) < 0.4)
})


# ---------------------------------------------------------------- #
# brms backend (MCMC via Stan)                                      #
# ---------------------------------------------------------------- #

test_that("predictions() / avg_slopes() work on a brms fit", {
  skip_if_not_installed("brms")
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  skip_on_ci()
  .mfx_silence()
  d <- .mfx_data()
  fit <- suppressMessages(flexybayes(
    fixed = y ~ f + x,
    data = d,
    backend = "brms",
    n_samples = 400L,
    warmup = 400L,
    chains = 2L,
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))

  pr <- as.data.frame(marginaleffects::predictions(fit))
  expect_identical(nrow(pr), nrow(d))
  expect_true(all(is.finite(pr$estimate)))

  sl <- as.data.frame(marginaleffects::avg_slopes(fit))
  xs <- sl[sl$term == "x", "estimate"]
  expect_length(xs, 1L)
  expect_true(abs(xs - 0.4) < 0.25)
})


# ---------------------------------------------------------------- #
# Cross-engine consistency of the integration                       #
# ---------------------------------------------------------------- #

test_that("INLA and brms avg_comparisons agree on the factor effect", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("brms")
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  skip_on_ci()
  skip_if_not_long_tier()
  .mfx_silence()
  d <- .mfx_data()
  fi <- suppressMessages(flexybayes(
    y ~ f + x,
    data = d,
    backend = "inla",
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))
  fg <- suppressMessages(flexybayes(
    fixed = y ~ f + x,
    data = d,
    backend = "brms",
    n_samples = 500L,
    warmup = 500L,
    chains = 2L,
    verbose = FALSE,
    mcmc_verbose = FALSE
  ))

  ci <- as.data.frame(marginaleffects::avg_comparisons(fi, variables = "f"))
  cg <- as.data.frame(marginaleffects::avg_comparisons(fg, variables = "f"))
  ei <- stats::setNames(ci$estimate, ci$contrast)
  eg <- stats::setNames(cg$estimate, cg$contrast)
  common <- intersect(names(ei), names(eg))
  expect_true(length(common) >= 1L)
  # Two independent engines on the same data + matched fixed-effect
  # priors should agree to within MC tolerance.
  expect_true(max(abs(ei[common] - eg[common])) < 0.15)
})


# ---------------------------------------------------------------- #
# Predictions that agree with predict()                             #
# ---------------------------------------------------------------- #

test_that("marginaleffects predictions include the offset", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  .mfx_silence()
  d <- .mfx_data()
  d$z <- seq(1, 5, length.out = nrow(d))
  d$y <- d$y + d$z
  fit <- suppressMessages(flexybayes(
    y ~ f + offset(z),
    data = d,
    backend = "inla",
    verbose = FALSE
  ))
  # With one factor and flat effects each group's mean is its data's.
  mfx <- marginaleffects::avg_predictions(fit, by = "f")
  expect_equal(
    mfx$estimate,
    as.numeric(tapply(d$y, d$f, mean)),
    tolerance = 1e-3
  )
  expect_equal(.fb_get_predict(fit)$estimate, as.numeric(predict(fit)))
  expect_error(
    .fb_get_predict(fit, newdata = d["f"]),
    class = "flexybayes_refusal_newdata_offset_missing"
  )
})

test_that("marginaleffects refuses a row the fit does not estimate", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("marginaleffects")
  skip_on_cran()
  .mfx_silence()
  d <- expand.grid(a = factor(1:3), b = factor(1:3), r = 1:6)
  d <- d[!(d$a == 3 & d$b == 3), ]
  d$y <- as.numeric(d$a) + as.numeric(d$b) + rep(c(-0.2, 0.1, 0.1), 16L)
  fit <- suppressWarnings(suppressMessages(flexybayes(
    y ~ a * b,
    data = d,
    backend = "inla",
    fixed_alias = "drop",
    verbose = FALSE
  )))
  grid <- expand.grid(a = factor(1:3), b = factor(1:3))
  refused <- "flexybayes_refusal_fixed_effects_aliased"
  expect_error(.fb_get_predict(fit, newdata = grid), class = refused)
  expect_error(
    marginaleffects::avg_predictions(fit, newdata = "balanced", by = "a"),
    "do not estimate"
  )
  # Only the second set of rows of these comparisons holds the empty cell.
  b3 <- grid[7L, ]
  # marginaleffects 1.0.0 puts the refusal inside an error of its own.
  expect_error(marginaleffects::avg_slopes(fit), "do not estimate")
  expect_error(
    marginaleffects::comparisons(fit, variables = "a", newdata = b3),
    "do not estimate"
  )
  # What the data estimate is the cell means' own arithmetic. The first call
  # makes marginaleffects add the empty cell to the rows, and take it out.
  cell <- tapply(d$y, d[c("a", "b")], mean)
  one <- marginaleffects::predictions(fit, newdata = b3)
  expect_equal(one$estimate, cell[["1", "3"]], tolerance = 1e-3)
  by_a <- marginaleffects::avg_predictions(fit, by = "a")
  expect_equal(
    by_a$estimate,
    as.numeric(tapply(d$y, d$a, mean)),
    tolerance = 1e-3
  )
  at_b1 <- marginaleffects::comparisons(
    fit,
    variables = "a",
    newdata = grid[1L, ]
  )
  expect_equal(
    at_b1$estimate,
    unname(cell[c("2", "3"), "1"] - cell[["1", "1"]]),
    tolerance = 1e-3
  )
})

test_that("marginaleffects refuses a mean that is not the mean of y", {
  for (family in c("lognormal", "hurdle_gamma")) {
    fit <- structure(
      list(glm = list(family = list(family = family, link = "identity"))),
      class = c("flexybayes_brms", "flexybayes", "list")
    )
    expect_error(
      .fb_get_predict(fit),
      family,
      class = "flexybayes_refusal_marginaleffects_link_not_supported"
    )
  }
})

test_that("a prediction that would leave out spl(x) is refused", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  .mfx_silence()
  d <- data.frame(
    f = factor(rep(rep(c("a", "b"), each = 20L), 2L)),
    g = factor(rep(1:8, each = 10L)),
    x = rep(seq(-2, 2, length.out = 20L), 4L)
  )
  # A pattern that repeats with x would leave no residual, and INLA's answer
  # then differs between runs.
  set.seed(1)
  d$y <- 3 + sin(2 * d$x) + (d$f == "b") + stats::rnorm(80L, sd = 0.1)
  fit <- suppressMessages(flexybayes(
    y ~ f,
    random = ~ g + spl(x),
    data = d,
    backend = "inla",
    verbose = FALSE
  ))
  refused <- "flexybayes_refusal_spline_prediction_not_supported"
  expect_error(predict(fit), class = refused)
  expect_error(predict(fit, newdata = d[1:2, ]), class = refused)
  expect_error(predict(fit, classify = "f"), class = refused)
  expect_error(predict(fit, classify = "f:g"), class = refused)
  expect_error(emmeans::emmeans(fit, ~f), class = refused)
  expect_error(.fb_get_predict(fit), class = refused)
  # What the message offers instead.
  expect_lt(max(abs(fitted(fit) - d$y)), 0.3)
  expect_equal(unname(coef(fit)[["fb"]]), 1, tolerance = 0.1)
})
