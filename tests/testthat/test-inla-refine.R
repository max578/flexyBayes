# The finer integration over the variance parameters (R/inla_refine.R).
#
# The oracle is the exact posterior of the one-way model, computed here on a
# grid from the closed-form marginal likelihood, with no use of INLA.

.rf_data <- function(seed, groups, plots, sd_group) {
  set.seed(seed)
  d <- data.frame(g = factor(rep(seq_len(groups), each = plots)))
  d$y <- 5 +
    stats::rnorm(groups, 0, sd_group)[d$g] +
    stats::rnorm(groups * plots)
  d
}

# Exact quantiles of the group standard deviation: flat mean, half-normal
# priors of scale 5 sd(y) on both standard deviations.
.rf_exact <- function(d, probs) {
  s <- stats::sd(d$y)
  z <- (d$y - mean(d$y)) / s
  k <- nlevels(d$g)
  r <- length(z) / k
  m <- tapply(z, d$g, mean)
  within <- sum((z - m[d$g])^2)
  between <- sum((m - mean(m))^2)
  lg <- seq(log(1e-4), log(8), length.out = 900)
  le <- seq(log(0.15), log(5), length.out = 300)
  a <- expand.grid(lg = lg, le = le)
  v <- exp(2 * a$lg) + exp(2 * a$le) / r
  lp <- -(k * r - k) *
    a$le -
    within / (2 * exp(2 * a$le)) -
    (k - 1) / 2 * log(v) -
    between / (2 * v) -
    (exp(2 * a$lg) + exp(2 * a$le)) / 50 +
    a$lg +
    a$le
  mass <- tapply(exp(lp - max(lp)), a$lg, sum)
  cdf <- cumsum(mass) / sum(mass)
  vapply(probs, function(p) exp(lg[which(cdf >= p)[1L]]) * s, numeric(1L))
}

.rf_fit <- function(d) {
  suppressMessages(suppressWarnings(
    flexybayes(y ~ 1, random = ~g, data = d, backend = "inla", verbose = FALSE)
  ))
}

test_that("draws and summary agree with the exact posterior on few groups", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("posterior")
  skip_on_cran()
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  for (case in list(c(4, 20, 2, 0.5), c(3, 4, 4, 0.5), c(5, 20, 2, 0.5))) {
    d <- .rf_data(case[[1L]], case[[2L]], case[[3L]], case[[4L]])
    exact <- .rf_exact(d, probs)
    f <- .rf_fit(d)
    expect_true(f$extras$inla_refine$refined)
    set.seed(1)
    x <- as.data.frame(posterior::as_draws_df(f, n_draws = 8000))$sd_g
    got <- unname(stats::quantile(x, probs))
    # Within 10%, or 0.02 of the response standard deviation near zero.
    expect_lt(
      max(abs(got - exact) / pmax(0.10 * exact, 0.02 * stats::sd(d$y))),
      1
    )
    v <- summary(f)$varcomp
    v <- v[v$component == "sd_g", ]
    expect_lt(abs(v$estimate - mean(x)), 0.05 * mean(x))
    ends <- .rf_exact(d, c(0.025, 0.975))
    expect_lt(abs(v$conf.low - ends[[1L]]), 0.05 * stats::sd(d$y))
  }
})

test_that("fixed effects keep the standard error of the draws", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("posterior")
  skip_on_cran()
  f <- .rf_fit(.rf_data(4, 20, 2, 0.5))
  set.seed(1)
  x <- as.data.frame(posterior::as_draws_df(f, n_draws = 8000))
  expect_lt(
    abs(f$inla$summary.fixed$sd[[1L]] / stats::sd(x[["(Intercept)"]]) - 1),
    0.06
  )
})

test_that("a well determined fit, the option and empirical Bayes skip it", {
  theta <- c(
    "Log precision for the Gaussian observations" = 0,
    "Log precision for g" = 0
  )
  fit <- function(spread, p = theta) {
    list(
      mode = list(theta = p),
      misc = list(
        configs = list(nconfig = 10L),
        cov.intern = diag(spread^2, length(p))
      )
    )
  }
  expect_true(.fb_inla_refine_needed(fit(0.5)))
  expect_false(.fb_inla_refine_needed(fit(0.1)))
  expect_false(.fb_inla_refine_needed(fit(0.5), list(strategy = "eb")))
  expect_false(.fb_inla_refine_needed(fit(0.5, c(theta, theta))))
  old <- options(flexyBayes.inla_refine = FALSE)
  on.exit(options(old))
  expect_false(.fb_inla_refine_needed(fit(0.5)))
})

test_that("the sampled points keep the moments of the explored posterior", {
  g <- expand.grid(a = seq(-4, 4, 0.2), b = seq(-4, 4, 0.2))
  mass <- exp(-(g$a^2 + g$b^2 - g$a * g$b) / 1.5)
  mass <- mass / sum(mass)
  pick <- .fb_inla_refine_sample(as.matrix(g), mass, 400L)
  expect_length(pick, 400L)
  for (v in c("a", "b")) {
    expect_lt(abs(mean(g[[v]][pick]) - sum(mass * g[[v]])), 0.02)
    expect_lt(
      abs(stats::sd(g[[v]][pick]) / sqrt(sum(mass * g[[v]]^2)) - 1),
      0.03
    )
  }
})

test_that("the stored weight is the share of the mass, not mass and density", {
  design <- cbind(c(0, 1, 2), c(0, 0, 0), mass = c(0.2, 0.5, 0.3))
  config <- lapply(c(3L, 1L, 2L), function(i) {
    list(theta = design[i, 1:2], log.posterior = -i)
  })
  f <- .fb_inla_refine_weights(
    list(misc = list(configs = list(config = config))),
    design
  )
  expect_equal(.fb_inla_config_weights(f$misc$configs), c(0.3, 0.2, 0.5))
  config[[1L]]$theta[[1L]] <- 9
  expect_null(.fb_inla_refine_weights(
    list(misc = list(configs = list(config = config))),
    design
  ))
})

test_that("a refinement that fails keeps the first fit and warns", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  d <- .rf_data(4, 20, 2, 0.5)
  real <- .inla_call
  local_mocked_bindings(.inla_call = function(args) {
    if (identical(args$inla.mode, "classic")) {
      stop("no exploration")
    }
    real(args)
  })
  expect_warning(
    f <- suppressMessages(flexybayes(
      y ~ 1,
      random = ~g,
      data = d,
      backend = "inla",
      verbose = FALSE
    )),
    "finer integration"
  )
  expect_false(f$extras$inla_refine$refined)
  expect_match(f$extras$inla_refine$reason, "no exploration")
  expect_lt(f$inla$misc$configs$nconfig, 60L)
})

test_that("modes that differ by optimiser noise share one grid centre", {
  fit <- function(theta, spread) {
    list(
      mode = list(theta = theta),
      misc = list(cov.intern = diag(spread^2, length(theta)))
    )
  }
  # Two fits of one model with the response in different units.
  a <- .fb_inla_refine_centre(fit(
    c(0.74568, 0.5, 5.7697),
    c(0.066, 0.34, 1.39)
  ))
  b <- .fb_inla_refine_centre(fit(
    c(0.74613, 0.5, 5.7718),
    c(0.066, 0.34, 1.42)
  ))
  expect_identical(a, b)
  # The centre stays within a fifth of a standard deviation of the mode.
  expect_true(all(abs(a - c(0.74568, 0.5, 5.7697)) < c(0.066, 0.34, 1.39) / 5))
})

test_that("a grid that ends inside the posterior is found", {
  grid <- function(upper) {
    x <- expand.grid(a = seq(-5, 5, 0.5), b = seq(-5, upper, 0.5))
    x$density <- -(x$a^2 + x$b^2) / 2
    x$mass <- exp(x$density)
    list(joint.hyper = x)
  }
  expect_true(.fb_inla_refine_reaches_tails(grid(5), 2L))
  expect_false(.fb_inla_refine_reaches_tails(grid(1.5), 2L))
})

test_that("a grid that ends too early is laid once more, larger", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  asked <- numeric(0)
  real <- .inla_call
  local_mocked_bindings(
    .inla_call = function(args) {
      if (identical(args$inla.mode, "classic")) {
        asked <<- c(asked, args$control.inla$diff.logdens)
      }
      real(args)
    },
    .fb_inla_refine_reaches_tails = function(explored, p) FALSE
  )
  expect_warning(
    f <- suppressMessages(flexybayes(
      y ~ 1,
      random = ~g,
      data = .rf_data(4, 20, 2, 0.5),
      backend = "inla",
      verbose = FALSE
    )),
    "ends inside the posterior"
  )
  expect_equal(asked, .FB_REFINE_DIFF_LOGDENS[[2L]] * c(1, 2))
  expect_false(f$extras$inla_refine$refined)
})

test_that("a near-zero component follows the units of the response", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  # 24 blocks with no block variance. Its log precision has a long flat tail,
  # where the curvature at the mode is hard to compute.
  set.seed(6)
  d <- expand.grid(env = factor(1:6), gen = factor(1:20), blk = factor(1:4))
  d$eb <- interaction(d$env, d$blk)
  d$y <- 2 + stats::rnorm(20L)[d$gen] + stats::rnorm(nrow(d))
  fit <- function(d) {
    f <- suppressMessages(suppressWarnings(flexybayes(
      y ~ env,
      random = ~ gen + eb,
      data = d,
      backend = "inla",
      verbose = FALSE
    )))
    expect_true(f$extras$inla_refine$refined)
    v <- f$extras$variance_comps
    v[v$component == "sd_eb", ]
  }
  one <- fit(d)
  d$y <- 1000 * d$y
  thousand <- fit(d)
  expect_equal(thousand$q2.5 / 1000, one$q2.5, tolerance = 0.02)
  expect_equal(thousand$q97.5 / 1000, one$q97.5, tolerance = 0.02)
  # A standard deviation with posterior density at zero has a 2.5% limit far
  # below its median.
  expect_lt(one$q2.5, 0.1 * attr(one, "posterior_median")[["sd_eb"]])
})

test_that("a kernel reaches the neighbours of its point", {
  x <- c(5, 0, 0.1, 0.2, 0.2)
  expect_equal(
    .fb_inla_refine_widths(x, spread = 1),
    c(2.4, 0.1, 0.1, 0.1, 2.4)
  )
})

test_that("a refined fit and its summary give no warning", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("agridat")
  skip_on_cran()
  # Three replicates: the log precision of their component has a long tail in
  # which the points lie far apart.
  d <- agridat::john.alpha
  for (v in c("gen", "rep", "block")) {
    d[[v]] <- factor(d[[v]])
  }
  withr::local_options(flexyBayes.silence_weak_identification_warning = TRUE)
  expect_no_warning(
    f <- flexybayes(
      fixed = yield ~ gen,
      random = ~ rep + rep:block,
      data = d,
      backend = "inla",
      verbose = FALSE,
      prior = .fb_test_john_alpha_prior(d)
    )
  )
  expect_true(f$extras$inla_refine$refined)
  expect_no_warning(summary(f))
  # One mode in each marginal, so no hole between the points.
  for (m in f$inla$internal.marginals.hyperpar) {
    expect_gt(min(m[, "y"]), 1e-8 * max(m[, "y"]))
  }
})

test_that("a density that rests on a few points is found", {
  x <- seq(-5, 5, by = .FB_REFINE_DZ[[1L]])
  grid <- function(mass) list(joint.hyper = cbind(x, log(mass), mass))
  expect_true(.fb_inla_refine_is_spread(grid(stats::dnorm(x)), 1L))
  spikes <- stats::dnorm(x)
  spikes[c(20L, 60L, 90L)] <- 50
  expect_false(.fb_inla_refine_is_spread(grid(spikes), 1L))
})

test_that("a treatment or a control with no events keeps the first fit", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  set.seed(11)
  d <- expand.grid(
    unit = 1:50,
    trt = factor(c("C", "T1", "T2", "T3")),
    block = factor(1:5)
  )
  eta <- stats::qlogis(0.1) + c(0, -0.5, -1, -1)[d$trt]
  d$y <- stats::rbinom(
    nrow(d),
    1,
    stats::plogis(eta + stats::rnorm(5, 0, 0.4)[d$block])
  )
  for (level in c("C", "T3")) {
    none <- d
    none$y[none$trt == level] <- 0L
    fit <- function() {
      suppressMessages(suppressWarnings(flexybayes(
        y ~ trt,
        random = ~block,
        data = none,
        family = "binary",
        backend = "inla",
        verbose = FALSE
      )))
    }
    f <- fit()
    withr::with_options(list(flexyBayes.inla_refine = FALSE), first <- fit())
    expect_false(f$extras$inla_refine$refined)
    # Where the finer integration stops depends on the prior on the contrast.
    # The fit has to say why, whatever the reason.
    expect_true(nzchar(f$extras$inla_refine$reason))
    expect_equal(
      summary(f)$varcomp$conf.high,
      summary(first)$varcomp$conf.high,
      tolerance = 0.05
    )
  }
})

test_that("an aggregated fit records the finer integration", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  set.seed(1)
  d <- expand.grid(
    unit = 1:3,
    trt = factor(c("C", "T1", "T2")),
    block = factor(1:5)
  )
  eta <- 1.5 + c(0, 0.3, -0.3)[d$trt] + stats::rnorm(5, 0, 0.3)[d$block]
  d$y <- stats::rpois(nrow(d), exp(eta))
  f <- suppressMessages(suppressWarnings(flexybayes(
    y ~ trt,
    random = ~block,
    data = d,
    family = "poisson",
    backend = "inla",
    verbose = FALSE
  )))
  expect_true(f$extras$inla_refine$refined)
})
