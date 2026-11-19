# The native Stan route against brms on one model (long tier): the same
# Gaussian random-intercept model and the same scalar priors, so the two
# posteriors differ only by Monte Carlo error. The covariate is centred,
# because brms states its intercept prior on the centred intercept, which
# then equals the native route's intercept.

test_that("the native posterior agrees with brms within Monte Carlo error", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  set.seed(20261118)
  g <- factor(rep(sprintf("g%02d", 1:8), times = c(3, 9, 5, 7, 4, 8, 6, 6)))
  d <- data.frame(x = stats::rnorm(length(g)), g = g)
  d$x <- d$x - mean(d$x)
  d$y <- 10 +
    1.5 * d$x +
    stats::rnorm(8, sd = 1.2)[as.integer(g)] +
    stats::rnorm(nrow(d), sd = 0.8)

  fit_with <- function(backend) {
    suppressMessages(flexybayes(
      y ~ x,
      random = ~g,
      data = d,
      backend = backend,
      prior_fixed_sd = 10,
      prior_vc_sd = 1,
      chains = 4,
      warmup = 1000,
      n_samples = 2000,
      seed = 11L,
      verbose = FALSE
    ))
  }
  native <- posterior::as_draws(fit_with("stan"))
  incumbent <- posterior::as_draws(fit_with("brms"))
  pars <- c("(Intercept)", "x", "sigma", "sd_g")
  expect_true(all(pars %in% posterior::variables(native)))
  expect_true(all(pars %in% posterior::variables(incumbent)))

  s_native <- posterior::summarise_draws(
    posterior::subset_draws(native, variable = pars),
    "mean",
    "sd",
    "mcse_mean"
  )
  s_incumbent <- posterior::summarise_draws(
    posterior::subset_draws(incumbent, variable = pars),
    "mean",
    "sd",
    "mcse_mean"
  )
  z <- (s_native$mean - s_incumbent$mean) /
    sqrt(s_native$mcse_mean^2 + s_incumbent$mcse_mean^2)
  expect_true(all(abs(z) < 4), label = paste(round(z, 2), collapse = " "))
  ratio <- s_native$sd / s_incumbent$sd
  expect_true(
    all(ratio > 0.9 & ratio < 1.1),
    label = paste(round(ratio, 3), collapse = " ")
  )
})
