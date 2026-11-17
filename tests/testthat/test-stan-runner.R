# The native Stan runner (R/stan_runner.R): the toolchain's refusals with
# cmdstanr, CmdStan or a recent enough CmdStan simulated away, the chain
# limit under R CMD check, the cache's version folders, the user's
# random-number stream, and, where CmdStan (>= 2.40) is set in cmdstanr, a
# compile that reuses its cached executable.

skip_if_no_native_stan <- function() {
  testthat::skip_if_not_installed("cmdstanr")
  version <- cmdstanr::cmdstan_version(error_on_NA = FALSE)
  testthat::skip_if(
    is.null(version) ||
      package_version(sub("-.*$", "", version)) < package_version("2.40.0"),
    "CmdStan (>= 2.40) is not set in cmdstanr; external toolchain unavailable"
  )
}

ri_program <- c(
  "data {",
  "  int<lower=1> N;",
  "  int<lower=1> J;",
  "  array[N] int<lower=1, upper=J> g;",
  "  vector[N] y;",
  "}",
  "parameters {",
  "  real mu;",
  "  real<lower=0> sigma;",
  "  real<lower=0> tau;",
  "  vector[J] z;",
  "}",
  "model {",
  "  target += normal_lpdf(mu | 0, 10);",
  "  target += normal_lpdf(sigma | 0, 5);",
  "  target += normal_lpdf(tau | 0, 5);",
  "  target += std_normal_lpdf(z);",
  "  target += normal_lpdf(y | mu + tau * z[g], sigma);",
  "}"
)

ri_data <- list(
  N = 12L,
  J = 3L,
  g = rep(1:3, each = 4L),
  y = c(1.9, 2.4, 2.1, 1.6, 3.0, 2.8, 3.3, 2.9, 1.1, 1.4, 0.9, 1.3)
)


# Toolchain refusals ----------------------------------------------------------

test_that("the runner refuses by name when cmdstanr is not installed", {
  testthat::local_mocked_bindings(.fb_stan_cmdstanr_available = function() {
    FALSE
  })
  err <- tryCatch(.fb_stan_toolchain(), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_requires_cmdstanr")
})

test_that("the runner refuses by name when cmdstanr finds no CmdStan", {
  testthat::local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() NULL
  )
  err <- tryCatch(.fb_stan_toolchain(), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_cmdstan_not_found")
})

test_that("a CmdStan below the floor is refused, naming both versions", {
  testthat::local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() "2.38.0"
  )
  err <- tryCatch(.fb_stan_toolchain(), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_cmdstan_below_floor")
  expect_match(conditionMessage(err), "2.40.0", fixed = TRUE)
  expect_match(conditionMessage(err), "2.38.0", fixed = TRUE)

  # A module's own floor is the one compared.
  err <- tryCatch(
    .fb_stan_toolchain(stan_floor = "2.39.0"),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_cmdstan_below_floor")
})

test_that("a CmdStan at the floor, or its release candidate, is accepted", {
  testthat::local_mocked_bindings(
    .fb_stan_cmdstanr_available = function() TRUE,
    .fb_stan_cmdstan_version = function() "2.40.0-rc1"
  )
  expect_identical(.fb_stan_toolchain(), "2.40.0-rc1")
})

test_that("the three runner codes are in the registry", {
  codes <- fb_refusals()$reason_code
  expect_true(all(
    c(
      "native_stan_requires_cmdstanr",
      "native_stan_cmdstan_not_found",
      "native_stan_cmdstan_below_floor"
    ) %in%
      codes
  ))
})


# Chains, cache folders, random-number stream --------------------------------

test_that("at most two chains run at once under R CMD check", {
  withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = "TRUE"))
  expect_identical(.fb_stan_parallel_chains(4L), 2L)
  expect_identical(.fb_stan_parallel_chains(1L), 1L)
  withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = NA))
  expect_identical(.fb_stan_parallel_chains(4L), 4L)
})

test_that("a new CmdStan version's cache folder removes the older ones", {
  root <- withr::local_tempdir()
  withr::local_options(flexyBayes.stan_cache_dir = root)
  old <- .fb_stan_cache_dir("2.38.0")
  writeLines("x", file.path(old, "fb_old"))
  new <- .fb_stan_cache_dir("2.40.0")
  expect_true(dir.exists(new))
  expect_false(dir.exists(old))
  # The same version's folder is kept with its contents.
  writeLines("x", file.path(new, "fb_new"))
  expect_identical(.fb_stan_cache_dir("2.40.0"), new)
  expect_true(file.exists(file.path(new, "fb_new")))
})

test_that("a call wrapped by the runner leaves the user's stream unchanged", {
  set.seed(20261117)
  before <- .Random.seed
  value <- .fb_stan_keep_user_seed(stats::runif(3L))
  expect_length(value, 3L)
  expect_identical(.Random.seed, before)
})


# Live: CmdStan (>= 2.40) -------------------------------------------------------

test_that("a second compile of the same program reuses the cached executable", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())

  first <- .fb_stan_compile(ri_program)
  exe <- first$exe_file()
  expect_true(file.exists(exe))
  built <- file.info(exe)$mtime

  second <- .fb_stan_compile(ri_program)
  expect_identical(second$exe_file(), exe)
  expect_identical(file.info(exe)$mtime, built)

  # Sampling and the mode leave the user's stream where it was.
  set.seed(1L)
  before <- .Random.seed
  fit <- .fb_stan_sample(
    second,
    ri_data,
    seed = 11L,
    chains = 2L,
    iter_warmup = 200L,
    iter_sampling = 200L
  )
  mode <- .fb_stan_optimise(second, ri_data, seed = 11L)
  expect_identical(.Random.seed, before)

  draws <- .fb_stan_draws(fit, c("mu", "sigma", "tau"))
  expect_s3_class(draws, "draws_array")
  expect_identical(dim(draws), c(200L, 2L, 3L))
  expect_true(is.finite(mode$mle("mu")))
})

test_that("the log density is evaluated at each point of a matrix", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_long_tier()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())

  model <- .fb_stan_compile(ri_program, model_methods = TRUE)
  fit <- .fb_stan_sample(
    model,
    ri_data,
    seed = 3L,
    chains = 1L,
    iter_warmup = 100L,
    iter_sampling = 100L
  )
  fit$init_model_methods()
  point <- fit$unconstrain_variables(list(
    mu = 2,
    sigma = 0.5,
    tau = 0.8,
    z = c(0, 0, 0)
  ))
  points <- rbind(point, point + 0.1)
  lp <- .fb_stan_log_density(fit, points, jacobian = FALSE)
  expect_length(lp, 2L)

  # Every term is a normalised _lpdf, so the program's density at the
  # first point is the dense R value.
  dense <- stats::dnorm(2, 0, 10, log = TRUE) +
    stats::dnorm(0.5, 0, 5, log = TRUE) +
    stats::dnorm(0.8, 0, 5, log = TRUE) +
    sum(stats::dnorm(c(0, 0, 0), log = TRUE)) +
    sum(stats::dnorm(ri_data$y, 2, 0.5, log = TRUE))
  expect_equal(lp[[1L]], dense, tolerance = 1e-10)
  expect_identical(.fb_stan_log_density(fit, point, jacobian = FALSE), lp[1L])
})
