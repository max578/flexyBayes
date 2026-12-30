# The native Stan runner (R/stan_runner.R): the toolchain's refusals with
# cmdstanr, CmdStan or a recent enough CmdStan simulated away, the chain
# limit under R CMD check, the cache's version folders, the user's
# random-number stream, and, where CmdStan (>= 2.40) is set in cmdstanr, a
# compile that reuses its cached executable.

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

# Windows writes one path with either slash.
slashes <- function(path) gsub("\\", "/", path, fixed = TRUE)

test_that("a new program is built in a private folder, then moved into the cache", {
  skip_if_not_installed("cmdstanr")
  root <- withr::local_tempdir()
  withr::local_options(flexyBayes.stan_cache_dir = root)
  testthat::local_mocked_bindings(.fb_stan_toolchain = function(...) "2.40.0")
  build_dirs <- character()
  testthat::local_mocked_bindings(
    cmdstan_model = function(
      stan_file,
      dir = NULL,
      exe_file = NULL,
      compile = TRUE,
      ...
    ) {
      if (compile) {
        build_dirs <<- c(build_dirs, dir)
        exe_file <- file.path(dir, sub("\\.stan$", "", basename(stan_file)))
        writeLines("built", exe_file)
      }
      list(exe_file = function() exe_file)
    },
    .package = "cmdstanr"
  )
  cache <- .fb_stan_cache_dir("2.40.0")

  model <- .fb_stan_compile(ri_program)
  # Two sessions building one program at once each write their own folder,
  # so neither writes the cached file itself.
  expect_length(build_dirs, 1L)
  expect_identical(slashes(dirname(build_dirs)), slashes(cache))
  expect_match(basename(build_dirs), "^build_")
  expect_identical(slashes(dirname(model$exe_file())), slashes(cache))
  expect_identical(readLines(model$exe_file()), "built")
  expect_false(dir.exists(build_dirs))
  expect_identical(list.files(cache), basename(model$exe_file()))

  # A second compile reuses the cached executable and builds nothing.
  .fb_stan_compile(ri_program)
  expect_length(build_dirs, 1L)
})

test_that("a cmdstanr without `compile` reuses the executable from the cache", {
  skip_if_not_installed("cmdstanr")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  testthat::local_mocked_bindings(.fb_stan_toolchain = function(...) "2.40.0")
  # cmdstanr 1.0.0: no `compile`, never both files, and a build record beside
  # the executable, without which it builds again.
  builds <- character()
  testthat::local_mocked_bindings(
    cmdstan_model = function(
      stan_file = NULL,
      exe_file = NULL,
      quiet = TRUE,
      dir = NULL
    ) {
      stopifnot(is.null(stan_file) != is.null(exe_file))
      name <- sub("\\.stan$", "", basename(stan_file))
      exe <- file.path(
        dir,
        paste0(name, if (.Platform$OS.type == "windows") ".exe" else "")
      )
      record <- file.path(dir, paste0(".", name, ".cmdstanr.json"))
      if (!file.exists(exe) || !file.exists(record)) {
        builds <<- c(builds, dir)
        writeLines("built", exe)
        writeLines("{}", record)
      }
      list(exe_file = function() exe)
    },
    .package = "cmdstanr"
  )
  cache <- .fb_stan_cache_dir("2.40.0")

  first <- .fb_stan_compile(ri_program)
  second <- .fb_stan_compile(ri_program)
  expect_length(builds, 1L)
  expect_match(basename(builds), "^build_")
  expect_identical(slashes(dirname(first$exe_file())), slashes(cache))
  expect_identical(second$exe_file(), first$exe_file())
  expect_length(list.files(cache, all.files = TRUE, no.. = TRUE), 2L)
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
  # mu = 2, sigma = 0.5, tau = 0.8 and z = 0 on the unconstrained scale, where
  # Stan holds a parameter bounded below by zero as its log.
  point <- c(2, log(0.5), log(0.8), 0, 0, 0)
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


# Run-time estimate (2.1i) ----------------------------------------------------

test_that("the run-time estimate prints a range scaled by rounds of chains", {
  est <- list(
    seconds_per_gradient = 4.5e-4,
    low = 4.5e-4 * 2000 * 10 * 2,
    high = 4.5e-4 * 2000 * 100 * 2,
    chains = 4L,
    iterations = 2000L,
    waves = 2
  )
  line <- .fb_stan_format_estimate(est)
  expect_match(line, "estimated sampling time: 18 s to 3 min", fixed = TRUE)
  expect_match(line, "4 chains of 2,000 iterations, in 2 rounds", fixed = TRUE)
  expect_match(line, "at 0.45 ms per gradient", fixed = TRUE)

  est$low <- 0.2
  est$chains <- 1L
  est$waves <- 1
  line <- .fb_stan_format_estimate(est)
  expect_match(line, "under 1 s to ", fixed = TRUE)
  expect_match(line, "1 chain of 2,000 iterations, in 1 round;", fixed = TRUE)
})

test_that("the probe measures a gradient and leaves the user's stream alone", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())

  model <- .fb_stan_compile(ri_program)
  set.seed(9)
  before <- .Random.seed
  est <- .fb_stan_runtime_estimate(
    model,
    ri_data,
    seed = 4L,
    chains = 4L,
    iter_warmup = 500L,
    iter_sampling = 500L
  )
  expect_identical(.Random.seed, before)
  expect_true(est$seconds_per_gradient >= 0)
  expect_identical(est$iterations, 1000L)
  expect_equal(est$high, 10 * est$low)
  expect_equal(
    est$low,
    est$seconds_per_gradient * 1000 * 10 * est$waves
  )
})


# Sampler progress ------------------------------------------------------------

test_that("progress prints a line per tenth of a chain, or only errors", {
  expect_identical(.fb_stan_refresh(FALSE, 1500L), 0L)
  expect_identical(.fb_stan_refresh(TRUE, 1500L), 150L)
  expect_identical(.fb_stan_refresh(TRUE, 5L), 1L)
})

test_that("the sampler passes the progress settings to cmdstanr", {
  seen <- NULL
  model <- list(sample = function(...) {
    seen <<- list(...)
    NULL
  })
  .fb_stan_sample(
    model,
    ri_data,
    seed = 1L,
    iter_warmup = 100L,
    iter_sampling = 100L
  )
  expect_identical(seen$refresh, 0L)
  expect_false(seen$show_messages)

  .fb_stan_sample(
    model,
    ri_data,
    seed = 1L,
    iter_warmup = 100L,
    iter_sampling = 100L,
    progress = TRUE
  )
  expect_identical(seen$refresh, 20L)
  expect_true(seen$show_messages)
})

test_that("mcmc_verbose shows the sampler's progress on backend = \"stan\"", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  d <- data.frame(g = factor(ri_data$g), y = ri_data$y)
  printed <- function(mcmc_verbose) {
    lines <- character(0)
    out <- utils::capture.output(withCallingHandlers(
      flexybayes(
        fixed = y ~ 1,
        random = ~g,
        data = d,
        backend = "stan",
        chains = 1L,
        warmup = 100L,
        n_samples = 100L,
        seed = 5L,
        verbose = FALSE,
        mcmc_verbose = mcmc_verbose
      ),
      message = function(m) {
        lines <<- c(lines, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    ))
    paste(c(out, lines), collapse = "\n")
  }
  expect_match(printed(TRUE), "Iteration:", fixed = TRUE)
  expect_no_match(printed(FALSE), "Iteration:", fixed = TRUE)
})
