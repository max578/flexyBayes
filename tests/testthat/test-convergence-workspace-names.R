# =============================================================================
# The convergence record when the workspace holds an object named `rhat`,
# `ess_bulk` or `ess_tail`.
#
# posterior::summarise_draws() looks up a summary that is named as a string
# from the frame that called it, and that search reaches the global
# environment before posterior's own functions. Each of the four places that
# reads R-hat or an effective sample size must give, with such an object in
# the workspace, what it gives in a clean one. A number of that name must not
# stop the call or empty the record, and a function of that name must not
# stand in for posterior's.
# =============================================================================

# Evaluates `code` while `value` is bound to `name` in the global environment.
with_workspace_object <- function(name, value, code) {
  stopifnot(!exists(name, envir = globalenv(), inherits = FALSE))
  assign(name, value, envir = globalenv())
  withr::defer(rm(list = name, envir = globalenv()))
  force(code)
}

workspace_names <- c("rhat", "ess_bulk", "ess_tail")
workspace_values <- list(number = 1, "function" = function(x) 99)

# 200 draws of two parameters on each of four chains.
workspace_draws <- function() {
  values <- .fb_with_seed(4L, stats::rnorm(200L * 4L * 2L))
  posterior::as_draws_array(array(
    values,
    dim = c(200L, 4L, 2L),
    dimnames = list(NULL, NULL, c("mu", "sigma"))
  ))
}

# Holds `read()` under each name and each kind of value against `read()` in
# the workspace as it is, and returns the latter. A call that stops is
# compared as its condition, so each case is one expectation.
expect_same_in_any_workspace <- function(read) {
  clean <- read()
  for (name in workspace_names) {
    for (kind in names(workspace_values)) {
      got <- tryCatch(
        with_workspace_object(name, workspace_values[[kind]], read()),
        error = function(e) e
      )
      expect_identical(
        got,
        clean,
        label = paste0("the record with a ", kind, " named `", name, "`")
      )
    }
  }
  invisible(clean)
}

test_that("the record read from draws alone ignores the workspace", {
  skip_if_not_installed("posterior")
  draws <- workspace_draws()
  clean <- expect_same_in_any_workspace(function() {
    .fb_draws_convergence(draws)
  })
  expect_lt(max(clean$gelman$psrf[, "Point est."]), 1.1)
  expect_true(all(is.finite(clean$n_eff)))
  expect_true(all(is.finite(clean$n_eff_tail)))
})

test_that("the record of a native Stan fit ignores the workspace", {
  skip_if_not_installed("posterior")
  draws <- workspace_draws()
  # The two methods of the sampler's object that the record reads.
  sampler <- list(
    diagnostic_summary = function(quiet = TRUE) {
      list(
        num_divergent = rep(0L, 4L),
        num_max_treedepth = rep(0L, 4L),
        ebfmi = rep(1, 4L)
      )
    },
    metadata = function() list(max_treedepth = 10L)
  )
  clean <- expect_same_in_any_workspace(function() {
    .fb_stan_convergence(sampler, draws)
  })
  expect_lt(max(clean$gelman$psrf[, "Point est."]), 1.1)
  expect_true(all(is.finite(clean$n_eff)))
  expect_true(all(is.finite(clean$n_eff_tail)))
})

test_that("the record of a brms fit is not emptied by the workspace", {
  skip_if_not_installed("posterior")
  # A draws array stands in for the brms fit. The record reads its draws, and
  # the count of divergent transitions, which only a brms fit holds, is NA.
  draws <- workspace_draws()
  clean <- expect_same_in_any_workspace(function() {
    .brms_convergence(draws, NULL)
  })
  expect_false(is.null(clean$gelman))
  expect_lt(max(clean$gelman$psrf[, "Point est."]), 1.1)
  expect_true(all(is.finite(clean$n_eff_tail)))
})

test_that("the tail sample size of a brms fit ignores the workspace", {
  skip_if_not_installed("posterior")
  skip_if_not_installed("brms")
  fit <- list(brms = workspace_draws())
  clean <- expect_same_in_any_workspace(function() {
    .fb_conv_brms_sampler_evidence(fit)
  })
  expect_true(is.finite(clean$min_ess_tail))
})

test_that("a native Stan fit finishes with a number named `rhat`", {
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  d <- data.frame(g = factor(rep(1:5, each = 4L)))
  d$y <- .fb_with_seed(1L, stats::rnorm(20L))
  fit <- with_workspace_object(
    "rhat",
    1,
    suppressMessages(flexybayes(
      fixed = y ~ 1,
      random = ~g,
      data = d,
      backend = "stan",
      chains = 1L,
      warmup = 100L,
      n_samples = 100L,
      seed = 1L,
      verbose = FALSE
    ))
  )
  expect_s3_class(fit, "flexybayes_stan")
  point <- fit$extras$convergence$gelman$psrf[, "Point est."]
  expect_true(all(is.finite(point)))
})
