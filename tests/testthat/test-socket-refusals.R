# The engine socket's refusals, with the toy engine of
# helper-socket-toy-engine.R. A socket engine that cannot fit the model is
# refused before it runs, and draws that miss a canonical name are refused
# by that name, never assembled into a fit.

.socket_refusal_data <- function() {
  set.seed(12)
  d <- data.frame(g = factor(rep(letters[1:4], each = 5)), x = rnorm(20))
  d$y <- 1 + d$x + rnorm(20)
  d
}

.socket_refusal <- function(expr) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  tryCatch(expr, error = function(e) e)
}

test_that("a socket engine's capability refusal stops the fit by name", {
  withr::defer(flexyBayes:::.unregister_backend("toy_refuses"))
  flexyBayes:::.register_backend(
    name = "toy_refuses",
    status = "active",
    engine = NA_character_,
    grammars = c("asreml", "brms"),
    paradigm = "gibbs",
    available_pkg = NA_character_,
    default_in_auto = FALSE,
    capability_predicate = function(fb) "toy_needs_no_covariate",
    emit = .toy_emit,
    run = function(program, data, settings) stop("the engine ran"),
    draws = .toy_draws
  )
  err <- .socket_refusal(flexybayes(
    fixed = y ~ x,
    random = ~g,
    data = .socket_refusal_data(),
    backend = "toy_refuses"
  ))
  expect_s3_class(err, "flexybayes_refusal_socket_engine_cannot_fit")
  expect_match(conditionMessage(err), "toy_needs_no_covariate", fixed = TRUE)
})

test_that("draws missing a canonical name are refused by that name", {
  skip_if_not_installed("posterior")
  withr::defer(flexyBayes:::.unregister_backend("toy_no_sigma"))
  flexyBayes:::.register_backend(
    name = "toy_no_sigma",
    status = "active",
    engine = NA_character_,
    grammars = c("asreml", "brms"),
    paradigm = "gibbs",
    available_pkg = NA_character_,
    default_in_auto = FALSE,
    emit = .toy_emit,
    run = .toy_run,
    draws = function(raw) {
      d <- .toy_draws(raw)
      posterior::rename_variables(d, residual_sd = "sigma")
    }
  )
  err <- .socket_refusal(flexybayes(
    fixed = y ~ x,
    random = ~g,
    data = .socket_refusal_data(),
    backend = "toy_no_sigma",
    n_samples = 50L,
    seed = 1L
  ))
  expect_s3_class(err, "flexybayes_refusal_socket_draws_not_canonical")
  expect_match(conditionMessage(err), "`sigma`", fixed = TRUE)
  expect_identical(err$variables, "sigma")
})

test_that("with no socket engine registered, the unknown-backend message is unchanged", {
  err <- .socket_refusal(flexybayes(
    fixed = y ~ x,
    random = ~g,
    data = .socket_refusal_data(),
    backend = "toy_gibbs"
  ))
  expect_identical(err$reason_code, "unknown_backend")
  expect_match(conditionMessage(err), '"inla", "brms" and "stan"', fixed = TRUE)
})
