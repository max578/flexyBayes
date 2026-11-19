# Engine socket, scenario S9 (unit 2.1j): a third engine, here a pure-R
# Gibbs sampler defined under tests/, registers through .register_backend()
# and fits y ~ x + (1 | g) from the parser to summary() with no edit to a
# core file. The test fails if the socket needs a core edit.

test_that("S9: a toy engine fits through flexybayes() with no core edit", {
  skip_if_not_installed("posterior")
  withr::defer(flexyBayes:::.unregister_backend("toy_gibbs"))
  flexyBayes:::.register_backend(
    name = "toy_gibbs",
    status = "active",
    engine = NA_character_,
    grammars = c("asreml", "brms"),
    paradigm = "gibbs",
    available_pkg = NA_character_,
    default_in_auto = FALSE,
    emit = .toy_emit,
    run = .toy_run,
    draws = .toy_draws
  )
  set.seed(11)
  d <- data.frame(g = factor(rep(letters[1:8], each = 6)), x = rnorm(48))
  d$y <- 1 + 0.5 * d$x + rnorm(8, sd = 0.7)[as.integer(d$g)] + rnorm(48, 0, 0.5)
  stream <- .Random.seed

  fit <- flexybayes(
    fixed = y ~ x,
    random = ~g,
    data = d,
    backend = "toy_gibbs",
    n_samples = 400L,
    seed = 1L
  )
  # The engine draws under the fit's seed and leaves the caller's stream.
  expect_identical(.Random.seed, stream)
  expect_s3_class(
    fit,
    c("flexybayes_socket", "flexybayes", "list"),
    exact = TRUE
  )
  expect_identical(fit$extras$engine$name, "toy_gibbs")
  expect_identical(fit$extras$backend_decision$path, "explicit_socket")
  expect_named(coef(fit), c("(Intercept)", "x"))
  draws <- posterior::as_draws(fit)
  expect_s3_class(draws, "draws_array")
  expect_true(all(
    c("sigma", "sd_g", sprintf("r_g[%s]", letters[1:8])) %in%
      posterior::variables(draws)
  ))
  expect_identical(posterior::ndraws(draws), 400L)
  expect_identical(.fb_convergence_verdict(fit)$engine, "toy_gibbs")

  s <- summary(fit)
  expect_false(is.null(s))
  out <- paste(utils::capture.output(print(s)), collapse = "\n")
  expect_match(out, "sigma")
})
