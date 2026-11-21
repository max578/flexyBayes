# prior_summary() and the prior column of summary() on native Stan fits.
# Every native parameter carries a prior the program states, and the
# fit's read-back is the oracle for what each one received.

.ps_fit <- function(fixed, random, data, ...) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  suppressMessages(flexybayes(
    fixed = fixed,
    random = random,
    data = data,
    backend = "stan",
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 3L,
    verbose = FALSE,
    mcmc_verbose = FALSE,
    ...
  ))
}

.ps_gxe <- function() {
  set.seed(20261120L)
  d <- expand.grid(
    gen = factor(seq_len(12L)),
    env = factor(paste0("E", seq_len(3L))),
    rep = seq_len(2L)
  )
  d$y <- stats::rnorm(nrow(d)) +
    stats::rnorm(36L)[as.integer(interaction(d$env, d$gen))]
  d
}

.ps_prior_cells <- function(fit) {
  vc <- summary(fit)$varcomp
  stats::setNames(vc$prior, vc$component)
}

test_that("prior_summary() names the flat fixed-effect prior of a default native fit", {
  skip_on_cran()
  skip_if_no_native_stan()
  d <- .ps_gxe()
  fit <- .ps_fit(y ~ env, ~gen, d)
  ps <- prior_summary(fit)
  expect_match(ps$fixed_sd_engine_default, "^flat on each coefficient")
  slots <- ps$slots
  expect_identical(slots$emitted[slots$slot_id == "stan:b"], "flat")
})

test_that("prior_summary() reads back a supplied prior_fixed_sd on a default native fit", {
  skip_on_cran()
  skip_if_no_native_stan()
  fit <- .ps_fit(y ~ env, ~gen, .ps_gxe(), prior_fixed_sd = 10)
  slots <- prior_summary(fit)$slots
  b <- slots[slots$slot_id == "stan:b", , drop = FALSE]
  expect_identical(b$emitted, "normal(0, 10)")
  expect_identical(b$readback, "normal(0, 10)")
  expect_true(b$readback_agrees)
  expect_identical(b$input_id, "scalar:prior_fixed_sd")
})

test_that("a native us() fit reports the LKJ prior its program states on each correlation", {
  skip_on_cran()
  skip_if_no_native_stan()
  d <- .ps_gxe()
  fit <- .ps_fit(y ~ env, ~ us(env):gen, d)
  ps <- prior_summary(fit)
  expect_false("cor_gen" %in% names(ps$engine_default))
  cells <- .ps_prior_cells(fit)
  cor_rows <- grep("^cor_", names(cells), value = TRUE)
  expect_length(cor_rows, 3L)
  expect_true(all(cells[cor_rows] == "lkj_corr_cholesky(1)"))
  expect_true(all(grepl("^half_normal", cells[grep("^sd_", names(cells))])))

  legacy <- .ps_fit(y ~ env, ~ us(env):gen, d, prior_vc_sd = 1)
  cells <- .ps_prior_cells(legacy)
  expect_true(all(cells[cor_rows] == "lkj_corr_cholesky(1)"))
  expect_true(all(cells[grep("^sd_", names(cells))] == "lognormal(0, 1)"))
  expect_false(any(cells == "legacy scalar bridge"))
})

test_that("a native banded chol() fit names no engine default for its correlations", {
  skip_on_cran()
  skip_if_no_native_stan()
  ps <- prior_summary(.ps_fit(y ~ env, ~ chol(env, 1):gen, .ps_gxe()))
  expect_length(ps$engine_default, 0L)
  band <- ps$slots[ps$slots$engine_slot == "lband_1", , drop = FALSE]
  expect_identical(band$emitted, "normal(0, 1)")
  expect_true(band$readback_agrees)
  printed <- paste(utils::capture.output(print(ps)), collapse = "\n")
  expect_false(grepl("LKJ", printed, fixed = TRUE))
  expect_false(grepl("brms", printed, fixed = TRUE))
})

test_that("native cor() and ar1() fits report the priors on their variance and correlations", {
  skip_on_cran()
  skip_if_no_native_stan()
  fit <- .ps_fit(y ~ env, ~ cor(env):gen, .ps_gxe())
  cells <- .ps_prior_cells(fit)
  expect_match(cells[["sd_env:gen"]], "^half_normal")
  expect_identical(cells[["cor_gen__env"]], "uniform(-0.5, 1)")

  set.seed(20261121L)
  field <- expand.grid(row = factor(seq_len(6L)), col = factor(seq_len(5L)))
  field$y <- stats::rnorm(nrow(field))
  cells <- .ps_prior_cells(.ps_fit(y ~ 1, ~ ar1(row):ar1(col), field))
  expect_identical(
    unname(cells[c("rho_row", "rho_col")]),
    rep("uniform(-1, 1)", 2L)
  )
  expect_false(any(cells == "engine default"))
})
