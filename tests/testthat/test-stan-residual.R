# The residual of a Gaussian model on the native Stan route
# (R/stan_residual.R): the units residual, one SD for every row, and
# dsum(~ units | f), one SD per level of f, in the gaussian family module.
# The sectioned form is held to the point-value gate (the program's log
# density against a dense R reference at 20 points within 1e-8 relative)
# and shown to fail it on a planted defect; the two programs differ only
# in the residual's own lines.

rs_data <- function() {
  set.seed(20261120)
  # Sections out of alphabetical order and of unequal size, so the
  # reference reads the factor's own level order.
  f <- factor(
    rep(c("lo", "hi", "mid"), times = c(9, 5, 8)),
    levels = c("lo", "hi", "mid")
  )
  d <- data.frame(
    f = f,
    g = factor(rep(1:5, length.out = length(f))),
    x = stats::rnorm(length(f))
  )
  d$y <- 1 +
    0.5 * d$x +
    stats::rnorm(5L, sd = 0.7)[as.integer(d$g)] +
    stats::rnorm(nrow(d), sd = c(0.3, 1.5, 0.8)[as.integer(d$f)])
  d
}

rs_ir <- function(d, residual = ~ dsum(~ units | f), prior = NULL) {
  ir <- fb_from_asreml(
    fixed = y ~ x,
    random = ~g,
    residual = residual,
    data = d
  )
  if (is.null(prior)) {
    ir$priors$fixed_sd <- 7.5
    ir$priors$vc_sd <- 0.6
  } else {
    ir$priors <- prior
  }
  ir
}

# The program's log density and the reference at n points, with the largest
# relative difference.
rs_gate <- function(program, ir, d, n = 20L) {
  model <- .fb_stan_compile(program, model_methods = TRUE)
  fit <- .fb_stan_sample(
    model,
    .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
    seed = 5L,
    chains = 1L,
    iter_warmup = 20L,
    iter_sampling = 20L
  )
  ref <- list(
    X = fb_fixed_design(.fb_to_fixed_only_formula(ir), d)$X,
    frame = d
  )
  size <- sum(unlist(lapply(.fb_stan_reference_parts(ir, ref), function(p) {
    vapply(p$layout, function(par) as.integer(par$size), integer(1))
  })))
  points <- .fb_with_seed(20261119L, {
    matrix(stats::rnorm(n * size), nrow = n)
  })
  native <- .fb_stan_log_density(fit, points, jacobian = TRUE)
  reference <- .lookup_backend("stan")$point_value(ir, points, d)
  list(
    native = native,
    reference = reference,
    max_relative = max(abs(native - reference) / abs(reference))
  )
}


# Engine-free: dsum(~ units | f) ---------------------------------------------

test_that("dsum(~ units | f) writes a sigma vector read through the level index", {
  d <- rs_data()
  program <- .fb_emit_stan(rs_ir(d))
  expect_true("  int<lower=1> n_sigma;" %in% program)
  expect_true(
    "  array[N] int<lower=1, upper=n_sigma> sigma_idx;" %in% program
  )
  expect_true("  vector<lower=0>[n_sigma] sigma;" %in% program)
  expect_true(
    "  target += normal_lpdf(y | eta, sigma[sigma_idx]);" %in% program
  )
  expect_false(any(grepl("fb_gaussian_lpdf(y", program, fixed = TRUE)))

  # The program differs from the units program in those lines only.
  units <- .fb_emit_stan(rs_ir(d, residual = ~units))
  expect_setequal(
    setdiff(program, units),
    c(
      "  int<lower=1> n_sigma;",
      "  array[N] int<lower=1, upper=n_sigma> sigma_idx;",
      "  vector<lower=0>[n_sigma] sigma;",
      "  target += normal_lpdf(y | eta, sigma[sigma_idx]);"
    )
  )
  expect_setequal(
    setdiff(units, program),
    c(
      "  real<lower=0> sigma;",
      "  target += fb_gaussian_lpdf(y | eta, sigma);"
    )
  )
})

test_that("each row reads its own level, in the factor's level order", {
  d <- rs_data()
  ir <- rs_ir(d)
  data <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  expect_identical(data$n_sigma, 3L)
  expect_identical(data$sigma_idx, as.integer(d$f))
  # at(f):units and idh(f):units read into the same residual.
  for (res in list(~ at(f):units, ~ idh(f):units)) {
    other <- rs_ir(d, residual = res)
    expect_identical(.fb_emit_stan(other), .fb_emit_stan(ir))
  }
})

test_that("the per-level SDs carry ASReml's section names and one read-back prior", {
  d <- rs_data()
  ir <- rs_ir(d)
  map <- .fb_stan_canonical_map(ir, c("(Intercept)", "x"))
  sigmas <- map[startsWith(names(map), "sigma")]
  expect_identical(names(sigmas), sprintf("sigma[%d]", 1:3))
  expect_identical(
    unname(sigmas),
    .ap_component_name(c("f_lo!R", "f_hi!R", "f_mid!R"))
  )
  slots <- .fb_stan_ir_prior_slots(ir)
  expect_identical(sum(slots$parameter == "sigma"), 1L)
  expect_identical(slots$structure[slots$parameter == "sigma"], "at_units")
  manifest <- .fb_manifest_stan(ir, .fb_emit_stan(ir))
  expect_true(manifest$readback_complete)
  readback <- .fb_stan_prior_readback(.fb_emit_stan(ir))
  expect_identical(
    readback$statement[readback$parameter == "sigma"],
    "target += lognormal_lpdf(sigma | 0, 0.6);"
  )

  # Under an fb_prior() the sigma vector takes the one sigma half-normal.
  half <- rs_ir(
    d,
    prior = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "g") ~ half_normal(1.7)
    )
  )
  readback <- .fb_stan_prior_readback(.fb_emit_stan(half))
  expect_identical(
    readback$statement[readback$parameter == "sigma"],
    "target += fb_half_normal_lpdf(sigma | 0.9);"
  )
  expect_true(.fb_manifest_stan(half, .fb_emit_stan(half))$readback_complete)
})

test_that("a sectioned residual the module does not lower is refused by name", {
  d <- rs_data()
  # A level subset leaves the other levels' variance unstated.
  err <- tryCatch(
    .fb_emit_stan(rs_ir(d, residual = ~ at(f, "lo"):units)),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")

  # A missing section value is refused, never dropped.
  ir <- rs_ir(d)
  d_na <- d
  d_na$f[[2L]] <- NA
  err <- tryCatch(
    .fb_stan_data(ir, d_na, .fb_to_fixed_only_formula(ir)),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "dsum(~ units | f)", fixed = TRUE)

  # A term whose effects are integrated out reads one residual SD.
  modules <- .fb_stan_modules()
  modules$id$marginal <- TRUE
  local_mocked_bindings(.fb_stan_modules = function() modules)
  err <- tryCatch(.fb_stan_lowering_plan(ir), error = function(e) e)
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "reads one residual SD", fixed = TRUE)
})

test_that("the reference reads each row's section SD", {
  d <- rs_data()
  ir <- rs_ir(d)
  # b (2), sigma (3), sd and 5 levels of g.
  point <- seq(-0.5, 0.5, length.out = 11L)
  ref <- .fb_stan_reference_log_density(ir, point, d, jacobian = FALSE)
  b <- point[1:2]
  sigma <- exp(point[3:5])
  sd_g <- exp(point[[6L]])
  u <- sd_g * point[7:11]
  eta <- b[[1L]] + b[[2L]] * d$x + u[as.integer(d$g)]
  by_hand <- sum(stats::dnorm(b, 0, 7.5, log = TRUE)) +
    sum(stats::dlnorm(c(sigma, sd_g), 0, 0.6, log = TRUE)) +
    sum(stats::dnorm(point[7:11], log = TRUE)) +
    sum(stats::dnorm(d$y, eta, sigma[as.integer(d$f)], log = TRUE))
  expect_equal(ref, by_hand, tolerance = 1e-12)
})


# The gate --------------------------------------------------------------------

test_that("point-value gate and planted defect: dsum(~ units | f)", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- rs_data()
  ir <- rs_ir(d)
  program <- .fb_emit_stan(ir)
  gate <- rs_gate(program, ir, d)
  expect_length(gate$native, 20L)
  expect_true(all(is.finite(gate$reference)))
  expect_lt(gate$max_relative, 1e-8)

  # Planted: each row reads the next level's SD.
  levels_read <- .fb_stan_residual_data
  rotated <- function(ir, data) {
    out <- levels_read(ir, data)
    out$sigma_idx <- out$sigma_idx %% out$n_sigma + 1L
    out
  }
  local_mocked_bindings(.fb_stan_residual_data = rotated)
  defect <- rs_gate(program, ir, d)
  message(sprintf(
    "dsum units: gate %.3g, planted defect %.3g",
    gate$max_relative,
    defect$max_relative
  ))
  expect_gt(defect$max_relative, 1e-8)
})

test_that("the dsum gate holds under an fb_prior() on the sigma vector", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- rs_data()
  ir <- rs_ir(
    d,
    prior = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "g") ~ half_normal(1.7)
    )
  )
  program <- .fb_emit_stan(ir)
  expect_lt(rs_gate(program, ir, d)$max_relative, 1e-8)
  # The vector half-normal missing its fold is off by log(2) per section.
  planted <- sub(" + rows(x) * log2()", "", program, fixed = TRUE)
  expect_false(identical(planted, as.vector(program)))
  expect_gt(rs_gate(planted, ir, d)$max_relative, 1e-8)
})


# Fit surface -----------------------------------------------------------------

test_that("a dsum fit reports one SD per section under ASReml's names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_convergence_warning = TRUE
  )
  truth <- c(sigma_E1 = 0.3, sigma_E2 = 1.5, sigma_E3 = 0.8)
  d <- withr::with_seed(20261121L, {
    d <- expand.grid(
      rep = factor(1:4),
      g = factor(sprintf("g%02d", 1:15)),
      env = factor(c("E1", "E2", "E3"))
    )
    d$y <- 5 +
      stats::rnorm(15L)[as.integer(d$g)] +
      stats::rnorm(nrow(d), sd = truth[as.integer(d$env)])
    d
  })
  started <- proc.time()[["elapsed"]]
  fit <- suppressMessages(flexybayes(
    fixed = y ~ env,
    random = ~g,
    residual = ~ dsum(~ units | env),
    data = d,
    backend = "stan",
    prior_vc_sd = 1,
    chains = 2L,
    warmup = 300L,
    n_samples = 300L,
    seed = 7L,
    verbose = FALSE
  ))
  message(sprintf("dsum fit: %.1f s", proc.time()[["elapsed"]] - started))
  rows <- c("sd_g", names(truth))
  vc <- fit$extras$variance_comps
  expect_identical(vc$component, rows)
  expect_true(all(vc$q2.5 > 0))
  expect_identical(summary(fit)$varcomp$component, rows)
  expect_identical(names(ranef(fit)), "g")
  expect_true(all(prior_summary(fit)$slots$readback_agrees))
  expect_true(fit$extras$manifest$readback_complete)
  med <- stats::setNames(attr(vc, "posterior_median"), vc$component)
  gap <- abs(log(med[names(truth)] / truth))
  expect_true(all(gap < log(1.6)), label = paste(round(gap, 2), collapse = " "))

  # Planted: each SD named after the next section.
  named <- .fb_stan_residual_names
  rotated <- function(ir) {
    out <- named(ir)
    out[] <- out[c(2:3, 1L)]
    out
  }
  local_mocked_bindings(.fb_stan_residual_names = rotated)
  draws <- posterior::as_draws_matrix(.fb_stan_canonical_draws(fit))
  med <- apply(unclass(draws[, names(truth)]), 2L, stats::median)
  expect_false(all(abs(log(med / truth)) < log(1.6)))
})


# SBC node --------------------------------------------------------------------

test_that("the SBC gaussian node draws one SD per section from the sigma slot", {
  skip_on_cran()
  d <- rs_data()
  ir <- rs_ir(d)
  config <- sbc_config(ir, d)
  sim <- .fb_with_seed(1L, sbc_simulate(config))
  sigmas <- sprintf("sigma[%d]", 1:3)
  expect_true(all(sigmas %in% names(sim$values)))
  expect_true(all(sigmas %in% sim$rank))
  expect_false("sigma" %in% names(sim$values))
  # The log likelihood reads each row's section SD.
  truth <- matrix(
    sim$values,
    nrow = 1L,
    dimnames = list(NULL, names(sim$values))
  )
  eta <- sbc_eta(config, sim$nodes, truth)
  expect_equal(
    sim$family$loglik(ir, config$design, sim$y, eta, truth),
    sum(stats::dnorm(
      sim$y,
      drop(eta),
      sim$values[sigmas][as.integer(d$f)],
      log = TRUE
    )),
    tolerance = 1e-12
  )
  # The SDs follow lognormal(0, 0.6).
  draws <- .fb_with_seed(2L, {
    vapply(
      seq_len(400L),
      function(s) sbc_simulate(config)$values[["sigma[2]"]],
      numeric(1)
    )
  })
  expect_equal(stats::sd(log(draws)), 0.6, tolerance = 0.1)
})

test_that("a prior pooled over a factor's levels is refused by name", {
  # `by =` is legal only with pooled(), which the native route does not
  # lower, so neither form can reach the sampler as one unpooled prior.
  d <- rs_data()
  cases <- list(
    sigma = fb_prior(
      sigma(by = "f") ~ pooled(scale = half_normal(0.5)),
      sd(group = "g") ~ half_normal(1.7)
    ),
    sd = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "g", by = "f") ~ pooled(scale = half_normal(0.5))
    )
  )
  for (case in names(cases)) {
    ir <- rs_ir(d, prior = cases[[case]])
    err <- tryCatch(.fb_stan_ir_prior_slots(ir), error = identity)
    expect_s3_class(err, "error")
    expect_identical(err$reason_code, "native_stan_not_lowered", label = case)
    expect_match(
      conditionMessage(err),
      "pooled prior",
      fixed = TRUE,
      label = case
    )
  }
})
