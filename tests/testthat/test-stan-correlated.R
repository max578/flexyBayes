# The correlated covariance modules of the native Stan route
# (R/stan_correlated.R): us(f):g, cor(f):g, corh(f):g and the AR1 forms on
# the random side. Each is held to the point-value gate (the program's log
# density against a dense R reference at 20 points within 1e-8 relative)
# and shown to fail it on a planted defect.

cc_data <- function() {
  set.seed(20261119)
  # Levels out of alphabetical order, and three cells dropped, so the
  # design is unbalanced and the reference reads each factor's own order.
  d <- expand.grid(
    gen = factor(paste0("g", 1:5)),
    env = factor(c("E2", "E1", "E3", "E4"), levels = c("E2", "E1", "E3", "E4"))
  )
  d$row <- factor(rep(1:5, times = 4L))
  d$col <- factor(rep(c(3, 1, 4, 2), each = 5L))
  d <- d[-c(3L, 8L, 14L), ]
  d$x <- stats::rnorm(nrow(d))
  d$y <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  d
}

cc_ir <- function(random, d, prior = NULL) {
  ir <- fb_from_asreml(fixed = y ~ x, random = random, data = d)
  if (is.null(prior)) {
    ir$priors$fixed_sd <- 7.5
    ir$priors$vc_sd <- 0.6
  } else {
    ir$priors <- prior
  }
  .fb_stan_cov_fill(ir, d)
}

# The program's log density and the reference at n points, with the largest
# relative difference.
cc_gate <- function(program, ir, d, n = 20L) {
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

# The planted defect of each form: the text replaced, and its replacement.
cc_forms <- list(
  us = list(
    random = ~ us(env):gen,
    module = "us",
    plant = c("fb_us_factor(sd_1, Lcorr_1)", "fb_us_factor(sd_1, Lcorr_1')")
  ),
  cor = list(
    random = ~ cor(env):gen,
    module = "equicor",
    plant = c(
      "real<lower=-0.33333333333333331, upper=1> rho_1;",
      "real<lower=-0.2, upper=1> rho_1;"
    )
  ),
  corh = list(
    random = ~ corh(env):gen,
    module = "equicor",
    plant = c("return -log(b - a);", "return 0;")
  ),
  ar1_by = list(
    random = ~ ar1(row):col,
    module = "ar1",
    plant = c("real s = sqrt(1 - square(rho));", "real s = 1 - square(rho);")
  ),
  ar1_ar1 = list(
    random = ~ ar1(row):ar1(col),
    module = "ar1",
    plant = c("fb_ar1_factor(rho2_1, J_1)'", "fb_ar1_factor(rho_1, J_1)'")
  ),
  ar1 = list(
    random = ~ ar1(row),
    module = "ar1",
    plant = c("pow(rho, i - 1)", "pow(rho, i)")
  )
)


# Engine-free -----------------------------------------------------------------

test_that("each form lowers to its module, and a us term with a param does not", {
  d <- cc_data()
  for (form in cc_forms) {
    ir <- cc_ir(form$random, d)
    expect_identical(.fb_stan_lowering_plan(ir)$terms, form$module)
  }
  ir <- cc_ir(~ us(env):gen, d)
  ir$random_terms[[1L]]$param <- "corgh"
  err <- tryCatch(.fb_emit_stan(ir), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_not_lowered")
  # The nugget-free residual field is not this module's.
  ir <- cc_ir(~ ar1(row):ar1(col), d)
  ir$random_terms[[1L]]$residual <- TRUE
  expect_error(.fb_emit_stan(ir), class = "flexybayes_refusal")
})

test_that("the readback lists each new slot once, with the prior as ruled", {
  d <- cc_data()
  # A prior on a group the model does not have is refused, so each form
  # gets the key its standard deviations take.
  priors <- list(
    gen = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "gen") ~ half_normal(1.7)
    ),
    spatial = fb_prior(
      sigma ~ half_normal(0.9),
      sd(group = "spatial") ~ half_normal(0.4)
    )
  )
  expected <- list(
    us = list(
      sd_1 = c("fb_half_normal", "1.7"),
      Lcorr_1 = c("fb_lkj_corr_cholesky", "1")
    ),
    cor = list(
      sd_1 = c("fb_half_normal", "1.7"),
      rho_1 = c("fb_uniform", "-0.33333333333333331, 1")
    ),
    corh = list(
      sd_1 = c("fb_half_normal", "1.7"),
      rho_1 = c("fb_uniform", "-0.33333333333333331, 1")
    ),
    ar1_by = list(
      sd_1 = c("fb_half_normal", "0.4"),
      rho_1 = c("fb_uniform", "-1, 1")
    ),
    ar1_ar1 = list(
      sd_1 = c("fb_half_normal", "0.4"),
      rho_1 = c("fb_uniform", "-1, 1"),
      rho2_1 = c("fb_uniform", "-1, 1")
    )
  )
  for (name in names(expected)) {
    key <- if (startsWith(name, "ar1")) "spatial" else "gen"
    ir <- cc_ir(cc_forms[[name]]$random, d, prior = priors[[key]])
    program <- .fb_emit_stan(ir)
    rb <- .fb_stan_prior_readback(program)
    for (p in names(expected[[name]])) {
      hit <- rb[rb$parameter == p, ]
      expect_identical(nrow(hit), 1L, label = paste(name, p))
      expect_identical(hit$distribution, expected[[name]][[p]][[1L]])
      expect_identical(hit$arguments, expected[[name]][[p]][[2L]])
    }
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = name)
  }
})

test_that("an equicorrelation's declared bound is its prior's support", {
  d <- cc_data()
  for (random in list(~ cor(env):gen, ~ corh(env):gen)) {
    program <- .fb_emit_stan(cc_ir(random, d))
    expect_true(any(grepl(
      "real<lower=-0.33333333333333331, upper=1> rho_1;",
      program,
      fixed = TRUE
    )))
    expect_identical(as.numeric("-0.33333333333333331"), -1 / 3)
  }
  # Two levels: the interval is (-1, 1).
  d2 <- d[d$env %in% c("E1", "E2"), ]
  d2$env <- droplevels(d2$env)
  program <- .fb_emit_stan(cc_ir(~ cor(env):gen, d2))
  expect_true(any(grepl(
    "fb_uniform_lpdf(rho_1 | -1, 1)",
    program,
    fixed = TRUE
  )))
})

test_that("an outer factor with one level is refused by name", {
  d <- cc_data()
  d1 <- d[d$env == "E1", ]
  d1$env <- droplevels(d1$env)
  err <- tryCatch(cc_ir(~ corh(env):gen, d1), error = function(e) e)
  expect_s3_class(err, "flexybayes_refusal")
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "corh(env):gen over one level",
    fixed = TRUE
  )
})

test_that("AR1 positions follow the factor's level order, as on INLA", {
  # Non-consecutive values are consecutive positions: rows 1, 2 and 5 are
  # positions 1, 2 and 3, so rows 2 and 5 are neighbours. Character levels
  # sort as strings: "10" comes before "2".
  d <- data.frame(
    r = c(5, 1, 2, 5, 1, 2),
    c = c("2", "2", "2", "10", "10", "10"),
    y = stats::rnorm(6L)
  )
  ir <- fb_from_asreml(fixed = y ~ 1, random = ~ ar1(r):c, data = d)
  ir <- .fb_stan_cov_fill(ir, d)
  term <- ir$random_terms[[1L]]
  expect_identical(term$stan_outer_levels, c("1", "2", "5"))
  expect_identical(term$stan_inner_levels, c("10", "2"))
  data <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  expect_identical(
    data$idx_1,
    c(3L, 1L, 2L, 3L, 1L, 2L) + c(3L, 3L, 3L, 0L, 0L, 0L)
  )
  # The same position as the INLA lowering's index, as.integer(factor(r)).
  expect_identical((data$idx_1 - 1L) %% 3L + 1L, as.integer(factor(d$r)))
})

test_that("the LKJ reference integrates as the LKJ volume says", {
  # At eta = 1 the density is 1 / volume of the correlation matrices:
  # 2 for K = 2 and pi^2 / 2 for K = 3. At the identity every diagonal
  # entry of L is 1, so the log density is -log(volume).
  expect_equal(.fb_stan_reference_lkj(diag(2), 1), -log(2), tolerance = 1e-14)
  expect_equal(
    .fb_stan_reference_lkj(diag(3), 1),
    -log(pi^2 / 2),
    tolerance = 1e-14
  )
})

test_that("the reference constrains a bounded value and a correlation factor", {
  bounded <- .fb_stan_reference_constrain(
    0.3,
    list(size = 1L, lower = -0.5, upper = 1)
  )
  expect_equal(
    bounded$value,
    -0.5 + 1.5 * stats::plogis(0.3),
    tolerance = 1e-15
  )
  L <- .fb_stan_reference_constrain(
    c(0.2, -0.4, 0.7),
    list(size = 3L, transform = "cholesky_corr", dim = 3L)
  )$value
  omega <- L %*% t(L)
  expect_equal(diag(omega), rep(1, 3L), tolerance = 1e-14)
  expect_equal(omega[2L, 1L], tanh(0.2), tolerance = 1e-14)
  expect_equal(omega[3L, 1L], tanh(-0.4), tolerance = 1e-14)
})


# The gate --------------------------------------------------------------------

for (name in names(cc_forms)) {
  local({
    form <- cc_forms[[name]]
    test_that(paste0("point-value gate and planted defect: ", name), {
      skip_on_cran()
      skip_if_no_native_stan()
      withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
      d <- cc_data()
      ir <- cc_ir(form$random, d)
      program <- .fb_emit_stan(ir)
      gate <- cc_gate(program, ir, d)
      expect_length(gate$native, 20L)
      expect_true(all(is.finite(gate$reference)))
      expect_lt(gate$max_relative, 1e-8)

      planted <- sub(form$plant[[1L]], form$plant[[2L]], program, fixed = TRUE)
      expect_false(identical(planted, as.vector(program)))
      defect <- cc_gate(planted, ir, d)
      message(sprintf(
        "%s: gate %.3g, planted defect %.3g",
        name,
        gate$max_relative,
        defect$max_relative
      ))
      expect_gt(defect$max_relative, 1e-8)
    })
  })
}

test_that("the gate holds under an fb_prior(), and catches a dropped LKJ constant", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- cc_data()
  prior <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "gen") ~ half_normal(1.7)
  )
  ir <- cc_ir(~ us(env):gen, d, prior = prior)
  program <- .fb_emit_stan(ir)
  gate <- cc_gate(program, ir, d)
  expect_lt(gate$max_relative, 1e-8)

  # The density without its normalising constant: the LKJ density at the
  # identity is exactly -log(c_K), so subtracting it leaves the kernel.
  planted <- sub(
    "return lkj_corr_cholesky_lpdf(L | eta);",
    paste0(
      "return lkj_corr_cholesky_lpdf(L | eta) - ",
      "lkj_corr_cholesky_lpdf(identity_matrix(rows(L)) | eta);"
    ),
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  defect <- cc_gate(planted, ir, d)
  message(sprintf(
    "lkj constant dropped: planted defect %.3g",
    defect$max_relative
  ))
  expect_gt(defect$max_relative, 1e-8)
})


# Smoke fits ------------------------------------------------------------------

test_that("each module samples, and a full fit waits for its fit surface", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- cc_data()
  for (name in c("us", "cor", "corh", "ar1_by", "ar1_ar1", "ar1")) {
    ir <- cc_ir(cc_forms[[name]]$random, d)
    program <- .fb_emit_stan(ir)
    started <- proc.time()[["elapsed"]]
    model <- .fb_stan_compile(program)
    fit <- .fb_stan_sample(
      model,
      .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
      seed = 11L,
      chains = 1L,
      iter_warmup = 150L,
      iter_sampling = 150L
    )
    seconds <- proc.time()[["elapsed"]] - started
    message(sprintf("smoke fit %s: %.1f s", name, seconds))
    draws <- posterior::as_draws_matrix(fit$draws(c("sd_1", "u_1")))
    expect_true(all(is.finite(unclass(draws))), label = name)
    expect_true(.fb_manifest_stan(ir, program)$readback_complete, label = name)

    # The full fit is refused by name before anything is compiled: the
    # draws of these terms have no canonical names yet.
    err <- tryCatch(
      suppressMessages(flexybayes(
        fixed = y ~ x,
        random = cc_forms[[name]]$random,
        data = d,
        backend = "stan",
        # The default augments an AR1 field's incomplete grid, which
        # refuses here because x varies.
        na_action = if (startsWith(name, "ar1")) "omit" else "augment",
        verbose = FALSE
      )),
      error = function(e) e
    )
    expect_identical(err$reason_code, "native_stan_not_lowered", label = name)
    expect_match(conditionMessage(err), "fit surface", fixed = TRUE)
  }
})
