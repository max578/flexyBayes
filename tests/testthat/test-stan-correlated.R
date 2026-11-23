# The correlated covariance modules of the native Stan route
# (R/stan_correlated.R): us(f):g with its corgh(f):g and full-order
# chol(f):g spellings, cor(f):g, corh(f):g and the AR1 forms on the random
# side. Each is held to the point-value gate (the program's log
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
  corgh = list(
    random = ~ corgh(env):gen,
    module = "us",
    plant = c("return diag_pre_multiply(sd, L);", "return L;")
  ),
  chol = list(
    random = ~ chol(env):gen,
    module = "us",
    plant = c(
      "fb_lkj_corr_cholesky_lpdf(Lcorr_1 | 1)",
      "fb_lkj_corr_cholesky_lpdf(Lcorr_1 | 2)"
    )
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

test_that("each form lowers to its module, chol(f, w - 1) to the us module", {
  d <- cc_data()
  for (form in cc_forms) {
    ir <- cc_ir(form$random, d)
    expect_identical(.fb_stan_lowering_plan(ir)$terms, form$module)
  }
  # k below w - 1 is the banded module's (test-stan-chol-banded.R), and
  # k = w - 1 is the full order.
  ir <- cc_ir(~ us(env):gen, d)
  ir$random_terms[[1L]]$param <- "chol"
  ir$random_terms[[1L]]$rank <- 2L
  expect_identical(.fb_stan_lowering_plan(ir)$terms, "chol_banded")
  ir$random_terms[[1L]]$rank <- 3L
  expect_identical(.fb_stan_lowering_plan(ir)$terms, "us")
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
    corgh = list(
      sd_1 = c("fb_half_normal", "1.7"),
      Lcorr_1 = c("fb_lkj_corr_cholesky", "1")
    ),
    chol = list(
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

test_that("corgh() and the full-order chol() are us() with its prior", {
  # One model with one prior: the three programs differ only in what they
  # report, so their model blocks are the same lines.
  d <- cc_data()
  model_block <- function(random) {
    program <- as.vector(.fb_emit_stan(cc_ir(random, d)))
    program[seq(which(program == "model {"), length(program))]
  }
  us <- model_block(~ us(env):gen)
  expect_identical(model_block(~ corgh(env):gen), us)
  expect_identical(model_block(~ chol(env):gen), us)
  # chol(f, k) with k the number of levels is the full order.
  expect_identical(
    as.vector(.fb_emit_stan(cc_ir(~ chol(env, 4):gen, d))),
    as.vector(.fb_emit_stan(cc_ir(~ chol(env):gen, d)))
  )
  # chol() reports its Cholesky parameters in place of the correlations.
  program <- .fb_emit_stan(cc_ir(~ chol(env):gen, d))
  expect_false(any(grepl("Omega_1", program, fixed = TRUE)))
  expect_true(any(grepl(
    "matrix[W_1, W_1] U_1 = fb_chol_unit_factor(sd_1, Lcorr_1);",
    program,
    fixed = TRUE
  )))
})

test_that("chol(f, w - 1):g is the full-order chol(f):g", {
  # With four levels, three sub-diagonal bands hold every entry below the
  # diagonal: the same program, data, prior slots and reported names as
  # chol(env):gen, the anchor of ASReml's us(env):gen.
  d <- cc_data()
  full <- cc_ir(~ chol(env):gen, d)
  band <- cc_ir(~ chol(env, 3):gen, d)
  expect_identical(band$random_terms[[1L]]$rank, 3L)
  expect_identical(.fb_stan_lowering_plan(band)$terms, "us")
  expect_identical(
    as.vector(.fb_emit_stan(band)),
    as.vector(.fb_emit_stan(full))
  )
  expect_identical(
    .fb_stan_data(band, d, .fb_to_fixed_only_formula(band)),
    .fb_stan_data(full, d, .fb_to_fixed_only_formula(full))
  )
  expect_identical(
    .fb_stan_ir_prior_slots(band),
    .fb_stan_ir_prior_slots(full)
  )
  expect_identical(
    .fb_stan_cc_draw_names(band, 1L),
    .fb_stan_cc_draw_names(full, 1L)
  )
  # The full-order priors: LKJ(1) on the correlation factor and the
  # half-normal variance prior on each standard deviation.
  prior <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "gen") ~ half_normal(1.7)
  )
  rb <- .fb_stan_prior_readback(.fb_emit_stan(
    cc_ir(~ chol(env, 3):gen, d, prior = prior)
  ))
  for (slot in list(
    c("sd_1", "fb_half_normal", "1.7"),
    c("Lcorr_1", "fb_lkj_corr_cholesky", "1")
  )) {
    hit <- rb[rb$parameter == slot[[1L]], ]
    expect_identical(nrow(hit), 1L, label = slot[[1L]])
    expect_identical(hit$distribution, slot[[2L]])
    expect_identical(hit$arguments, slot[[3L]])
  }
  # Three levels: chol(f, 2) is the full order too.
  d3 <- d[d$env != "E4", ]
  d3$env <- droplevels(d3$env)
  expect_identical(
    as.vector(.fb_emit_stan(cc_ir(~ chol(env, 2):gen, d3))),
    as.vector(.fb_emit_stan(cc_ir(~ chol(env):gen, d3)))
  )
})

test_that("us(), corgh() and chol() with no inner factor are refused by name", {
  d <- cc_data()
  for (random in list(~ us(env), ~ corgh(env), ~ chol(env, 2))) {
    written <- sub("^~", "", gsub(" ", "", deparse(random)))
    err <- tryCatch(cc_ir(random, d), error = function(e) e)
    expect_s3_class(err, "flexybayes_refusal")
    expect_identical(
      err$reason_code,
      "native_stan_us_without_inner_factor",
      label = written
    )
    expect_match(conditionMessage(err), "has no inner factor", fixed = TRUE)
    expect_identical(gsub(" ", "", err$written), written)
  }
  # A fit refuses it with the same code, before any program is compiled.
  err <- tryCatch(
    .fb_stan_prepare(
      fb_from_asreml(fixed = y ~ x, random = ~ us(env), data = d),
      d
    ),
    error = function(e) e
  )
  expect_identical(err$reason_code, "native_stan_us_without_inner_factor")
})

test_that("chol() names its Cholesky parameters apart from us()'s", {
  d <- cc_data()
  ir <- cc_ir(~ chol(env):gen, d)
  named <- .fb_stan_cc_draw_names(ir, 1L)$parameters
  # ASReml's order: by row, then column; U for a > b, D for a = b. The
  # levels are the factor's own order, E2 first.
  expect_identical(
    unname(named),
    c(
      "D_gen__envE2",
      "U_gen__envE1__envE2",
      "D_gen__envE1",
      "U_gen__envE3__envE2",
      "U_gen__envE3__envE1",
      "D_gen__envE3",
      "U_gen__envE4__envE2",
      "U_gen__envE4__envE1",
      "U_gen__envE4__envE3",
      "D_gen__envE4"
    )
  )
  expect_identical(names(named)[1:3], c("D_1[1]", "U_1[2,1]", "D_1[2]"))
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

test_that("chol() reports U and D of G = U D U' at 20 draws", {
  # The reference is written from the definition: G from the sampled SDs
  # and correlation factor, its Cholesky factor from R's chol(), and U and
  # D from that factor's columns and diagonal.
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- cc_data()
  ir <- cc_ir(~ chol(env):gen, d)
  w <- 4L
  reported_gap <- function(program) {
    fit <- .fb_stan_sample(
      .fb_stan_compile(program),
      .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
      seed = 9L,
      chains = 1L,
      iter_warmup = 100L,
      iter_sampling = 20L,
      sig_figs = 18L
    )
    dm <- posterior::as_draws_matrix(fit$draws(c(
      "sd_1",
      "Lcorr_1",
      "U_1",
      "D_1"
    )))
    gaps <- vapply(
      seq_len(nrow(dm)),
      function(r) {
        row <- unclass(dm)[r, ]
        sd <- row[sprintf("sd_1[%d]", seq_len(w))]
        Lcorr <- matrix(
          row[sprintf(
            "Lcorr_1[%d,%d]",
            rep(seq_len(w), w),
            rep(seq_len(w), each = w)
          )],
          w
        )
        G <- diag(sd) %*% Lcorr %*% t(Lcorr) %*% diag(sd)
        Lc <- t(chol(G))
        U_ref <- Lc %*% diag(1 / diag(Lc))
        D_ref <- diag(Lc)^2
        U <- matrix(
          row[sprintf(
            "U_1[%d,%d]",
            rep(seq_len(w), w),
            rep(seq_len(w), each = w)
          )],
          w
        )
        D <- row[sprintf("D_1[%d]", seq_len(w))]
        max(
          abs(U - U_ref) / pmax(abs(U_ref), 1),
          abs(D - D_ref) / abs(D_ref),
          abs(U %*% diag(D) %*% t(U) - G) / max(abs(G))
        )
      },
      numeric(1)
    )
    expect_length(gaps, 20L)
    max(gaps)
  }
  program <- .fb_emit_stan(ir)
  gate <- reported_gap(program)
  expect_lt(gate, 1e-8)

  # Planted: D reported as the factor's diagonal, an SD, not its square.
  planted <- sub(
    "return square(sd .* diagonal(L));",
    "return sd .* diagonal(L);",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  defect <- reported_gap(planted)
  message(sprintf(
    "chol U and D: gate %.3g, planted defect %.3g",
    gate,
    defect
  ))
  expect_gt(defect, 1e-8)
})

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

test_that("each module samples, and its fit surface names its draws", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- cc_data()
  for (name in c(
    "us",
    "corgh",
    "chol",
    "cor",
    "corh",
    "ar1_by",
    "ar1_ar1",
    "ar1"
  )) {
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

    # A full fit is no longer refused: the module names its draws, which
    # test-stan-fit-names.R checks on full fits.
    expect_null(.fb_stan_fit_surface_check(ir), label = name)
  }
})


# SBC node --------------------------------------------------------------------

# The SBC design of the us module: 3 environments by 6 genotypes, two rows
# a cell, one covariate, the scalar prior pair.
cc_sbc_config <- function(random) {
  d <- .fb_with_seed(20261123L, {
    d <- expand.grid(
      rep = factor(1:2),
      gen = factor(sprintf("g%d", 1:6)),
      env = factor(c("E1", "E2", "E3"))
    )
    d$x <- round(stats::rnorm(nrow(d)), 3L)
    d$y <- 0
    d
  })
  ir <- .fb_stan_cov_fill(
    .fb_from_asreml_impl(
      fixed = y ~ x,
      random = random,
      data = d,
      prior_fixed_sd = 1,
      prior_vc_sd = 0.5
    ),
    d
  )
  sbc_config(ir, d)
}

test_that("the SBC LKJ sampler draws LKJ(1) correlation matrices", {
  skip_on_cran()
  # Under LKJ(eta) in dimension d each correlation is 2 B - 1 with
  # B ~ Beta(eta - 1 + d / 2, eta - 1 + d / 2).
  for (d in 3:4) {
    draws <- .fb_with_seed(d, {
      lapply(seq_len(3000L), function(s) sbc_rlkj(d, 1))
    })
    expect_true(all(vapply(
      draws,
      function(m) min(eigen(m, only.values = TRUE)$values) > 0,
      logical(1)
    )))
    for (pair in list(c(2L, 1L), c(d, d - 1L))) {
      r <- vapply(draws, function(m) m[pair[[1L]], pair[[2L]]], numeric(1))
      p <- suppressWarnings(
        stats::ks.test(
          (r + 1) / 2,
          "pbeta",
          d / 2,
          d / 2
        )$p.value
      )
      expect_gt(p, 1e-3)
    }
  }
  # Planted: a uniform correlation on (-1, 1) is not LKJ(1) in dimension 4.
  r <- .fb_with_seed(5L, stats::runif(3000L, -1, 1))
  expect_lt(
    suppressWarnings(stats::ks.test((r + 1) / 2, "pbeta", 2, 2)$p.value),
    1e-3
  )
})

test_that("the SBC us node draws from the prior slots and forms the effects", {
  for (random in list(~ corgh(env):gen, ~ chol(env):gen)) {
    config <- cc_sbc_config(random)
    expect_identical(.fb_stan_term_module_ids(config$ir), "us")
    sim <- .fb_with_seed(2L, sbc_simulate(config))
    v <- sim$values
    reported <- if (identical(config$ir$random_terms[[1L]]$param, "chol")) {
      c("U_1[2,1]", "D_1[1]")
    } else {
      "Omega_1[2,1]"
    }
    expect_identical(
      sim$rank,
      c(
        "b[1]",
        "b[2]",
        "sd_1[1]",
        "sd_1[2]",
        reported,
        "u_1[1]",
        "u_1[2]",
        "sigma"
      )
    )
    expect_true(all(sprintf("u_1[%d]", 1:18) %in% names(v)))
    # The rows reach their cell's effect, environment fastest.
    truth <- matrix(v, nrow = 1L, dimnames = list(NULL, names(v)))
    eta <- drop(sbc_eta(config, sim$nodes, truth))
    cell <- as.integer(config$design$data$env) +
      3L * (as.integer(config$design$data$gen) - 1L)
    expect_equal(
      eta,
      v[["b[1]"]] +
        v[["b[2]"]] * config$design$data$x +
        v[sprintf("u_1[%d]", cell)],
      ignore_attr = TRUE,
      tolerance = 1e-12
    )
  }
  # chol(): U[2, 1] and D[1] are those of G from the drawn SDs: D[1] is the
  # first variance.
  sim <- .fb_with_seed(3L, sbc_simulate(cc_sbc_config(~ chol(env):gen)))
  expect_equal(sim$values[["D_1[1]"]], sim$values[["sd_1[1]"]]^2)
})
