# Block priors in the native Stan program (0.21.0, E1 build steps 3 to 5e).
#
# ridge_reml(), group_ridge() and horseshoe() on b(c(...)) are emitted
# non-centred: b is a transformed parameter, the block's coefficient is its
# standardised coefficient times sigma / sd(x), and sd(x) and the
# horseshoe's tau0 are computed in transformed data. The point-value gate
# compares the program's log density with the dense R reference, and each
# planted defect below must fail it.

.be_data <- function() {
  set.seed(20261123L)
  data.frame(
    y = stats::rnorm(48),
    x1 = stats::rnorm(48),
    x2 = stats::rnorm(48, sd = 3),
    x3 = stats::rnorm(48, mean = 2, sd = 0.5),
    f = gl(4, 12),
    g = factor(rep(paste0("u", 1:8), 6))
  )
}

.be_ir <- function(
  prior,
  d = .be_data(),
  fixed = y ~ x1 + x2 + x3 + f,
  residual = NULL,
  random = ~g
) {
  ir <- if (is.null(residual)) {
    fb_from_asreml(fixed = fixed, random = random, data = d)
  } else {
    fb_from_asreml(
      fixed = fixed,
      random = random,
      residual = residual,
      data = d
    )
  }
  ir$priors <- prior
  .fb_stan_fa_fill(.fb_stan_cov_fill(ir, d), d)
}

.be_priors <- list(
  ridge_reml = fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2", "x3")) ~ ridge_reml(df = 4, scale = 0.7)
  ),
  group_ridge = fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x3", "f")) ~ group_ridge(df = 5, scale = 0.5)
  ),
  horseshoe = fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2", "x3")) ~ horseshoe(p0 = 1, slab_df = 6, slab_scale = 3)
  ),
  two_blocks = fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2")) ~ horseshoe(p0 = 1),
    b(c("x3", "f")) ~ group_ridge()
  )
)

.be_refusal <- function(expr) {
  tryCatch(
    {
      force(expr)
      NULL
    },
    flexybayes_refusal = function(e) e
  )
}

# The program's log density and the reference at n points, with the
# largest relative difference.
.be_gate <- function(program, ir, d, n = 20L) {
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
    vapply(p$layout, `[[`, integer(1), "size")
  })))
  points <- .fb_with_seed(20261124L, {
    matrix(stats::rnorm(n * size), nrow = n)
  })
  native <- .fb_stan_log_density(fit, points, jacobian = TRUE)
  reference <- .lookup_backend("stan")$point_value(ir, points, d)
  max(abs(native - reference) / abs(reference))
}

# A program with one line changed, checked to differ from the original.
.be_plant <- function(program, from, to) {
  planted <- sub(from, to, program, fixed = TRUE)
  expect_false(identical(planted, as.vector(program)), label = from)
  planted
}


# Engine-free: program text, data, readback --------------------------------------

test_that("each block family is emitted non-centred, and its statements read back", {
  for (family in names(.be_priors)) {
    ir <- .be_ir(.be_priors[[family]])
    program <- .fb_emit_stan(ir)
    expect_true("transformed data {" %in% program, label = family)
    expect_true("  vector[K] b;" %in% program, label = family)
    expect_true("  b[idx_fix] = b_fix;" %in% program, label = family)
    expect_true("  vector[N] eta = X * b;" %in% program, label = family)
    expect_false(
      any(grepl("^  vector\\[K\\] b;$", .fb_stan_block(program, "parameters"))),
      label = family
    )
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = family)
    expect_false(any(manifest$slots$source == "unexpected"), label = family)
  }
  hs <- .fb_emit_stan(.be_ir(.be_priors$horseshoe))
  expect_true("  real p0_1 = 1;" %in% hs)
  expect_true("  real tau0_1 = p0_1 / (K_b_1 - p0_1) / sqrt(N);" %in% hs)
  expect_true("  target += inv_gamma_lpdf(hs_slab_1 | 3, 3);" %in% hs)
  expect_true("half_student_t" %in% attr(hs, "modules"))
})

test_that("the data name each block's columns, and a factor's columns share a group", {
  d <- .be_data()
  ir <- .be_ir(.be_priors$two_blocks, d)
  sd <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  # Columns: (Intercept), x1, x2, x3, f2, f3, f4.
  expect_identical(sd$K_fix, 1L)
  expect_identical(sd$idx_fix, 1L)
  expect_identical(sd$idx_b_1, 2:3)
  expect_identical(sd$idx_b_2, 4:7)
  expect_identical(sd$G_b_2, 2L)
  expect_identical(sd$grp_b_2, c(1L, 2L, 2L, 2L))
  expect_null(sd$G_b_1)
})

test_that("the reference meets the horseshoe's two limits and the ridge's form", {
  d <- .be_data()
  X <- fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X
  ref <- list(X = matrix(X, nrow = nrow(X)), frame = d)
  sd_x <- unname(apply(X[, 2:4], 2L, stats::sd))
  z <- c(0.3, -1.2, 0.8)
  sigma <- 1.7

  # ridge_reml(): z * s * sigma / sd(x).
  ir <- .be_ir(.be_priors$ridge_reml, d)
  got <- .fb_stan_reference_fixed(
    ir,
    list(b_fix = c(0.1, 0, 0, 0), zb_1 = z, sb_1 = 0.4),
    sigma,
    ref
  )
  expect_equal(got$b[2:4], z * 0.4 * sigma / sd_x, tolerance = 1e-12)
  expect_equal(got$b[c(1L, 5:7)], c(0.1, 0, 0, 0))

  # Horseshoe, tau0 = p0 / (D - p0) / sqrt(n) = 1 / 2 / sqrt(48). With a
  # slab far wider than tau * lambda, lambda_tilde is lambda (Piironen and
  # Vehtari 2017, eq. 2.8, c -> infinity).
  ir <- .be_ir(.be_priors$horseshoe, d)
  tau <- 1 / 2 / sqrt(48) * 0.9
  lambda <- c(0.5, 2, 1.3)
  wide <- .fb_stan_reference_fixed(
    ir,
    list(
      b_fix = numeric(4),
      zb_1 = z,
      hs_local_1 = lambda,
      hs_global_1 = 0.9,
      hs_slab_1 = 1e12
    ),
    sigma,
    ref
  )
  expect_equal(wide$b[2:4], z * tau * lambda * sigma / sd_x, tolerance = 1e-9)
  # With tau * lambda far above the slab, the coefficient's scale is the
  # slab's c = slab_scale * sqrt(slab variable).
  narrow <- .fb_stan_reference_fixed(
    ir,
    list(
      b_fix = numeric(4),
      zb_1 = z,
      hs_local_1 = rep(1e9, 3L),
      hs_global_1 = 0.9,
      hs_slab_1 = 0.25
    ),
    sigma,
    ref
  )
  expect_equal(narrow$b[2:4], z * 3 * 0.5 * sigma / sd_x, tolerance = 1e-9)
})

test_that("block priors without one residual SD, a constant column, or p0 too large are refused", {
  d <- .be_data()
  err <- .be_refusal(.fb_emit_stan(.be_ir(
    fb_prior(
      sigma ~ half_normal(2),
      sd(group = "g") ~ half_normal(1),
      b(c("x1", "x2")) ~ ridge_reml()
    ),
    d,
    residual = ~ dsum(~ units | f)
  )))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "no single standard deviation")

  d$k <- 5
  ir <- .be_ir(
    fb_prior(
      sigma ~ half_normal(2),
      sd(group = "g") ~ half_normal(1),
      b(c("x1", "k")) ~ ridge_reml()
    ),
    d,
    fixed = y ~ x1 + k
  )
  err <- .be_refusal(.fb_stan_block_design(ir, d))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "constant column k", fixed = TRUE)

  ir <- .be_ir(
    fb_prior(
      sigma ~ half_normal(2),
      sd(group = "g") ~ half_normal(1),
      b(c("x1", "x2")) ~ horseshoe(p0 = 2)
    ),
    d
  )
  err <- .be_refusal(.fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)))
  expect_identical(err$reason_code, "prior_hyperparameter_out_of_domain")
  expect_match(
    conditionMessage(err),
    "below the block's number of coefficients, 2"
  )
})


# The gate ----------------------------------------------------------------------

test_that("the native log density matches the reference for each block family", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()
  for (family in names(.be_priors)) {
    ir <- .be_ir(.be_priors[[family]], d)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = family)
  }
})

test_that("the gate fails on each planted defect in a block", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()

  ir <- .be_ir(.be_priors$ridge_reml, d)
  program <- .fb_emit_stan(ir)
  # The coefficient not scaled by sigma.
  planted <- .be_plant(program, "sb_1 * sigma ./ sdx_1", "sb_1 ./ sdx_1")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # sd(x) taken as the variance.
  planted <- .be_plant(
    program,
    "sd(X[:, idx_b_1[k]])",
    "variance(X[:, idx_b_1[k]])"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)

  ir <- .be_ir(.be_priors$group_ridge, d)
  program <- .fb_emit_stan(ir)
  # Every column on the first term's scale.
  planted <- .be_plant(program, "sb_1[grp_b_1]", "sb_1[1]")
  expect_gt(.be_gate(planted, ir, d), 1e-8)

  ir <- .be_ir(.be_priors$horseshoe, d)
  program <- .fb_emit_stan(ir)
  # The slab scale not squared.
  planted <- .be_plant(program, "square(3) * hs_slab_1", "3 * hs_slab_1")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # p0 as an integer: p0 / (K - p0) is integer division, and tau0 is 0.
  planted <- .be_plant(program, "  real p0_1 = 1;", "  int p0_1 = 1;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The half-t missing its fold.
  planted <- .be_plant(program, " + rows(x) * log2()", "")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("flexybayes() fits a block prior and reports b under its own names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x1 + x2 + x3 + f,
    random = ~g,
    data = .be_data(),
    prior = .be_priors$two_blocks,
    backend = "stan",
    chains = 1,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true(all(fit$extras$model_info$fixed_names %in% variables))
  expect_false(any(grepl("^(zb|sb|hs_)", variables)))
})


# r2d2m2() on the block alone (E1 build step 4) -----------------------------------

.be_r2d2 <- function(decomposition) {
  fb_prior(
    sigma ~ half_normal(2),
    b(c("x1", "x2", "x3")) ~ r2d2m2(
      mean_R2 = 0.4,
      prec_R2 = 3,
      cons_D2 = 0.7,
      decomposition = decomposition
    )
  )
}

test_that("r2d2m2() is emitted over the block alone, and reads back", {
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), random = NULL)
    program <- .fb_emit_stan(ir)
    expect_true("    real tau2 = r2d2_R2_1 / (1 - r2d2_R2_1);" %in% program)
    expect_true(
      "    b[idx_b_1] = zb_1 .* sqrt(phi * tau2) * sigma ./ sdx_1;" %in% program
    )
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = decomposition)
    expect_false(
      any(manifest$slots$source == "unexpected"),
      label = decomposition
    )
  }
  ln <- .fb_emit_stan(.be_ir(.be_r2d2("logistic_normal"), random = NULL))
  expect_true("  vector[K_b_1 - 1] r2d2_zphi_1;" %in% ln)
  expect_true(
    "    vector[K_b_1] phi = softmax(append_row(r2d2_zphi_1, 0));" %in% ln
  )
  # sqrt(2 * trigamma(0.7)), Aguilar and Bürkner (2025), eq. 13.
  expect_true(
    "  target += normal_lpdf(r2d2_zphi_1 | 0, 2.3807768298161);" %in% ln
  )
})

test_that("r2d2m2() over a separable residual is refused for its missing sigma", {
  # A nugget-free residual moves its separable field to the random side.
  # The field can never take a share, so the refusal names the residual,
  # not a share still to come (5f, ruling D1 (a)).
  err <- .be_refusal(.fb_emit_stan(
    .be_ir(.be_r2d2("dirichlet"), random = NULL, residual = ~ ar1(f):ar1(g))
  ))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "an r2d2m2() budget with a nugget-free residual, which has no sigma",
    fixed = TRUE
  )
  expect_no_match(conditionMessage(err), "not stated yet", fixed = TRUE)
})

test_that("r2d2m2() over a term whose module states no share is refused by name", {
  # No real random module reaches this branch since 5f; a stub module
  # without budget_share keeps it under test (ruling D2 (a)).
  ir <- .be_ir(.be_r2d2("dirichlet"))
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  expect_null(.be_refusal(.fb_stan_budget_check(ir, modules)))
  stub <- modules
  stub[[1L]]$id <- "stub_no_share"
  stub[[1L]]$budget_share <- NULL
  err <- .be_refusal(.fb_stan_budget_check(ir, stub))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "the term on g (module stub_no_share), whose share of the budget is not stated yet",
    fixed = TRUE
  )
})


# r2d2m2() over id() and A:B terms (E1 build step 5a) ----------------------------
#
# Each random-term standard deviation is its share of the budget: a
# transformed parameter sigma * sqrt(phi_k * tau2 / C_k), with C = 1 for
# one standard deviation on independent levels (plan v0.2, section 2).

test_that("r2d2m2() gives an id() term's standard deviation a share after the block's", {
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition))
    program <- .fb_emit_stan(ir)
    parameters <- .fb_stan_block(program, "parameters")
    transformed <- .fb_stan_block(program, "transformed parameters")
    expect_false(any(grepl("sd_1", parameters)), label = decomposition)
    expect_true(
      "  real C_1 = 1;" %in% .fb_stan_block(program, "transformed data")
    )
    expect_true("  real<lower=0> sd_1;" %in% transformed)
    expect_true(
      any(startsWith(transformed, "    vector[K_b_1 + 1] phi = ")),
      label = decomposition
    )
    expect_true(
      "    b[idx_b_1] = zb_1 .* sqrt(phi[1:K_b_1] * tau2) * sigma ./ sdx_1;" %in%
        transformed
    )
    expect_true(
      "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in% transformed
    )
    # sd_1 is set before the term's effects read it.
    expect_lt(
      which(
        transformed == "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);"
      ),
      grep("u_1 = ", transformed, fixed = TRUE)
    )
    expect_true(
      if (decomposition == "dirichlet") {
        "  vector<lower=0>[K_b_1 + 1] r2d2_g_1;" %in% parameters
      } else {
        "  vector[K_b_1] r2d2_zphi_1;" %in% parameters
      }
    )
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = decomposition)
    expect_false(
      any(manifest$slots$source == "unexpected"),
      label = decomposition
    )
  }
  # An A:B term lowers through the id() fragments and shares the same seam.
  ab <- .fb_emit_stan(.be_ir(.be_r2d2("dirichlet"), random = ~ f:g))
  expect_false(any(grepl("sd_1", .fb_stan_block(ab, "parameters"))))
  expect_true(
    "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in%
      .fb_stan_block(ab, "transformed parameters")
  )
})

test_that("the r2d2m2() reference divides R2 / (1 - R2) among the block and the id() term", {
  # With every standardised coefficient at 1, the block's squared
  # standardised coefficients and the term's variance over sigma^2 times C
  # (= 1) sum to tau2, and each part is its share (Aguilar and Bürkner
  # 2023, eq. 10-11).
  d <- .be_data()
  ref <- list(X = fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X, frame = d)
  sd_x <- unname(apply(ref$X[, 2:4], 2L, stats::sd))
  ir <- .be_ir(.be_r2d2("dirichlet"), d)
  theta <- list(
    b_fix = rep(0, 4),
    zb_1 = rep(1, 3),
    r2d2_R2_1 = 0.3,
    r2d2_g_1 = c(0.2, 1.5, 0.4, 0.9)
  )
  phi <- theta$r2d2_g_1 / sum(theta$r2d2_g_1)
  fixed <- .fb_stan_reference_fixed(ir, theta, sigma = 1.7, ref)
  standardised <- fixed$b[2:4] * sd_x / 1.7
  term <- (fixed$shares[["1"]]$sd / 1.7)^2
  expect_equal(sum(standardised^2) + term, 0.3 / 0.7, tolerance = 1e-12)
  expect_equal(c(standardised^2, term) / (0.3 / 0.7), phi, tolerance = 1e-12)
  # The term's reference layout drops the standard deviation the budget sets.
  layout <- .fb_stan_modules()$id$reference_layout(ir, 1L, ref)
  expect_identical(names(layout), "z")
})

test_that("the native log density matches the reference for r2d2m2() over id() and A:B terms", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = decomposition)
  }
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ g + f:g)
  expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = "g + f:g")
})

test_that("the gate fails on each planted defect in the id() share", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()
  ir <- .be_ir(.be_r2d2("dirichlet"), d)
  program <- .fb_emit_stan(ir)
  # A wrong scaling constant.
  planted <- .be_plant(program, "  real C_1 = 1;", "  real C_1 = 2;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The term reading the last coefficient's share.
  planted <- .be_plant(program, "phi[K_b_1 + 1] * tau2", "phi[K_b_1] * tau2")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The standard deviation not scaled by sigma.
  planted <- .be_plant(program, "sd_1 = sigma * sqrt(", "sd_1 = sqrt(")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("the r2d2m2() reference divides R2 / (1 - R2) among the block", {
  # With every standardised coefficient at 1, the squared coefficients on
  # the standardised scale are phi * tau2, so they sum to tau2 = R2 / (1 -
  # R2), whatever the shares (Aguilar and Bürkner 2023, eq. 5).
  d <- .be_data()
  ref <- list(X = fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X, frame = d)
  sd_x <- unname(apply(ref$X[, 2:4], 2L, stats::sd))
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d, random = NULL)
    theta <- list(b_fix = rep(0, 4), zb_1 = rep(1, 3), r2d2_R2_1 = 0.3)
    if (decomposition == "dirichlet") {
      theta$r2d2_g_1 <- c(0.2, 1.5, 0.4)
      phi <- theta$r2d2_g_1 / sum(theta$r2d2_g_1)
    } else {
      theta$r2d2_zphi_1 <- c(-0.5, 1.1)
      phi <- exp(c(-0.5, 1.1, 0)) / sum(exp(c(-0.5, 1.1, 0)))
    }
    fixed <- .fb_stan_reference_fixed(ir, theta, sigma = 1.7, ref)
    standardised <- fixed$b[2:4] * sd_x / 1.7
    expect_equal(sum(standardised^2), 0.3 / 0.7, tolerance = 1e-12)
    expect_equal(standardised^2 / sum(standardised^2), phi, tolerance = 1e-12)
  }
})

test_that("the native log density matches the reference for r2d2m2()", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d, random = NULL)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = decomposition)
  }
})

test_that("the gate fails on each planted defect in r2d2m2()", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data()

  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = NULL)
  program <- .fb_emit_stan(ir)
  # R2 taken as tau2.
  planted <- .be_plant(program, "r2d2_R2_1 / (1 - r2d2_R2_1)", "r2d2_R2_1")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The gammas not normalised into shares.
  planted <- .be_plant(program, "r2d2_g_1 / sum(r2d2_g_1)", "r2d2_g_1")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The variance share taken as a standard deviation.
  planted <- .be_plant(program, "sqrt(phi * tau2)", "phi * tau2")
  expect_gt(.be_gate(planted, ir, d), 1e-8)

  ir <- .be_ir(.be_r2d2("logistic_normal"), d, random = NULL)
  program <- .fb_emit_stan(ir)
  # The reference log-ratio fixed at 1 rather than 0.
  planted <- .be_plant(
    program,
    "append_row(r2d2_zphi_1, 0)",
    "append_row(r2d2_zphi_1, 1)"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("flexybayes() fits r2d2m2() on the block and reports b under its own names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x1 + x2 + x3 + f,
    data = .be_data(),
    prior = .be_r2d2("logistic_normal"),
    backend = "stan",
    chains = 1,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true(all(fit$extras$model_info$fixed_names %in% variables))
  expect_false(any(grepl("^(zb|r2d2_)", variables)))
})

test_that("flexybayes() fits r2d2m2() over an id() term and reports its standard deviation", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x1 + x2 + x3 + f,
    random = ~g,
    data = .be_data(),
    prior = .be_r2d2("dirichlet"),
    backend = "stan",
    chains = 1,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true("sd_g" %in% variables)
  expect_false(any(grepl("^(zb|r2d2_|sd_1$)", variables)))
  sd_g <- posterior::extract_variable(posterior::as_draws(fit), "sd_g")
  expect_true(all(sd_g > 0))
})


# r2d2m2() over a diag() term (E1 build step 5b) ---------------------------------
#
# A diag(f):g term has one standard deviation per kept level of f, so it
# takes one share per level, after the shares of the terms before it. Its
# scaling constant for level e is n_e / N (plan v0.2, section 2): only the
# rows in level e carry its standard deviation. The levels of f are of
# uneven size here, so neither C = 1 nor C = 1 / W can pass the gate.

.be_data_uneven <- function() {
  d <- .be_data()
  d$f <- factor(rep(1:4, c(6, 10, 14, 18)))
  d
}

test_that("r2d2m2() gives a diag() term one share per level, after the shares before it", {
  d <- .be_data_uneven()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d, random = ~ g + diag(f):g)
    program <- .fb_emit_stan(ir)
    parameters <- .fb_stan_block(program, "parameters")
    transformed <- .fb_stan_block(program, "transformed parameters")
    expect_false(any(grepl("sd_2", parameters)), label = decomposition)
    expect_true(all(
      c(
        "  vector[W_2] C_2 = rep_vector(0, W_2);",
        "  for (m in 1:M_2) {",
        "    C_2[((idx_2[m] - 1) % W_2) + 1] += 1.0 / N;"
      ) %in%
        .fb_stan_block(program, "transformed data")
    ))
    expect_true("  vector<lower=0>[W_2] sd_2;" %in% transformed)
    expect_true(any(startsWith(
      transformed,
      "    vector[K_b_1 + W_2 + 1] phi = "
    )))
    expect_true(
      "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in% transformed
    )
    expect_true(
      "    sd_2 = sigma * sqrt(segment(phi, K_b_1 + 2, W_2) * tau2 ./ C_2);" %in%
        transformed
    )
    expect_true(
      if (decomposition == "dirichlet") {
        "  vector<lower=0>[K_b_1 + W_2 + 1] r2d2_g_1;" %in% parameters
      } else {
        "  vector[K_b_1 + W_2] r2d2_zphi_1;" %in% parameters
      }
    )
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = decomposition)
    expect_false(
      any(manifest$slots$source == "unexpected"),
      label = decomposition
    )
  }
  # A diag() term first: its shares start straight after the block's.
  first <- .fb_stan_block(
    .fb_emit_stan(.be_ir(.be_r2d2("dirichlet"), d, random = ~ diag(f):g + g)),
    "transformed parameters"
  )
  expect_true(
    "    sd_1 = sigma * sqrt(segment(phi, K_b_1 + 1, W_1) * tau2 ./ C_1);" %in%
      first
  )
  expect_true(
    "    sd_2 = sigma * sqrt(phi[K_b_1 + W_1 + 1] * tau2 / C_2);" %in% first
  )
})

test_that("the r2d2m2() reference divides R2 / (1 - R2) among the block and a diag() term", {
  # With every standardised coefficient at 1, the block's squared
  # standardised coefficients and the term's per-level variances over
  # sigma^2, each times its C = n_e / N, sum to tau2, and each part is its
  # share (Aguilar and Bürkner 2023, eq. 10-11).
  d <- .be_data_uneven()
  ref <- list(X = fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X, frame = d)
  sd_x <- unname(apply(ref$X[, 2:4], 2L, stats::sd))
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ diag(f):g)
  theta <- list(
    b_fix = rep(0, 4),
    zb_1 = rep(1, 3),
    r2d2_R2_1 = 0.3,
    r2d2_g_1 = c(0.2, 1.5, 0.4, 0.9, 0.3, 1.1, 0.6)
  )
  phi <- theta$r2d2_g_1 / sum(theta$r2d2_g_1)
  fixed <- .fb_stan_reference_fixed(ir, theta, sigma = 1.7, ref)
  n_e <- as.vector(table(d$f))
  expect_identical(n_e, c(6L, 10L, 14L, 18L))
  standardised <- fixed$b[2:4] * sd_x / 1.7
  term <- (fixed$shares[["1"]]$sd / 1.7)^2 * n_e / 48
  expect_length(fixed$shares[["1"]]$sd, 4L)
  expect_equal(sum(standardised^2) + sum(term), 0.3 / 0.7, tolerance = 1e-12)
  expect_equal(c(standardised^2, term) / (0.3 / 0.7), phi, tolerance = 1e-12)
  # The term's reference layout drops the standard deviations the budget sets.
  layout <- .fb_stan_modules()$diag$reference_layout(ir, 1L, ref)
  expect_identical(names(layout), "z")
})

test_that("a kept level of f with no rows is refused under an r2d2m2() budget", {
  d <- .be_data_uneven()
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ diag(f):g)
  err <- .be_refusal(.fb_stan_diag_data(ir, 1L, d[d$f != "2", ]))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "whose level 2 of f has no rows",
    fixed = TRUE
  )
  # Without the budget the same data are not refused here.
  ir_plain <- .be_ir(
    fb_prior(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1)),
    d,
    random = ~ diag(f):g
  )
  expect_type(.fb_stan_diag_data(ir_plain, 1L, d[d$f != "2", ]), "list")
})

test_that("the native log density matches the reference for r2d2m2() over diag() terms", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_uneven()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d, random = ~ diag(f):g)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = decomposition)
  }
  for (random in list(
    ~ g + diag(f):g,
    ~ diag(f):g + g,
    ~ at(f, c("2", "4")):g
  )) {
    ir <- .be_ir(.be_r2d2("dirichlet"), d, random = random)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = deparse(random))
  }
})

test_that("the gate fails on each planted defect in the diag() shares", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_uneven()
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ g + diag(f):g)
  program <- .fb_emit_stan(ir)
  # C = 1 for every level.
  planted <- .be_plant(program, "rep_vector(0, W_2)", "rep_vector(1, W_2)")
  planted <- .be_plant(planted, "+= 1.0 / N;", "+= 0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # C = 1 / W for every level: right on balanced levels, wrong here.
  planted <- .be_plant(
    program,
    "rep_vector(0, W_2)",
    "rep_vector(1.0 / W_2, W_2)"
  )
  planted <- .be_plant(planted, "+= 1.0 / N;", "+= 0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # C = n_e, the 1 / N dropped.
  planted <- .be_plant(program, "+= 1.0 / N;", "+= 1.0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The slice one share early, overlapping the id() term's share.
  planted <- .be_plant(
    program,
    "segment(phi, K_b_1 + 2, W_2)",
    "segment(phi, K_b_1 + 1, W_2)"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("flexybayes() fits r2d2m2() over a diag() term and reports its standard deviations", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x1 + x2 + x3 + f,
    random = ~ diag(f):g,
    data = .be_data_uneven(),
    prior = .be_r2d2("dirichlet"),
    backend = "stan",
    chains = 1,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true(all(paste0("sd_g__f", 1:4) %in% variables))
  expect_false(any(grepl("^(zb|r2d2_|sd_1\\[)", variables)))
})


# r2d2m2() over vm() and ped() terms (E1 build step 5c) --------------------------
#
# A vm(g, K) term has one standard deviation, so it takes one share. Its
# scaling constant is the mean of K[g_n, g_n] over the rows (plan v0.2,
# section 2), our own extension: no source covers a known matrix in the
# budget. The levels of g are of uneven size and K's diagonal runs from 0.5
# to 3, so C = 1, the mean of diag(K) over levels, and the sum over rows
# are each wrong here.

.be_data_vm <- function() {
  d <- .be_data_uneven()
  d$g <- factor(rep(paste0("u", 1:8), c(2, 3, 4, 5, 6, 8, 9, 11)))
  d
}

.be_K <- function() {
  set.seed(5L)
  A <- matrix(stats::rnorm(64), 8)
  K <- crossprod(A) / 8 + diag(0.3, 8)
  s <- sqrt(seq(0.5, 3, length.out = 8) / diag(K))
  K <- K * outer(s, s)
  dimnames(K) <- list(paste0("u", 1:8), paste0("u", 1:8))
  K
}

.be_ir_vm <- function(prior, random, d = .be_data_vm()) {
  .fb_stan_vm_fill(.be_ir(prior, d, random = random), list(K = .be_K()))
}

test_that("the vm() scaling constant is not 1, nor the mean over levels, on this design", {
  d <- .be_data_vm()
  k <- diag(.be_K())
  on_rows <- mean(k[as.integer(d$g)])
  expect_equal(range(k), c(0.5, 3))
  expect_gt(abs(on_rows - 1), 0.1)
  expect_gt(abs(on_rows - mean(k)), 0.1)
  ir <- .be_ir_vm(.be_r2d2("dirichlet"), ~ vm(g, K))
  share <- .fb_stan_vm_budget_share(ir, 1L)
  expect_equal(share$reference_scale(d), on_rows, tolerance = 1e-14)
  expect_identical(share$parameter, "sd_1")
  expect_identical(share$count, 1L)
})

test_that("r2d2m2() gives a vm() or ped() term one share, after the shares before it", {
  for (decomposition in c("dirichlet", "logistic_normal")) {
    for (spelling in c("vm", "ped")) {
      random <- stats::as.formula(sprintf("~ g + %s(g, K)", spelling))
      ir <- .be_ir_vm(.be_r2d2(decomposition), random)
      program <- .fb_emit_stan(ir)
      parameters <- .fb_stan_block(program, "parameters")
      transformed <- .fb_stan_block(program, "transformed parameters")
      label <- paste(decomposition, spelling)
      expect_false(any(grepl("sd_2", parameters)), label = label)
      expect_true(
        "  real C_2 = mean(rows_dot_self(LK_2)[idx_2]);" %in%
          .fb_stan_block(program, "transformed data"),
        label = label
      )
      expect_true("  real<lower=0> sd_2;" %in% transformed, label = label)
      expect_true(
        "    sd_2 = sigma * sqrt(phi[K_b_1 + 2] * tau2 / C_2);" %in%
          transformed,
        label = label
      )
      expect_false(any(grepl("target \\+= .*sd_2", program)), label = label)
      manifest <- .fb_manifest_stan(ir, program)
      expect_true(manifest$readback_complete, label = label)
      expect_false(any(manifest$slots$source == "unexpected"), label = label)
    }
  }
  # A vm() term first: its share is straight after the block's.
  first <- .fb_stan_block(
    .fb_emit_stan(.be_ir_vm(.be_r2d2("dirichlet"), ~ vm(g, K) + g)),
    "transformed parameters"
  )
  expect_true(
    "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in% first
  )
  expect_true(
    "    sd_2 = sigma * sqrt(phi[K_b_1 + 2] * tau2 / C_2);" %in% first
  )
})

test_that("the r2d2m2() reference divides R2 / (1 - R2) among the block and a vm() term", {
  # With every standardised coefficient at 1, the block's squared
  # standardised coefficients and the term's variance over sigma^2 times
  # C = mean(K[g_n, g_n]) sum to tau2, and each part is its share.
  d <- .be_data_vm()
  ref <- list(X = fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X, frame = d)
  sd_x <- unname(apply(ref$X[, 2:4], 2L, stats::sd))
  ir <- .be_ir_vm(.be_r2d2("dirichlet"), ~ vm(g, K))
  theta <- list(
    b_fix = rep(0, 4),
    zb_1 = rep(1, 3),
    r2d2_R2_1 = 0.3,
    r2d2_g_1 = c(0.2, 1.5, 0.4, 0.9)
  )
  phi <- theta$r2d2_g_1 / sum(theta$r2d2_g_1)
  fixed <- .fb_stan_reference_fixed(ir, theta, sigma = 1.7, ref)
  C <- mean(diag(.be_K())[as.integer(d$g)])
  standardised <- fixed$b[2:4] * sd_x / 1.7
  term <- (fixed$shares[["1"]]$sd / 1.7)^2 * C
  expect_length(fixed$shares[["1"]]$sd, 1L)
  expect_equal(sum(standardised^2) + term, 0.3 / 0.7, tolerance = 1e-12)
  expect_equal(c(standardised^2, term) / (0.3 / 0.7), phi, tolerance = 1e-12)
  layout <- .fb_stan_modules()$vm$reference_layout(ir, 1L, ref)
  expect_identical(names(layout), "z")
})

test_that("the native log density matches the reference for r2d2m2() over vm() terms", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_vm()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir_vm(.be_r2d2(decomposition), ~ vm(g, K))
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = decomposition)
  }
  for (random in list(
    ~ g + vm(g, K),
    ~ vm(g, K) + g,
    ~ vm(g, K) + diag(f):g,
    ~ vm(g, K) + ide(g),
    ~ ped(g, K)
  )) {
    ir <- .be_ir_vm(.be_r2d2("dirichlet"), random)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = deparse(random))
  }
})

test_that("the gate fails on each planted defect in the vm() share", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_vm()
  ir <- .be_ir_vm(.be_r2d2("dirichlet"), ~ g + vm(g, K))
  program <- .fb_emit_stan(ir)
  right <- "mean(rows_dot_self(LK_2)[idx_2])"
  for (wrong in c(
    "1", # K ignored
    "mean(rows_dot_self(LK_2))", # over the levels, not the rows
    "mean(square(diagonal(LK_2))[idx_2])", # the factor's diagonal, not K's
    "sum(rows_dot_self(LK_2)[idx_2])" # the 1 / N dropped
  )) {
    planted <- .be_plant(program, right, wrong)
    expect_gt(.be_gate(planted, ir, d), 1e-8, label = wrong)
  }
})

test_that("flexybayes() fits r2d2m2() over a vm() term and reports its standard deviation", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  fit <- suppressMessages(flexybayes(
    y ~ x1 + x2 + x3 + f,
    random = ~ vm(g, K),
    data = .be_data_vm(),
    known_matrices = list(K = .be_K()),
    prior = .be_r2d2("dirichlet"),
    backend = "stan",
    chains = 1,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  expect_true(fit$extras$manifest$readback_complete)
  variables <- posterior::variables(posterior::as_draws(fit))
  expect_true("sd_vm_g" %in% variables)
  expect_false(any(grepl("^(zb|r2d2_|sd_1$)", variables)))
})


# r2d2m2() over the correlated terms (E1 build step 5d) -------------------------
#
# us(f):g, corgh(f):g, the full-order chol(f):g and corh(f):g have one
# standard deviation per level of f, so they take one share per level, with
# C_e = n_e / N: every correlation matrix here has a unit diagonal, so only
# the n_e rows in level e carry sd_e (plan v0.2, section 2). cor(f):g and the
# ar1 terms have one standard deviation and C = 1. The correlations keep
# their LKJ and uniform priors outside the budget. The levels of f are of
# uneven size (6, 10, 14, 18 rows), so n_e / N, 1 / W and 1 all differ.

.be_data_cc <- function() {
  d <- .be_data_uneven()
  d$row <- factor(rep(1:12, 4))
  d$col <- factor(rep(c("a", "b", "c", "d"), each = 12))
  d
}

test_that("r2d2m2() gives a us(), corgh(), chol() or corh() term one share per level of f", {
  d <- .be_data_cc()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    for (form in c("us", "corgh", "chol", "corh")) {
      random <- stats::as.formula(sprintf("~ g + %s(f):g", form))
      ir <- .be_ir(.be_r2d2(decomposition), d, random = random)
      program <- .fb_emit_stan(ir)
      parameters <- .fb_stan_block(program, "parameters")
      transformed <- .fb_stan_block(program, "transformed parameters")
      label <- paste(decomposition, form)
      expect_false(any(grepl("sd_2", parameters)), label = label)
      expect_true(
        all(
          c(
            "  vector[W_2] C_2 = rep_vector(0, W_2);",
            "  for (n in 1:N) {",
            "    C_2[((idx_2[n] - 1) % W_2) + 1] += 1.0 / N;"
          ) %in%
            .fb_stan_block(program, "transformed data")
        ),
        label = label
      )
      expect_true(
        "  vector<lower=0>[W_2] sd_2;" %in% transformed,
        label = label
      )
      expect_true(
        "    sd_2 = sigma * sqrt(segment(phi, K_b_1 + 2, W_2) * tau2 ./ C_2);" %in%
          transformed,
        label = label
      )
      expect_false(any(grepl("target \\+= .*\\(sd_2", program)), label = label)
      # The correlations keep their own priors, outside the budget.
      correlation <- if (form == "corh") {
        "  target += fb_uniform_lpdf(rho_2 | -0.33333333333333331, 1);"
      } else {
        "  target += fb_lkj_corr_cholesky_lpdf(Lcorr_2 | 1);"
      }
      expect_true(correlation %in% program, label = label)
      manifest <- .fb_manifest_stan(ir, program)
      expect_true(manifest$readback_complete, label = label)
      expect_false(any(manifest$slots$source == "unexpected"), label = label)
    }
  }
  # chol(f):g still reports U and D, computed from the shared sd.
  chol <- .fb_emit_stan(.be_ir(.be_r2d2("dirichlet"), d, random = ~ chol(f):g))
  expect_true(
    "  matrix[W_1, W_1] U_1 = fb_chol_unit_factor(sd_1, Lcorr_1);" %in%
      .fb_stan_block(chol, "transformed parameters")
  )
})

test_that("r2d2m2() gives a cor() or ar1 term one share with C = 1", {
  d <- .be_data_cc()
  for (random in list(
    ~ cor(f):g,
    ~ ar1(row),
    ~ ar1(row):col,
    ~ ar1(row):ar1(col)
  )) {
    ir <- .be_ir(.be_r2d2("dirichlet"), d, random = random)
    program <- .fb_emit_stan(ir)
    label <- deparse(random)
    expect_true(
      "  real C_1 = 1;" %in% .fb_stan_block(program, "transformed data"),
      label = label
    )
    expect_false(
      any(grepl("sd_1", .fb_stan_block(program, "parameters"))),
      label = label
    )
    expect_true(
      "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in%
        .fb_stan_block(program, "transformed parameters"),
      label = label
    )
    expect_true(
      any(grepl("target += fb_uniform_lpdf(rho_1 |", program, fixed = TRUE)),
      label = label
    )
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = label)
    expect_false(any(manifest$slots$source == "unexpected"), label = label)
  }
  both <- .fb_emit_stan(.be_ir(
    .be_r2d2("dirichlet"),
    d,
    random = ~ ar1(row):ar1(col)
  ))
  expect_true("  target += fb_uniform_lpdf(rho2_1 | -1, 1);" %in% both)
})

test_that("the correlated shares count n_e / N from the data, and 1 for one SD", {
  d <- .be_data_cc()
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ us(f):g + cor(f):g)
  us <- .fb_stan_cc_budget_share(ir, 1L)
  expect_identical(us$count, 4L)
  expect_identical(us$size, "W_1")
  expect_equal(us$reference_scale(d), c(6, 10, 14, 18) / 48, tolerance = 1e-15)
  cor <- .fb_stan_cc_budget_share(ir, 2L)
  expect_identical(cor$count, 1L)
  expect_null(cor$size)
  expect_identical(cor$reference_scale(d), 1)
})

test_that("the r2d2m2() reference divides R2 / (1 - R2) among the block and a us() term", {
  # With every standardised coefficient at 1, the block's squared
  # standardised coefficients and the term's per-level variances over
  # sigma^2, each times its C = n_e / N, sum to tau2, and each part is its
  # share (Aguilar and Bürkner 2023, eq. 10-11).
  d <- .be_data_cc()
  ref <- list(X = fb_fixed_design(y ~ x1 + x2 + x3 + f, d)$X, frame = d)
  sd_x <- unname(apply(ref$X[, 2:4], 2L, stats::sd))
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ us(f):g)
  theta <- list(
    b_fix = rep(0, 4),
    zb_1 = rep(1, 3),
    r2d2_R2_1 = 0.3,
    r2d2_g_1 = c(0.2, 1.5, 0.4, 0.9, 0.3, 1.1, 0.6)
  )
  phi <- theta$r2d2_g_1 / sum(theta$r2d2_g_1)
  fixed <- .fb_stan_reference_fixed(ir, theta, sigma = 1.7, ref)
  standardised <- fixed$b[2:4] * sd_x / 1.7
  term <- (fixed$shares[["1"]]$sd / 1.7)^2 * c(6, 10, 14, 18) / 48
  expect_length(fixed$shares[["1"]]$sd, 4L)
  expect_equal(sum(standardised^2) + sum(term), 0.3 / 0.7, tolerance = 1e-12)
  expect_equal(c(standardised^2, term) / (0.3 / 0.7), phi, tolerance = 1e-12)
  # The reference layout drops the standard deviations, keeps the correlation.
  layout <- .fb_stan_modules()$us$reference_layout(ir, 1L, ref)
  expect_identical(names(layout), c("Lcorr", "z"))
  cor <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ cor(f):g)
  expect_identical(
    names(.fb_stan_modules()$equicor$reference_layout(cor, 1L, ref)),
    c("rho", "z")
  )
})

test_that("a recorded level of f with no rows is refused under an r2d2m2() budget over us()", {
  d <- .be_data_cc()
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ us(f):g)
  err <- .be_refusal(.fb_stan_cc_data(ir, 1L, d[d$f != "2", ]))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "whose level 2 of f has no rows",
    fixed = TRUE
  )
  # Without the budget the same data are not refused here.
  ir_plain <- .be_ir(
    fb_prior(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1)),
    d,
    random = ~ us(f):g
  )
  expect_type(.fb_stan_cc_data(ir_plain, 1L, d[d$f != "2", ]), "list")
  # corh() and cor() read their levels from the data, so the unused level
  # drops out (W = 3) and no level is empty.
  for (form in c("corh", "cor")) {
    random <- stats::as.formula(sprintf("~ %s(f):g", form))
    ir <- .be_ir(.be_r2d2("dirichlet"), d, random = random)
    expect_identical(
      .fb_stan_cc_data(ir, 1L, d[d$f != "2", ])$W_1,
      3L,
      label = form
    )
  }
})

test_that("the native log density matches the reference for r2d2m2() over correlated terms", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_cc()
  # (a) us() with uneven levels, both decompositions.
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir(.be_r2d2(decomposition), d, random = ~ us(f):g)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = decomposition)
  }
  # (b) corgh() and chol(); (c) corh() and cor() with id() in both orders;
  # (f) the ar1 terms.
  for (random in list(
    ~ corgh(f):g,
    ~ chol(f):g,
    ~ g + corh(f):g + cor(f):g,
    ~ cor(f):g + corh(f):g + g,
    ~ ar1(row),
    ~ ar1(row):col,
    ~ ar1(row):ar1(col)
  )) {
    ir <- .be_ir(.be_r2d2("dirichlet"), d, random = random)
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, d), 1e-8, label = deparse(random))
  }
  # (d) us() with diag() and vm() terms in one budget, (e) both decompositions.
  dv <- .be_data_vm()
  for (decomposition in c("dirichlet", "logistic_normal")) {
    ir <- .be_ir_vm(
      .be_r2d2(decomposition),
      ~ us(f):g + diag(f):g + vm(g, K),
      dv
    )
    expect_lt(.be_gate(.fb_emit_stan(ir), ir, dv), 1e-8, label = decomposition)
  }
})

test_that("the gate fails on each planted defect in the correlated shares", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_cc()
  ir <- .be_ir(.be_r2d2("dirichlet"), d, random = ~ g + us(f):g)
  program <- .fb_emit_stan(ir)
  # C = 1 for every level: the counts ignored.
  planted <- .be_plant(program, "rep_vector(0, W_2)", "rep_vector(1, W_2)")
  planted <- .be_plant(planted, "+= 1.0 / N;", "+= 0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # C = 1 / W for every level: the mean over levels, not rows.
  planted <- .be_plant(
    program,
    "rep_vector(0, W_2)",
    "rep_vector(1.0 / W_2, W_2)"
  )
  planted <- .be_plant(planted, "+= 1.0 / N;", "+= 0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The inner level read in place of the outer (kept in range by % W).
  planted <- .be_plant(
    program,
    "C_2[((idx_2[n] - 1) % W_2) + 1]",
    "C_2[(((idx_2[n] - 1) %/% W_2) % W_2) + 1]"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # C = n_e, the 1 / N dropped.
  planted <- .be_plant(program, "+= 1.0 / N;", "+= 1.0;")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # The LKJ prior dropped from the correlation under the budget.
  planted <- .be_plant(
    program,
    "  target += fb_lkj_corr_cholesky_lpdf(Lcorr_2 | 1);",
    ""
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("flexybayes() fits r2d2m2() over us() and cor() terms and reports SDs and correlations", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_cc()
  for (form in c("us", "cor")) {
    random <- stats::as.formula(sprintf("~ %s(f):g", form))
    # The names the module gives the term's draws, with or without a budget.
    expected <- unname(
      .fb_stan_cc_draw_names(
        .be_ir(.be_r2d2("dirichlet"), d, random = random),
        1L
      )$parameters
    )
    expect_true(length(expected) > 1L, label = form)
    fit <- suppressMessages(flexybayes(
      y ~ x1 + x2 + x3 + f,
      random = random,
      data = d,
      prior = .be_r2d2("dirichlet"),
      backend = "stan",
      chains = 1,
      warmup = 200,
      n_samples = 200,
      seed = 7L,
      verbose = FALSE
    ))
    expect_s3_class(fit, "flexybayes_stan")
    expect_true(fit$extras$manifest$readback_complete, label = form)
    variables <- posterior::variables(posterior::as_draws(fit))
    expect_true(all(expected %in% variables), label = form)
    expect_false(any(grepl("^(zb|r2d2_|sd_1|C_1)", variables)), label = form)
  }
})


# r2d2m2() over the composed terms (E1 build step 5e) ---------------------------
#
# A composed term outer(f):inner(g) shares as its outer module does: one share
# per outer level (diag, us, corgh, chol, corh) or str() column, and one for a
# single standard deviation (id, cor, ar1). Row n has variance
# G_outer[a, a] G_inner[b, b] x_n^2 per unit variance, and every outer
# correlation has a unit diagonal, so C_a = (1/N) sum over the rows in a of
# x_n^2 K[b, b], with K[b, b] = 1 for an inner id or ar1 (plan e1_step5e v0.1,
# section 2). K's diagonal runs from 0.5 to 3, the levels of f and g are of
# uneven size and x is not centred, so the counts alone, the wrong index and an
# unsquared covariate each give another C.

.be_data_kr <- function() {
  d <- .be_data_vm()
  d$x <- d$x3
  d
}

.be_ir_kr <- function(prior, random) {
  .be_ir_vm(prior, random, .be_data_kr())
}

.be_lkj <- "  target += fb_lkj_corr_cholesky_lpdf(Lcorr_1 | 1);"
.be_rhoin <- "  target += fb_uniform_lpdf(rhoin_1 | -1, 1);"

test_that("r2d2m2() gives a composed term the shares of its outer module", {
  cases <- list(
    list(random = ~ us(f):vm(g, K), vector = TRUE, priors = .be_lkj),
    list(random = ~ corgh(f):vm(g, K), vector = TRUE, priors = .be_lkj),
    list(random = ~ chol(f):vm(g, K), vector = TRUE, priors = .be_lkj),
    list(random = ~ corh(f):vm(g, K), vector = TRUE, priors = "rho_1"),
    list(
      random = ~ us(f):ar1(g),
      vector = TRUE,
      priors = c(.be_lkj, .be_rhoin)
    ),
    list(random = ~ diag(f):ar1(g), vector = TRUE, priors = .be_rhoin),
    list(random = ~ cor(f):vm(g, K), vector = FALSE, priors = "rho_1"),
    list(random = ~ ar1(f):vm(g, K), vector = FALSE, priors = "rho_1"),
    list(random = ~ id(f):vm(g, K), vector = FALSE, priors = character(0)),
    list(
      random = ~ str(~ g + g:x, ~ diag(2):vm(g, K)),
      vector = TRUE,
      priors = character(0)
    )
  )
  for (case in cases) {
    label <- deparse(case$random)
    ir <- .be_ir_kr(.be_r2d2("dirichlet"), case$random)
    program <- .fb_emit_stan(ir)
    data_block <- .fb_stan_block(program, "transformed data")
    transformed <- .fb_stan_block(program, "transformed parameters")
    expect_false(
      any(grepl("sd_1", .fb_stan_block(program, "parameters"))),
      label = label
    )
    if (case$vector) {
      expect_true(
        "  vector[W_1] C_1 = rep_vector(0, W_1);" %in% data_block,
        label = label
      )
      expect_true(
        "  vector<lower=0>[W_1] sd_1;" %in% transformed,
        label = label
      )
      expect_true(
        "    sd_1 = sigma * sqrt(segment(phi, K_b_1 + 1, W_1) * tau2 ./ C_1);" %in%
          transformed,
        label = label
      )
    } else {
      expect_true("  real C_1 = 0;" %in% data_block, label = label)
      expect_true("  real<lower=0> sd_1;" %in% transformed, label = label)
      expect_true(
        "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in%
          transformed,
        label = label
      )
    }
    expect_identical(
      "    vector[Q_1] kin_1 = rows_dot_self(LKin_1);" %in% data_block,
      grepl("vm(", label, fixed = TRUE),
      label = label
    )
    expect_false(any(grepl("target \\+= .*\\(sd_1", program)), label = label)
    # The correlations and the inner AR1 keep their own priors, outside it.
    for (p in case$priors) {
      found <- if (startsWith(p, "  ")) {
        p %in% program
      } else {
        any(startsWith(
          program,
          paste0("  target += fb_uniform_lpdf(", p, " |")
        ))
      }
      expect_true(found, label = paste(label, p))
    }
    manifest <- .fb_manifest_stan(ir, program)
    expect_true(manifest$readback_complete, label = label)
    expect_false(any(manifest$slots$source == "unexpected"), label = label)
  }
})

test_that("a composed term's constants sum x^2 K[b, b] over its rows, over N", {
  d <- .be_data_kr()
  n <- nrow(d)
  k <- diag(.be_K())[as.character(d$g)]
  share <- function(random) {
    .fb_stan_kron_budget_share(.be_ir_kr(.be_r2d2("dirichlet"), random), 1L)
  }
  us <- share(~ us(f):vm(g, K))
  expect_identical(us$parameter, "sd_1")
  expect_identical(us$reference, "sd")
  expect_identical(us$size, "W_1")
  expect_identical(us$count, 4L)
  by_level <- vapply(1:4, function(e) sum(k[d$f == e]), numeric(1)) / n
  expect_equal(us$reference_scale(d), by_level, tolerance = 1e-14)
  # The counts alone, n_a / N, are another constant on this design.
  expect_gt(max(abs(by_level - c(6, 10, 14, 18) / n)), 0.05)
  # One standard deviation: the sum over every row. id(f):vm(g, K) gives the
  # same constant in either order.
  for (random in list(
    ~ cor(f):vm(g, K),
    ~ ar1(f):vm(g, K),
    ~ id(f):vm(g, K),
    ~ vm(g, K):id(f)
  )) {
    s <- share(random)
    expect_identical(s$count, 1L, label = deparse(random))
    expect_null(s$size, label = deparse(random))
    expect_equal(
      s$reference_scale(d),
      sum(k) / n,
      tolerance = 1e-14,
      label = deparse(random)
    )
  }
  # An inner id or ar1 gives the counts, and at() keeps its levels' rows over
  # all N rows.
  expect_equal(share(~ diag(f):ar1(g))$reference_scale(d), c(6, 10, 14, 18) / n)
  at <- share(~ at(f, c(1, 3)):ar1(g))
  expect_identical(at$count, 2L)
  expect_equal(at$reference_scale(d), c(6, 14) / n)
  # str(): one constant per column, the covariate squared.
  st <- share(~ str(~ g + g:x, ~ diag(2):vm(g, K)))
  expect_identical(st$count, 2L)
  expect_equal(
    st$reference_scale(d),
    c(sum(k), sum(d$x^2 * k)) / n,
    tolerance = 1e-14
  )
  expect_gt(abs(sum(d$x^2 * k) - sum(abs(d$x) * k)) / n, 1)
})

test_that("under r2d2m2() a banded chol() outer side and a column with no variance are refused", {
  ir <- .be_ir_kr(.be_r2d2("dirichlet"), ~ chol(f, 1):vm(g, K))
  err <- .be_refusal(.fb_emit_stan(ir))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "the term on chol(f, 1):vm(g, K), whose standard deviation is not the marginal one",
    fixed = TRUE
  )
  # The refusal comes from reading the composed term through its outer
  # module: unmapped, the composer states a share and would pass.
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  expect_false(is.null(.be_refusal(.fb_stan_budget_check(ir, modules))))
  unmapped <- modules
  unmapped[[1L]]$id <- "kronecker_unmapped"
  expect_null(.be_refusal(.fb_stan_budget_check(ir, unmapped)))

  d <- .be_data_kr()
  d$x <- 0
  random <- ~ str(~ g + g:x, ~ diag(2):vm(g, K))
  ir <- .be_ir_vm(.be_r2d2("dirichlet"), random, d)
  err <- .be_refusal(.fb_stan_kron_data(ir, 1L, d))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    "whose column x adds no variance in these data",
    fixed = TRUE
  )
  expect_match(
    conditionMessage(err),
    "str(~g + g:x, ~diag(2):vm(g, K))",
    fixed = TRUE
  )
  # Without the budget the same data are not refused here.
  plain <- fb_prior(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1))
  expect_type(.fb_stan_kron_data(.be_ir_vm(plain, random, d), 1L, d), "list")
})

test_that("a budget refusal names the term as written", {
  err <- .be_refusal(.fb_emit_stan(
    .be_ir(.be_r2d2("dirichlet"), .be_data_cc(), random = ~ chol(f, 1):g)
  ))
  expect_match(
    conditionMessage(err),
    "the term on chol(f, 1):g, whose standard deviation",
    fixed = TRUE
  )
})

test_that("under r2d2m2() a str() term over us() is refused, and one over diag() is not", {
  # A row sums its columns, so under us() its variance carries the columns'
  # covariance, which the budget leaves out; under diag() it carries none.
  us <- ~ str(~ g + g:x, ~ us(2):vm(g, K))
  err <- .be_refusal(.fb_emit_stan(.be_ir_kr(.be_r2d2("dirichlet"), us)))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(
    conditionMessage(err),
    paste0(
      "the term on str(~g + g:x, ~us(2):vm(g, K)), a str() term whose us() ",
      "columns are correlated within a row"
    ),
    fixed = TRUE
  )
  plain <- fb_prior(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1))
  expect_type(.fb_emit_stan(.be_ir_kr(plain, us)), "character")
  expect_type(
    .fb_emit_stan(.be_ir_kr(
      .be_r2d2("dirichlet"),
      ~ str(~ g + g:x, ~ diag(2):vm(g, K))
    )),
    "character"
  )
})

test_that("the constants' loops read the outer position and the inner level as gated", {
  # The live gate checks these lines against the reference; pinned here, a
  # change to the index arithmetic fails without Stan too.
  cases <- list(
    list(
      random = ~ us(f):vm(g, K),
      line = "      C_1[((idx_1[m] - 1) % W_1) + 1] += kin_1[((idx_1[m] - 1) %/% W_1) + 1] / N;"
    ),
    list(
      random = ~ id(f):vm(g, K),
      line = "      C_1 += kin_1[((idx_1[m] - 1) %/% J_1) + 1] / N;"
    ),
    list(
      random = ~ str(~ g + g:x, ~ diag(2):vm(g, K)),
      line = "        C_1[k] += square(Xs_1[n, k]) * kin_1[((pos_1[n, k] - 1) %/% W_1) + 1] / N;"
    )
  )
  for (case in cases) {
    program <- .fb_emit_stan(.be_ir_kr(.be_r2d2("dirichlet"), case$random))
    expect_true(case$line %in% program, label = deparse(case$random))
  }
})

test_that("a composed term's constants are its rows' mean variance, from lme4's Z", {
  # Grounded outside the share code: lme4 builds Z, the test builds G, and
  # C is the mean of diag(Z G Z') with one unit variance switched on.
  skip_if_not_installed("lme4")
  d <- .be_data_kr()
  d$f <- factor(d$f)
  d$y_ <- seq_len(nrow(d))
  K <- .be_K()[levels(d$g), levels(d$g)]
  share <- function(random) {
    .fb_stan_kron_budget_share(
      .be_ir_kr(.be_r2d2("dirichlet"), random),
      1L
    )$reference_scale(.be_data_kr())
  }
  mean_var <- function(zt, G) {
    mean(Matrix::diag(Matrix::crossprod(zt, G %*% zt)))
  }
  # us(f):vm(g, K) is (0 + f | g); lme4 orders Z by level of g, then of f.
  zt <- lme4::lFormula(y_ ~ 1 + (0 + f | g), data = d)$reTrms$Zt
  nf <- nlevels(d$f)
  ground <- vapply(
    seq_len(nf),
    function(a) {
      E <- matrix(0, nf, nf)
      E[a, a] <- 1
      mean_var(zt, kronecker(K, E))
    },
    numeric(1)
  )
  expect_equal(share(~ us(f):vm(g, K)), ground, tolerance = 1e-12)
  # str(~ g + g:x, ~ diag(2):vm(g, K)) is (1 | g) + (0 + x | g).
  re <- lme4::lFormula(y_ ~ 1 + (1 | g) + (0 + x | g), data = d)$reTrms
  ground <- vapply(re$Ztlist, mean_var, numeric(1), G = K)
  expect_equal(
    share(~ str(~ g + g:x, ~ diag(2):vm(g, K))),
    unname(ground[c("1 | g", "0 + x | g")]),
    tolerance = 1e-12
  )
})

test_that("a composed term's draws keep the outer module's names under the budget", {
  plain <- fb_prior(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1))
  for (random in list(
    ~ us(f):vm(g, K),
    ~ id(f):vm(g, K),
    ~ str(~ g + g:x, ~ diag(2):vm(g, K))
  )) {
    expect_identical(
      .fb_stan_kron_draw_names(.be_ir_kr(.be_r2d2("dirichlet"), random), 1L),
      .fb_stan_kron_draw_names(.be_ir_kr(plain, random), 1L),
      label = deparse(random)
    )
  }
})

test_that("the native log density matches the reference for r2d2m2() over composed terms", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_kr()
  gate <- function(random, decomposition = "dirichlet") {
    ir <- .be_ir_kr(.be_r2d2(decomposition), random)
    .be_gate(.fb_emit_stan(ir), ir, d)
  }
  for (random in list(
    ~ us(f):vm(g, K), # (a) uneven levels of f
    ~ us(f):ar1(g),
    ~ corgh(f):vm(g, K), # (b)
    ~ chol(f):vm(g, K),
    ~ corh(f):vm(g, K), # (c)
    ~ cor(f):vm(g, K),
    ~ diag(f):ar1(g), # (d) and rows outside the kept levels
    ~ at(f, c(1, 3)):ar1(g),
    ~ ar1(f):vm(g, K), # (e)
    ~ id(f):vm(g, K), # (f) both orders
    ~ vm(g, K):id(f),
    ~ str(~ g + g:x, ~ diag(2):vm(g, K)) # (g) x not centred
  )) {
    expect_lt(gate(random), 1e-8, label = deparse(random))
  }
  # (h) with id() and diag() terms in one budget, both decompositions.
  for (decomposition in c("dirichlet", "logistic_normal")) {
    expect_lt(
      gate(~ g + diag(f):g + us(f):vm(g, K), decomposition),
      1e-8,
      label = decomposition
    )
  }
})

test_that("the gate fails on each planted defect in the composed shares", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_kr()
  ir <- .be_ir_kr(.be_r2d2("dirichlet"), ~ us(f):vm(g, K))
  program <- .fb_emit_stan(ir)
  # 1. K[b, b] ignored: the constant from the counts alone.
  planted <- .be_plant(
    program,
    "+= kin_1[((idx_1[m] - 1) %/% W_1) + 1] / N;",
    "+= 1.0 / N;"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # 2. The outer position read in place of the inner level (in range here).
  planted <- .be_plant(
    program,
    "kin_1[((idx_1[m] - 1) %/% W_1) + 1]",
    "kin_1[((idx_1[m] - 1) % W_1) + 1]"
  )
  expect_gt(.be_gate(planted, ir, d), 1e-8)
  # 3. The str() covariate not squared: x, and |x|.
  ir_str <- .be_ir_kr(
    .be_r2d2("dirichlet"),
    ~ str(~ g + g:x, ~ diag(2):vm(g, K))
  )
  program_str <- .fb_emit_stan(ir_str)
  for (to in c("Xs_1[n, k]", "abs(Xs_1[n, k])")) {
    planted <- .be_plant(program_str, "square(Xs_1[n, k])", to)
    expect_gt(.be_gate(planted, ir_str, d), 1e-8, label = to)
  }
  # 4. Divided by the kept rows, not N: rows outside at() still count.
  ir_at <- .be_ir_kr(.be_r2d2("dirichlet"), ~ at(f, c(1, 3)):ar1(g))
  planted <- .be_plant(.fb_emit_stan(ir_at), "+= 1.0 / N;", "+= 1.0 / M_1;")
  expect_gt(.be_gate(planted, ir_at, d), 1e-8)
  # 5, the banded chol() outer side, is a refusal: its falsifier is above.
  # 6. The LKJ prior dropped from the correlation under the budget.
  planted <- .be_plant(program, .be_lkj, "")
  expect_gt(.be_gate(planted, ir, d), 1e-8)
})

test_that("flexybayes() fits r2d2m2() over composed terms and reports the outer module's names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .be_data_kr()
  for (random in list(~ us(f):vm(g, K), ~ str(~ g + g:x, ~ diag(2):vm(g, K)))) {
    label <- deparse(random)
    expected <- unname(
      .fb_stan_kron_draw_names(
        .be_ir_kr(.be_r2d2("dirichlet"), random),
        1L
      )$parameters
    )
    expect_true(length(expected) > 1L, label = label)
    fit <- suppressMessages(flexybayes(
      y ~ x1 + x2 + x3 + f,
      random = random,
      data = d,
      known_matrices = list(K = .be_K()),
      prior = .be_r2d2("dirichlet"),
      backend = "stan",
      chains = 1,
      warmup = 200,
      n_samples = 200,
      seed = 7L,
      verbose = FALSE
    ))
    expect_s3_class(fit, "flexybayes_stan")
    expect_true(fit$extras$manifest$readback_complete, label = label)
    variables <- posterior::variables(posterior::as_draws(fit))
    expect_true(all(expected %in% variables), label = label)
    expect_false(
      any(grepl("^(zb|r2d2_|sd_1|C_1|kin_1)", variables)),
      label = label
    )
  }
})
