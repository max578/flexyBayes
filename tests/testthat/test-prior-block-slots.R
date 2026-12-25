# Block priors in the native Stan route's prior slots (0.21.0, E1 build
# step 2).
#
# Each block prior on b(c(...)) brings slot rows of its own, one per
# parameter the program will declare for it, with numeric arguments; under
# r2d2m2() every random-term standard deviation becomes a share of the R2
# budget, a slot with no prior line. The manifest reads the statements back
# and compares them with these rows. Emission of r2d2m2() over random terms
# is refused by name until build step 5 states their shares.

.bs_data <- function() {
  set.seed(20261123L)
  data.frame(
    y = stats::rnorm(48),
    x1 = stats::rnorm(48),
    x2 = stats::rnorm(48),
    x3 = stats::rnorm(48),
    f = gl(4, 12),
    env = gl(3, 16),
    gen = factor(rep(paste0("g", 1:6), 8)),
    g = factor(rep(paste0("u", 1:8), 6))
  )
}

.bs_ir <- function(prior, random = ~g, residual = NULL) {
  d <- .bs_data()
  ir <- if (is.null(residual)) {
    fb_from_asreml(fixed = y ~ x1 + x2 + x3 + f, random = random, data = d)
  } else {
    fb_from_asreml(
      fixed = y ~ x1 + x2 + x3 + f,
      random = random,
      residual = residual,
      data = d
    )
  }
  ir$priors <- prior
  .fb_stan_fa_fill(.fb_stan_cov_fill(ir, d), d)
}

.bs_refusal <- function(expr) {
  tryCatch(
    {
      force(expr)
      NULL
    },
    flexybayes_refusal = function(e) e
  )
}

.bs_row <- function(slots, parameter) {
  row <- slots[slots$parameter == parameter, , drop = FALSE]
  expect_identical(nrow(row), 1L, label = parameter)
  row
}


# Slot rows per family -----------------------------------------------------------

test_that("each block family brings its own slots with numeric arguments", {
  ir <- .bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2")) ~ horseshoe(p0 = 1, slab_df = 6, slab_scale = 3),
    b(c("x3", "f")) ~ group_ridge(df = 5, scale = 0.5)
  ))
  slots <- .fb_stan_ir_prior_slots(ir)
  block <- slots[slots$section == "block", ]
  expect_identical(
    block$parameter,
    c("zb_1", "hs_local_1", "hs_global_1", "hs_slab_1", "zb_2", "sb_2")
  )
  expect_identical(unique(block$target_key), c("x1+x2", "x3+f"))
  expect_identical(
    block$structure,
    c(rep("horseshoe", 4L), rep("group_ridge", 2L))
  )
  expect_true(all(block$input_id %in% c("b:x1+x2", "b:x3+f")))

  expected <- list(
    zb_1 = list("std_normal", c(NA, NA, NA)),
    hs_local_1 = list("fb_half_student_t", c(1, NA, 1)),
    hs_global_1 = list("fb_half_student_t", c(1, NA, 1)),
    # inv-gamma(slab_df / 2, slab_df / 2), Piironen and Vehtari Appendix C.
    hs_slab_1 = list("inv_gamma", c(NA, 3, 3)),
    zb_2 = list("std_normal", c(NA, NA, NA)),
    sb_2 = list("fb_half_student_t", c(5, NA, 0.5))
  )
  for (p in names(expected)) {
    row <- .bs_row(slots, p)
    expect_identical(row$distribution, expected[[p]][[1L]], label = p)
    expect_identical(
      c(row$df, row$location, row$scale),
      as.numeric(expected[[p]][[2L]]),
      label = p
    )
  }
  # The coefficients outside every block keep the fixed-effect prior,
  # flat here, under their own parameter.
  expect_identical(slots$parameter[[1L]], "b_fix")
  expect_identical(slots$distribution[[1L]], "flat")
})

test_that("ridge_reml() states one scale, with the DSL's defaults", {
  slots <- .fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2", "x3")) ~ ridge_reml()
  )))
  row <- .bs_row(slots, "sb_1")
  expect_identical(row$distribution, "fb_half_student_t")
  expect_identical(c(row$df, row$scale), c(3, 1))
})

test_that("r2d2m2() states R2 and the decomposition it names", {
  dir <- .fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    b(c("x1", "x2")) ~ r2d2m2(mean_R2 = 0.3, prec_R2 = 4, cons_D2 = 0.8)
  )))
  r2 <- .bs_row(dir, "r2d2_R2_1")
  expect_identical(r2$distribution, "beta")
  # beta(mean_R2 * prec_R2, (1 - mean_R2) * prec_R2).
  expect_equal(c(r2$location, r2$scale), c(1.2, 2.8), tolerance = 1e-12)
  g <- .bs_row(dir, "r2d2_g_1")
  expect_identical(g$distribution, "gamma")
  expect_identical(c(g$location, g$scale), c(0.8, 1))
  expect_false("r2d2_zphi_1" %in% dir$parameter)

  ln <- .fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    b(c("x1", "x2")) ~ r2d2m2(decomposition = "logistic_normal")
  )))
  z <- .bs_row(ln, "r2d2_zphi_1")
  expect_identical(z$distribution, "normal")
  # sqrt(2 * trigamma(1/2)) = pi, since trigamma(1/2) = pi^2 / 2.
  expect_equal(c(z$location, z$scale), c(0, pi), tolerance = 1e-12)
  expect_false("r2d2_g_1" %in% ln$parameter)
})

test_that("a model with no block prior keeps its slots unchanged", {
  slots <- .fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1)
  )))
  expect_identical(slots$parameter, c("b", "sigma", "sd_1"))
  expect_false("block" %in% slots$section)
  expect_true(all(is.na(slots$df)))
})


# The r2d2m2() budget -------------------------------------------------------------

test_that("under r2d2m2() each random-term SD is a share, and sigma is not", {
  slots <- .fb_stan_ir_prior_slots(.bs_ir(
    fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2()),
    random = ~ g + gen
  ))
  sd_rows <- slots[slots$section == "random", ]
  expect_identical(sd_rows$parameter, c("sd_1", "sd_2"))
  expect_identical(unique(sd_rows$distribution), "fb_r2d2m2_share")
  expect_identical(unique(sd_rows$input_id), "b:x1+x2")
  expect_true(all(is.na(sd_rows$scale)))
  expect_identical(.bs_row(slots, "sigma")$distribution, "fb_half_normal")
  # A share has no prior line.
  ir <- .bs_ir(
    fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2()),
    random = ~ g + gen
  )
  expect_identical(.fb_stan_prior_line(ir, "sd_1"), character(0))
})

test_that("a stated prior on an SD the budget sets is refused", {
  err <- .bs_refusal(.fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2")) ~ r2d2m2()
  ))))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "r2d2m2() budget sets", fixed = TRUE)
})

test_that("the budget refuses the terms and residuals it cannot divide", {
  prior <- fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2())
  cases <- list(
    fa = list(
      random = ~ fa(env, 1):gen,
      why = "loadings are not variances",
      written = "the term on fa(env, 1):gen, "
    ),
    chol_banded = list(
      random = ~ chol(env, 1):gen,
      why = "not the marginal one",
      written = "the term on chol(env, 1):gen, "
    )
  )
  for (case in names(cases)) {
    err <- .bs_refusal(.fb_stan_ir_prior_slots(
      .bs_ir(prior, random = cases[[case]]$random)
    ))
    expect_identical(err$reason_code, "native_stan_not_lowered", label = case)
    # The term as the user wrote it, never a blank or an internal type name.
    expect_match(
      conditionMessage(err),
      cases[[case]]$written,
      fixed = TRUE,
      label = case
    )
    expect_match(
      conditionMessage(err),
      cases[[case]]$why,
      fixed = TRUE,
      label = case
    )
  }
  err <- .bs_refusal(.fb_stan_ir_prior_slots(.bs_ir(
    fb_prior(
      sigma ~ half_normal(2),
      b(c("x1", "x2")) ~ r2d2m2()
    ),
    residual = ~ dsum(~ units | f)
  )))
  expect_identical(err$reason_code, "native_stan_not_lowered")
  expect_match(conditionMessage(err), "dsum(~ units | f)", fixed = TRUE)
})


# Refusals on the set of names ---------------------------------------------------

test_that("a block names fixed terms, each in one block, and one budget", {
  base <- list(sigma ~ half_normal(2), sd(group = "g") ~ half_normal(1))
  slots_of <- function(...) {
    .fb_stan_ir_prior_slots(.bs_ir(do.call(fb_prior, c(base, list(...)))))
  }
  err <- .bs_refusal(slots_of(b(c("x1", "nope")) ~ ridge_reml()))
  expect_identical(err$reason_code, "prior_target_unsupported")
  expect_match(conditionMessage(err), "\"nope\", which is not", fixed = TRUE)
  expect_match(
    conditionMessage(err),
    "\"x1\", \"x2\", \"x3\", \"f\"",
    fixed = TRUE
  )

  err <- .bs_refusal(slots_of(
    b(c("x1", "x2")) ~ ridge_reml(),
    b(c("x2", "x3")) ~ horseshoe(p0 = 1)
  ))
  expect_identical(err$reason_code, "prior_target_unsupported")
  expect_match(conditionMessage(err), "\"x2\" in a second block", fixed = TRUE)

  err <- .bs_refusal(.fb_stan_ir_prior_slots(.bs_ir(fb_prior(
    sigma ~ half_normal(2),
    b(c("x1", "x2")) ~ r2d2m2(),
    b(c("x3")) ~ r2d2m2()
  ))))
  expect_identical(err$reason_code, "prior_target_unsupported")
  expect_match(conditionMessage(err), "second r2d2m2() block", fixed = TRUE)
})


# Prior lines, readback and manifest ---------------------------------------------

test_that("a statement with no arguments is written and read back", {
  ir <- .bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2")) ~ ridge_reml(df = 4, scale = 0.5)
  ))
  expect_identical(
    .fb_stan_prior_line(ir, "zb_1"),
    "  target += std_normal_lpdf(zb_1);"
  )
  expect_identical(
    .fb_stan_prior_line(ir, "sb_1"),
    "  target += fb_half_student_t_lpdf(sb_1 | 4, 0.5);"
  )
  program <- c(
    "parameters {",
    "  vector[3] b_fix;",
    "  vector[2] zb_1;",
    "  real<lower=0> sb_1;",
    "  real<lower=0> sigma;",
    "  real<lower=0> sd_1;",
    "}",
    "model {",
    "  target += std_normal_lpdf(zb_1);",
    "  target += fb_half_student_t_lpdf(sb_1 | 4, 0.5);",
    "  target += fb_half_normal_lpdf(sigma | 2);",
    "  target += fb_half_normal_lpdf(sd_1 | 1);",
    "}"
  )
  rb <- .fb_stan_prior_readback(program)
  expect_identical(rb$parameter, c("zb_1", "sb_1", "sigma", "sd_1"))
  expect_identical(rb$arguments[[1L]], "")
  expect_identical(rb$distribution[[1L]], "std_normal")
  # A module's latent effect z_<i> carries a density with no arguments that
  # is not a prior: it is not read, while the block's zb_<j> is.
  latent <- append(program, "  vector[8] z_1;", after = 6L)
  latent <- append(
    latent,
    "  target += std_normal_lpdf(z_1);",
    after = length(latent) - 1L
  )
  expect_identical(
    .fb_stan_prior_readback(latent)$parameter,
    c("zb_1", "sb_1", "sigma", "sd_1")
  )

  manifest <- .fb_manifest_stan(ir, program)
  expect_identical(
    manifest$slots$engine_slot,
    c("b_fix", "sigma", "sd_1", "zb_1", "sb_1")
  )
  expect_true(all(manifest$slots$readback_agrees))
  expect_true(manifest$readback_complete)

  # Planted: the block scale's degrees of freedom changed.
  planted <- sub("sb_1 | 4, 0.5", "sb_1 | 3, 0.5", program, fixed = TRUE)
  manifest <- .fb_manifest_stan(ir, planted)
  expect_false(manifest$slots$readback_agrees[
    manifest$slots$engine_slot == "sb_1"
  ])
  expect_false(manifest$readback_complete)
})

test_that("a share agrees only when the program states no prior on it", {
  ir <- .bs_ir(fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2()))
  program <- c(
    "parameters {",
    "  vector[3] b_fix;",
    "  vector[2] zb_1;",
    "  real<lower=0, upper=1> r2d2_R2_1;",
    "  vector<lower=0>[3] r2d2_g_1;",
    "  real<lower=0> sigma;",
    "}",
    "model {",
    "  target += std_normal_lpdf(zb_1);",
    "  target += beta_lpdf(r2d2_R2_1 | 1, 1);",
    "  target += gamma_lpdf(r2d2_g_1 | 0.5, 1);",
    "  target += fb_half_normal_lpdf(sigma | 2);",
    "}"
  )
  manifest <- .fb_manifest_stan(ir, program)
  expect_true(manifest$readback_complete)
  share <- manifest$slots[manifest$slots$engine_slot == "sd_1", ]
  expect_identical(share$emitted, "fb_r2d2m2_share")
  expect_true(share$readback_agrees)

  # Planted: the SD declared as a parameter with a prior of its own.
  planted <- append(program, "  real<lower=0> sd_1;", after = 5L)
  planted <- append(
    planted,
    "  target += fb_half_normal_lpdf(sd_1 | 1);",
    after = length(planted) - 1L
  )
  manifest <- .fb_manifest_stan(ir, planted)
  expect_false(manifest$slots$readback_agrees[
    manifest$slots$engine_slot == "sd_1"
  ])
  expect_false(manifest$readback_complete)
})


# Reference densities --------------------------------------------------------------

test_that("the new reference densities integrate to one and match closed forms", {
  ir <- .bs_ir(fb_prior(
    sigma ~ half_normal(2),
    sd(group = "g") ~ half_normal(1),
    b(c("x1", "x2")) ~ horseshoe(p0 = 1, slab_df = 6),
    b(c("x3")) ~ ridge_reml(df = 4, scale = 0.5)
  ))
  dens <- function(p) {
    Vectorize(function(v) exp(.fb_stan_reference_prior(ir, p, v)))
  }
  for (p in c("sb_2", "hs_slab_1", "hs_local_1")) {
    total <- stats::integrate(dens(p), 0, Inf, rel.tol = 1e-10)$value
    expect_equal(total, 1, tolerance = 1e-6, label = p)
  }
  # inv-gamma(a, b) at v is gamma(a, rate = b) at 1 / v, times 1 / v^2.
  v <- c(0.2, 1.3, 4)
  expect_equal(
    vapply(v, function(x) .fb_stan_reference_prior(ir, "hs_slab_1", x), 0),
    stats::dgamma(1 / v, 3, rate = 3, log = TRUE) - 2 * log(v),
    tolerance = 1e-12
  )
  # half-t(4, 0, 0.5) is twice the t density of v / 0.5, over 0.5.
  expect_equal(
    vapply(v, function(x) .fb_stan_reference_prior(ir, "sb_2", x), 0),
    log(2 * stats::dt(v / 0.5, 4) / 0.5),
    tolerance = 1e-12
  )
  expect_equal(
    .fb_stan_reference_prior(ir, "zb_1", c(0.3, -1)),
    sum(stats::dnorm(c(0.3, -1), log = TRUE)),
    tolerance = 1e-12
  )
})

test_that("a share has no reference density of its own", {
  ir <- .bs_ir(fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2()))
  expect_error(
    .fb_stan_reference_prior(ir, "sd_1", 0.5),
    "No reference density for the slot `sd_1` (fb_r2d2m2_share)",
    fixed = TRUE
  )
})


# Emission ---------------------------------------------------------------------------

test_that("the program states an id() term's share and states no prior on it (step 5a)", {
  ir <- .bs_ir(fb_prior(
    sigma ~ half_normal(2),
    b(c("x1", "x2")) ~ r2d2m2()
  ))
  program <- .fb_emit_stan(ir)
  expect_false(any(grepl("sd_1", .fb_stan_block(program, "parameters"))))
  expect_false(any(grepl(
    "_lpdf(sd_1",
    .fb_stan_block(program, "model"),
    fixed = TRUE
  )))
  expect_true(
    "    sd_1 = sigma * sqrt(phi[K_b_1 + 1] * tau2 / C_1);" %in%
      .fb_stan_block(program, "transformed parameters")
  )
})


test_that("r2d2m2() refuses a grouping column named as the residual SD", {
  prior <- fb_prior(
    sigma ~ half_normal(1),
    b(c("x1", "x2", "x3")) ~ r2d2m2()
  )
  d <- .bs_data()
  d$sigma <- d$g
  lower <- function(random, prior) {
    ir <- fb_from_asreml(fixed = y ~ x1 + x2 + x3, random = random, data = d)
    ir$priors <- prior
    .bs_refusal(.fb_stan_ir_prior_slots(ir))
  }
  # With its prior stated, and with none.
  bare <- fb_prior(b(c("x1", "x2", "x3")) ~ r2d2m2())
  for (stated in list(prior, bare)) {
    err <- lower(~sigma, stated)
    expect_identical(err$reason_code, "native_stan_not_lowered")
    expect_match(conditionMessage(err), "grouping column named `sigma`")
  }
  expect_null(lower(~g, prior))
})

test_that("INLA refuses stated priors when a grouping column is `sigma`", {
  skip_if_not_installed("INLA")
  skip_on_cran() # INLA: heavy + core-limited under --as-cran
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .bs_data()
  d$sigma <- d$g
  fit <- function(random, data = d, ...) {
    suppressMessages(flexybayes(
      y ~ x1,
      random = random,
      data = data,
      backend = "inla",
      verbose = FALSE,
      ...
    ))
  }
  both <- fb_prior(
    sigma ~ half_normal(5),
    sd(group = "sigma") ~ half_normal(0.05)
  )
  for (stated in list(both, fb_prior(sigma ~ half_normal(0.1)))) {
    err <- .bs_refusal(fit(~sigma, prior = stated))
    expect_identical(err$reason_code, "prior_target_unsupported")
    expect_match(conditionMessage(err), "Rename that column")
  }
  # The route that fits cell means.
  ir <- fb_from_asreml(fixed = y ~ f, random = ~sigma, data = d)
  ir$priors <- both
  err <- .bs_refusal(.fb_inla_refuse_sigma_name(ir))
  expect_identical(err$reason_code, "prior_target_unsupported")
  # The default states one prior for both, so the name plays no part.
  expect_equal(coef(fit(~sigma)), coef(fit(~g)), tolerance = 1e-5)
})
