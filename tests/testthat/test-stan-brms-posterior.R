# The native Stan route against brms on one model (long tier): the same
# Gaussian random-intercept model and the same scalar priors, so the two
# posteriors differ only by Monte Carlo error. The covariate is centred,
# because brms states its intercept prior on the centred intercept, which
# then equals the native route's intercept.

test_that("the native posterior agrees with brms within Monte Carlo error", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  set.seed(20261118)
  g <- factor(rep(sprintf("g%02d", 1:8), times = c(3, 9, 5, 7, 4, 8, 6, 6)))
  d <- data.frame(x = stats::rnorm(length(g)), g = g)
  d$x <- d$x - mean(d$x)
  d$y <- 10 +
    1.5 * d$x +
    stats::rnorm(8, sd = 1.2)[as.integer(g)] +
    stats::rnorm(nrow(d), sd = 0.8)

  fit_with <- function(backend) {
    suppressMessages(flexybayes(
      y ~ x,
      random = ~g,
      data = d,
      backend = backend,
      prior_fixed_sd = 10,
      prior_vc_sd = 1,
      chains = 4,
      warmup = 1000,
      n_samples = 2000,
      seed = 11L,
      verbose = FALSE
    ))
  }
  native <- posterior::as_draws(fit_with("stan"))
  incumbent <- posterior::as_draws(fit_with("brms"))
  pars <- c("(Intercept)", "x", "sigma", "sd_g")
  expect_true(all(pars %in% posterior::variables(native)))
  expect_true(all(pars %in% posterior::variables(incumbent)))

  s_native <- posterior::summarise_draws(
    posterior::subset_draws(native, variable = pars),
    "mean",
    "sd",
    "mcse_mean"
  )
  s_incumbent <- posterior::summarise_draws(
    posterior::subset_draws(incumbent, variable = pars),
    "mean",
    "sd",
    "mcse_mean"
  )
  z <- (s_native$mean - s_incumbent$mean) /
    sqrt(s_native$mcse_mean^2 + s_incumbent$mcse_mean^2)
  expect_true(all(abs(z) < 4), label = paste(round(z, 2), collapse = " "))
  ratio <- s_native$sd / s_incumbent$sd
  expect_true(
    all(ratio > 0.9 & ratio < 1.1),
    label = paste(round(ratio, 3), collapse = " ")
  )
})


# Block priors against brms (E1 step 6, ruling D3 (a): horseshoe and R2D2M2
# only; D4 (a): the rule above) ---------------------------------------------
#
# brms 2.23 states a block prior on b with no division by sd(x)
# (`sdb = scales[1:Kc]` in the program brms writes), flexyBayes on
# b * sd(x) / sigma. Both fits call the samplers directly:
# flexybayes(backend = "brms") refuses block priors. Four chains of
# 1000 + 2000 on each side, adapt_delta 0.99 on both (the horseshoe diverges
# at the default). The intercept takes normal(0, 10) on both sides; with
# centred predictors brms's centred intercept is the intercept.

# Centred predictors with sd `sdx` (1 by default).
.bp_data <- function(K = 5L, J = NULL, seed = 20261127L, sdx = 1) {
  .fb_with_seed(seed, {
    N <- 100L
    X <- sdx * scale(matrix(stats::rnorm(N * K), N, K))
    d <- as.data.frame(X)
    names(d) <- sprintf("x%d", seq_len(K))
    beta <- c(1.2, -0.8, rep(0, K - 2L))
    d$y <- 0.5 + drop(X %*% beta) + stats::rnorm(N, sd = 0.9)
    if (!is.null(J)) {
      d$g <- factor(sprintf("g%02d", rep(seq_len(J), length.out = N)))
      d$y <- d$y + stats::rnorm(J, sd = 0.6)[as.integer(d$g)]
    }
    d
  })
}

# The native fit of `block` (an fb_prior() block row) on d, with `edit`
# applied to the program first (a planted defect), as a draws object
# renamed to brms's names.
.bp_native <- function(d, block, random = NULL, edit = identity, rename) {
  xs <- grep("^x", names(d), value = TRUE)
  fixed <- stats::as.formula(paste("y ~", paste(xs, collapse = " + ")))
  ir <- fb_from_asreml(fixed = fixed, random = random, data = d)
  ir$priors <- fb_prior(sigma ~ half_normal(2), block)
  ir$prior_scalars <- list(
    fixed_sd = 10,
    vc_sd = 1,
    supplied = c(fixed_sd = TRUE, vc_sd = FALSE)
  )
  ir <- .fb_stan_fa_fill(.fb_stan_cov_fill(ir, d), d)
  program <- as.character(.fb_emit_stan(ir))
  planted <- edit(program)
  if (!identical(edit, identity) && identical(planted, program)) {
    stop("The planted defect left the program unchanged.", call. = FALSE)
  }
  fit <- .fb_stan_sample(
    .fb_stan_compile(planted),
    .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
    seed = 11L,
    chains = 4L,
    iter_warmup = 1000L,
    iter_sampling = 2000L,
    adapt_delta = 0.99
  )
  draws <- posterior::subset_draws(fit$draws(), variable = names(rename))
  posterior::variables(draws) <- unname(rename[posterior::variables(draws)])
  draws
}

.bp_brms <- function(d, prior, random = NULL) {
  xs <- grep("^x", names(d), value = TRUE)
  rhs <- paste(c(xs, if (!is.null(random)) "(1 | g)"), collapse = " + ")
  fit <- suppressMessages(brms::brm(
    stats::as.formula(paste("y ~", rhs)),
    data = d,
    prior = prior +
      brms::set_prior("normal(0, 10)", class = "Intercept") +
      brms::set_prior("normal(0, 2)", class = "sigma"),
    backend = "cmdstanr",
    chains = 4,
    warmup = 1000,
    iter = 3000,
    seed = 11L,
    control = list(adapt_delta = 0.99),
    refresh = 0,
    silent = 2
  ))
  posterior::as_draws(fit)
}

# brms's own program for `prior` on d, with `edit` applied to its text, run
# on the same sampler as the native fit, as a draws object with brms's names.
# Used where brms's horseshoe and flexyBayes's differ by statement, not by
# error: brms puts the slab on b (c2 = scale_slab^2 * hs_slab) and scales
# only the global scale by sigma, flexyBayes puts the slab on b / sigma. The
# edit states brms's slab on b / sigma; every other line is brms's.
.bp_brms_edited <- function(d, prior, edit) {
  xs <- grep("^x", names(d), value = TRUE)
  formula <- stats::as.formula(paste("y ~", paste(xs, collapse = " + ")))
  prior <- prior +
    brms::set_prior("normal(0, 10)", class = "Intercept") +
    brms::set_prior("normal(0, 2)", class = "sigma")
  code <- as.character(brms::make_stancode(formula, data = d, prior = prior))
  edited <- edit(code)
  if (identical(edited, code)) {
    stop("The edit left brms's program unchanged.", call. = FALSE)
  }
  standata <- unclass(brms::make_standata(formula, data = d, prior = prior))
  standata <- standata[setdiff(names(standata), "prior_only")]
  standata$prior_only <- 0L
  fit <- .fb_stan_sample(
    .fb_stan_compile(edited),
    standata,
    seed = 11L,
    chains = 4L,
    iter_warmup = 1000L,
    iter_sampling = 2000L,
    adapt_delta = 0.99
  )
  rename <- c(
    b_Intercept = "b_Intercept",
    stats::setNames(sprintf("b_%s", xs), sprintf("b[%d]", seq_along(xs))),
    sigma = "sigma"
  )
  draws <- posterior::subset_draws(fit$draws(), variable = names(rename))
  posterior::variables(draws) <- unname(rename[posterior::variables(draws)])
  draws
}

# |z| < 4 on the posterior means and an SD ratio in (0.9, 1.1), per named
# parameter; TRUE when every parameter passes.
.bp_agree <- function(native, incumbent, pars) {
  summary_of <- function(x) {
    posterior::summarise_draws(
      posterior::subset_draws(x, variable = pars),
      "mean",
      "sd",
      "mcse_mean"
    )
  }
  a <- summary_of(native)
  b <- summary_of(incumbent)
  z <- (a$mean - b$mean) / sqrt(a$mcse_mean^2 + b$mcse_mean^2)
  ratio <- a$sd / b$sd
  list(
    pass = all(abs(z) < 4) && all(ratio > 0.9 & ratio < 1.1),
    label = paste(pars, round(z, 2), round(ratio, 3), collapse = "; ")
  )
}

test_that("the horseshoe posterior agrees with brms, and a slab scale of 0.5 does not", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- .bp_data()
  K <- 5L
  p0 <- 2
  block <- b(c("x1", "x2", "x3", "x4", "x5")) ~ horseshoe(p0 = p0)
  rename <- c(
    "b[1]" = "b_Intercept",
    stats::setNames(sprintf("b_x%d", 1:K), sprintf("b[%d]", 2:(K + 1L))),
    sigma = "sigma"
  )
  pars <- unname(rename)
  # brms writes `scales_horseshoe(hs_local, hs_global, hs_scale_slab^2 *
  # hs_slab)` with `hs_global ~ student_t(1, 0, hs_scale_global * sigma)`;
  # the slab moves to b / sigma by multiplying c2 by sigma^2.
  slab_on_b_over_sigma <- function(p) {
    sub(
      "hs_scale_slab^2 * hs_slab)",
      "hs_scale_slab^2 * hs_slab * square(sigma))",
      p,
      fixed = TRUE
    )
  }
  incumbent <- .bp_brms_edited(
    d,
    brms::set_prior(
      sprintf(
        "horseshoe(df = 1, par_ratio = %s, df_slab = 4, scale_slab = 2, autoscale = TRUE)",
        format(p0 / (K - p0))
      ),
      class = "b"
    ),
    edit = slab_on_b_over_sigma
  )
  true <- .bp_agree(.bp_native(d, block, rename = rename), incumbent, pars)
  expect_true(true$pass, label = true$label)
  # Planted: the slab scale 2 written as 0.5. A slab of 1 was caught on
  # sigma alone, at |z| 4.6 against 4; 0.5 shrinks the two non-zero
  # coefficients enough to fail on them as well.
  slab_half <- function(p) {
    sub("square(2) * hs_slab_1", "square(0.5) * hs_slab_1", p, fixed = TRUE)
  }
  planted <- .bp_agree(
    .bp_native(d, block, edit = slab_half, rename = rename),
    incumbent,
    pars
  )
  expect_false(planted$pass, label = planted$label)
})

test_that("the R2D2M2 posterior over the block and one id() term agrees with brms, and one without the sd(x) division does not", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  # Predictors at sd 2. brms does not divide by sd(x), so it is fitted on
  # x / sd(x) and its b is compared with the native b * sd(x); the native
  # fit sees the raw x, so its sd(x) division is under test.
  d <- .bp_data(J = 10L, sdx = 2)
  K <- 5L
  xs <- sprintf("x%d", 1:K)
  d_std <- d
  d_std[xs] <- lapply(d[xs], function(x) x / stats::sd(x))
  # The native b * sd(x), under brms's names.
  on_brms_scale <- function(draws) {
    df <- posterior::as_draws_df(draws)
    for (x in xs) {
      df[[paste0("b_", x)]] <- df[[paste0("b_", x)]] * stats::sd(d[[x]])
    }
    posterior::as_draws_array(df)
  }
  block <- b(c("x1", "x2", "x3", "x4", "x5")) ~
    r2d2m2(mean_R2 = 0.5, prec_R2 = 2, cons_D2 = 0.5)
  rename <- c(
    "b[1]" = "b_Intercept",
    stats::setNames(sprintf("b_x%d", 1:K), sprintf("b[%d]", 2:(K + 1L))),
    sigma = "sigma",
    sd_1 = "sd_g__Intercept",
    r2d2_R2_1 = "R2D2_R2"
  )
  pars <- unname(rename)
  incumbent <- .bp_brms(
    d_std,
    brms::set_prior(
      "R2D2(mean_R2 = 0.5, prec_R2 = 2, cons_D2 = 0.5, main = TRUE)",
      class = "b"
    ) +
      brms::set_prior("R2D2()", class = "sd"),
    random = ~g
  )
  true <- .bp_agree(
    on_brms_scale(.bp_native(d, block, random = ~g, rename = rename)),
    incumbent,
    pars
  )
  expect_true(true$pass, label = true$label)
  # Planted: the block's coefficients not divided by sd(x).
  no_sdx <- function(p) sub(" * sigma ./ sdx_1;", " * sigma;", p, fixed = TRUE)
  planted <- .bp_agree(
    on_brms_scale(.bp_native(
      d,
      block,
      random = ~g,
      edit = no_sdx,
      rename = rename
    )),
    incumbent,
    pars
  )
  expect_false(planted$pass, label = planted$label)
})
