# The data design and the two prior configurations of the SBC runs of the
# native Stan nodes (helper-sbc.R), shared by tools/sbc_native.R and
# test-stan-sbc.R. PROTOCOL_2.5_sbc.md in the release review folder states
# them with the pass line.

# The data design: 8 levels of g with 2 rows each and one covariate, held
# fixed across simulations. Few rows per level keep both SD priors
# influential, so a wrong prior shows in the ranks.
sbc_native_data <- function() {
  .fb_with_seed(20261120L, {
    data.frame(
      x = round(stats::rnorm(16L), 3L),
      g = factor(rep(sprintf("g%d", 1:8), each = 2L)),
      y = 0
    )
  })
}

# The two prior forms: the scalar pair (normal fixed effects, lognormal
# SDs) and fb_prior() half-normals, whose flat fixed effects are given a
# normal(0, 1) prior for SBC.
sbc_native_configs <- function() {
  d <- sbc_native_data()
  scalar <- .fb_from_asreml_impl(
    fixed = y ~ x,
    random = ~g,
    data = d,
    prior_fixed_sd = 1,
    prior_vc_sd = 0.5
  )
  half <- scalar
  half$priors <- fb_prior(
    sigma ~ half_normal(1),
    sd(group = "g") ~ half_normal(1)
  )
  list(
    scalar = sbc_config(scalar, d),
    half_normal = sbc_config(half, d, fixed_prior_sd = 1)
  )
}

# The block-prior SBC runs (E1 step 6, plan section 3, ruling D5 (a)). The
# data design: 40 rows, three covariates on different scales (so sd(x)
# matters), 8 levels of g with 5 rows each, and f with uneven level counts
# 4, 8, 12, 16, so a diag(f):g term's scaling constants n_e / N differ
# from 1. Held fixed across simulations.
sbc_block_data <- function() {
  .fb_with_seed(20261127L, {
    data.frame(
      x1 = round(stats::rnorm(40L), 3L),
      x2 = round(stats::rnorm(40L, sd = 3), 3L),
      x3 = round(stats::rnorm(40L, mean = 2, sd = 0.5), 3L),
      f = factor(rep(sprintf("f%d", 1:4), times = c(4L, 8L, 12L, 16L))),
      g = factor(rep(sprintf("g%d", 1:8), times = 5L)),
      y = 0
    )
  })
}

# The five configurations: ridge_reml(), group_ridge() with two groups and
# horseshoe(p0 = 2) with an id() term on g; r2d2m2() Dirichlet with
# cons_D2 = 0.3 and r2d2m2() logistic-normal over id() and diag() terms,
# whose SDs the budget sets. The intercept, outside every block, takes
# normal(0, 1) through a supplied prior_fixed_sd, so every prior is proper.
# The r2d2m2() runs sample at adapt_delta 0.99: at 0.95, 85% to 100% of
# their fits had at least one divergence (S = 400, 2026-11-27).
sbc_block_configs <- function() {
  d <- sbc_block_data()
  make <- function(prior, random, adapt_delta = 0.95) {
    ir <- fb_from_asreml(fixed = y ~ x1 + x2 + x3, random = random, data = d)
    ir$priors <- prior
    ir$prior_scalars <- list(
      fixed_sd = 1,
      vc_sd = 1,
      supplied = c(fixed_sd = TRUE, vc_sd = FALSE)
    )
    sbc_config(
      .fb_stan_fa_fill(.fb_stan_cov_fill(ir, d), d),
      d,
      adapt_delta = adapt_delta
    )
  }
  plain <- function(block) {
    fb_prior(
      sigma ~ half_normal(1),
      sd(group = "g") ~ half_normal(1),
      block
    )
  }
  budget <- function(block) fb_prior(sigma ~ half_normal(1), block)
  list(
    ridge_reml = make(
      plain(b(c("x1", "x2", "x3")) ~ ridge_reml(df = 4, scale = 0.7)),
      ~g
    ),
    group_ridge = make(
      plain(b(c("x1", "x2")) ~ group_ridge(df = 5, scale = 0.5)),
      ~g
    ),
    horseshoe = make(plain(b(c("x1", "x2", "x3")) ~ horseshoe(p0 = 2)), ~g),
    r2d2m2_dirichlet = make(
      budget(b(c("x1", "x2", "x3")) ~ r2d2m2(cons_D2 = 0.3)),
      ~ g + diag(f):g,
      adapt_delta = 0.99
    ),
    r2d2m2_logistic = make(
      budget(
        b(c("x1", "x2", "x3")) ~ r2d2m2(decomposition = "logistic_normal")
      ),
      ~ g + diag(f):g,
      adapt_delta = 0.99
    )
  )
}

# The planted defect of each block configuration: the prior scale on one
# block hyperparameter times 0.25 (plan section 4). Under r2d2m2() it is
# R2's second beta argument: a scale on the Dirichlet's gammas cancels in
# their normalisation, so it could not fail.
sbc_block_plants <- function() {
  list(
    ridge_reml = function(p) sbc_plant_scale(p, "sb_1", 0.25),
    group_ridge = function(p) sbc_plant_scale(p, "sb_1", 0.25),
    horseshoe = function(p) sbc_plant_scale(p, "hs_global_1", 0.25),
    r2d2m2_dirichlet = function(p) sbc_plant_scale(p, "r2d2_R2_1", 0.25),
    r2d2m2_logistic = function(p) sbc_plant_scale(p, "r2d2_R2_1", 0.25)
  )
}
