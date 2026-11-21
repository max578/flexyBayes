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
