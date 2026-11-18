# The point-value gate of the native Stan route (R/stan_reference.R): the
# program's log density against the dense R reference at 20 random points
# on the unconstrained scale, within 1e-8 relative, and the same gate
# failing on a program with a planted defect.

pv_data <- function() {
  set.seed(20261118)
  # Unbalanced, with levels out of alphabetical order, and two grouping
  # terms, so the reference reads each term's own levels and order.
  g <- factor(
    rep(c("k", "b", "x", "a", "m", "c"), times = c(2, 9, 4, 7, 3, 5)),
    levels = c("k", "b", "x", "a", "m", "c")
  )
  n <- length(g)
  d <- data.frame(
    x = stats::rnorm(n),
    f = factor(rep(c("lo", "mid", "hi"), length.out = n)),
    g = g,
    h = factor(rep(c(3, 1, 4, 2), length.out = n))
  )
  d$y <- 1 +
    0.5 * d$x +
    stats::rnorm(nlevels(g), sd = 0.7)[as.integer(g)] +
    stats::rnorm(n, sd = 0.4)
  d
}

pv_ir <- function(d) {
  ir <- fb_from_asreml(fixed = y ~ x + f, random = ~ g + h, data = d)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.6
  ir
}

# The program's log density and the reference at n points, with the
# largest relative difference.
pv_gate <- function(program, ir, d, n = 20L) {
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


# Engine-free -----------------------------------------------------------------

test_that("the reference refuses a point whose length is not the layout's", {
  d <- pv_data()
  ir <- pv_ir(d)
  # 4 fixed effects, sigma, then sd and 6 levels of g, sd and 4 levels of h:
  # 17 values.
  expect_error(
    .fb_stan_reference_log_density(ir, numeric(16), d),
    "has 16 values and the model's layout has 17"
  )
  expect_length(.fb_stan_reference_log_density(ir, numeric(17), d), 1L)
})

test_that("the reference adds the log of each positive parameter as Jacobian", {
  d <- pv_data()
  ir <- pv_ir(d)
  point <- seq(-0.4, 0.45, length.out = 17L)
  with_j <- .fb_stan_reference_log_density(ir, point, d, jacobian = TRUE)
  without <- .fb_stan_reference_log_density(ir, point, d, jacobian = FALSE)
  # sigma, sd of g and sd of h sit at positions 5, 6 and 13.
  expect_equal(with_j - without, sum(point[c(5L, 6L, 13L)]), tolerance = 1e-12)
})


# The gate --------------------------------------------------------------------

test_that("the native log density matches the dense reference at 20 points", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- pv_data()
  ir <- pv_ir(d)
  gate <- pv_gate(.fb_emit_stan(ir), ir, d)
  expect_length(gate$native, 20L)
  expect_true(all(is.finite(gate$reference)))
  expect_lt(gate$max_relative, 1e-8)
})

test_that("the gate fails on a planted defect: the effects scaled by a variance", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- pv_data()
  ir <- pv_ir(d)
  program <- .fb_emit_stan(ir)
  planted <- sub(
    "fb_id_effects(z_1, sd_1)",
    "fb_id_effects(z_1, square(sd_1))",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  gate <- pv_gate(planted, ir, d)
  expect_gt(gate$max_relative, 1e-8)
})

test_that("the gate holds under an fb_prior(): half-normals and flat fixed effects", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  d <- pv_data()
  ir <- pv_ir(d)
  ir$priors <- fb_prior(
    sigma ~ half_normal(0.9),
    sd(group = "g") ~ half_normal(1.7),
    sd(group = "h") ~ half_normal(0.4)
  )
  program <- .fb_emit_stan(ir)
  gate <- pv_gate(program, ir, d)
  expect_lt(gate$max_relative, 1e-8)

  # A half-normal missing its fold to the positive half line is off by
  # log(2) per slot, which the gate sees.
  planted <- sub(" + log2()", "", program, fixed = TRUE)
  expect_false(identical(planted, as.vector(program)))
  expect_gt(pv_gate(planted, ir, d)$max_relative, 1e-8)
})
