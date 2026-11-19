# The composer of a random term's effects (R/stan_compose.R): the factor
# contract, the program line for each pair of factor forms, and the effects
# Stan computes from those lines against the Kronecker form in dense R,
# with a planted transposed factor that the check must catch.

compose_w <- 3L
compose_j <- 4L

# One factor of each form, outer (size w, or 1 when scalar) and inner
# (size J), as Stan factors and as the matching dense R matrices.
compose_factors <- function() {
  set.seed(20261119)
  lower_tri <- function(n) {
    m <- matrix(stats::rnorm(n * n), n)
    m[upper.tri(m)] <- 0
    diag(m) <- abs(diag(m)) + 0.5
    m
  }
  values <- list(
    s_o = 1.3,
    d_o = c(0.4, 1.1, 2.2),
    L_o = lower_tri(compose_w),
    s_i = 0.7,
    d_i = c(0.9, 1.6, 0.3, 1.2),
    L_i = lower_tri(compose_j)
  )
  outer <- list(
    scalar = list(
      stan = .fb_stan_factor("scalar", "1", "s_o"),
      r = matrix(values$s_o)
    ),
    diagonal = list(
      stan = .fb_stan_factor("diagonal", "w", "d_o"),
      r = diag(values$d_o)
    ),
    dense = list(stan = .fb_stan_factor("dense", "w", "L_o"), r = values$L_o),
    identity = list(
      stan = .fb_stan_factor("identity", "w"),
      r = diag(compose_w)
    )
  )
  inner <- list(
    scalar = list(
      stan = .fb_stan_factor("scalar", "J", "s_i"),
      r = values$s_i * diag(compose_j)
    ),
    diagonal = list(
      stan = .fb_stan_factor("diagonal", "J", "d_i"),
      r = diag(values$d_i)
    ),
    dense = list(stan = .fb_stan_factor("dense", "J", "L_i"), r = values$L_i),
    identity = list(
      stan = .fb_stan_factor("identity", "J"),
      r = diag(compose_j)
    )
  )
  list(values = values, outer = outer, inner = inner)
}

# Every outer-by-inner pair, numbered in a fixed order.
compose_pairs <- function() {
  forms <- .FB_STAN_FACTOR_FORMS
  expand.grid(
    outer = forms,
    inner = forms,
    stringsAsFactors = FALSE
  )
}


# Engine-free ----------------------------------------------------------------

test_that("the factor contract refuses a form it does not know or a bad expression", {
  expect_error(.fb_stan_factor("banded", "J", "B"), "should be one of")
  expect_error(
    .fb_stan_factor("identity", "J", "I"),
    "identity factor takes no expression"
  )
  expect_error(
    .fb_stan_factor("dense", "J"),
    "dense factor needs an expression"
  )
  expect_error(
    .fb_stan_compose(
      1L,
      .fb_stan_factor("scalar", "w", "s"),
      .fb_stan_factor("identity", "J")
    ),
    "scalar outer factor has size 1"
  )
})

test_that("a scalar outer factor by the identity is the id() effects", {
  line <- .fb_stan_compose(
    2L,
    .fb_stan_factor("scalar", "1", "sd_2"),
    .fb_stan_factor("identity", "J_2")
  )
  expect_identical(line, "  vector[J_2] u_2 = fb_id_effects(z_2, sd_2);")
})

test_that("a matrix of effects is read column by column, outer level fastest", {
  line <- .fb_stan_compose(
    1L,
    .fb_stan_factor("dense", "w", "L_o"),
    .fb_stan_factor("dense", "J", "L_i")
  )
  expect_identical(
    line,
    "  vector[w * J] u_1 = to_vector(L_o * to_matrix(z_1, w, J) * L_i');"
  )
})

test_that("the reference effects are the Kronecker form", {
  f <- compose_factors()
  z <- seq(-1, 1, length.out = compose_w * compose_j)
  u <- .fb_stan_reference_effects(f$outer$dense$r, f$inner$dense$r, z)
  direct <- f$outer$dense$r %*%
    matrix(z, compose_w, compose_j) %*%
    t(f$inner$dense$r)
  expect_equal(u, as.vector(direct), tolerance = 1e-12)
})


# Stan against the Kronecker form ---------------------------------------------

compose_program <- function(f, pairs) {
  lines <- vapply(
    seq_len(nrow(pairs)),
    function(k) {
      outer <- f$outer[[pairs$outer[[k]]]]$stan
      z <- if (identical(outer$form, "scalar")) "z_short" else "z_long"
      .fb_stan_compose(k, outer, f$inner[[pairs$inner[[k]]]]$stan, z = z)
    },
    character(1)
  )
  id_file <- system.file(
    "stan",
    "functions",
    "cov_id.stan",
    package = "flexyBayes"
  )
  c(
    "functions {",
    paste0("  ", readLines(id_file)),
    "}",
    "data {",
    "  int<lower=1> w;",
    "  int<lower=1> J;",
    "  real s_o;",
    "  vector[w] d_o;",
    "  matrix[w, w] L_o;",
    "  real s_i;",
    "  vector[J] d_i;",
    "  matrix[J, J] L_i;",
    "  vector[J] z_short;",
    "  vector[w * J] z_long;",
    "}",
    "generated quantities {",
    lines,
    "}"
  )
}

compose_max_difference <- function(program, f, pairs) {
  set.seed(7L)
  z_short <- stats::rnorm(compose_j)
  z_long <- stats::rnorm(compose_w * compose_j)
  model <- .fb_stan_compile(program)
  fit <- model$sample(
    data = c(
      list(w = compose_w, J = compose_j, z_short = z_short, z_long = z_long),
      f$values
    ),
    fixed_param = TRUE,
    chains = 1L,
    iter_sampling = 1L,
    # The draws reach R through CmdStan's CSV, six significant figures by
    # default; the comparison needs them all.
    sig_figs = 18L,
    refresh = 0L,
    show_messages = FALSE
  )
  draws <- fit$draws(format = "draws_matrix")
  max(vapply(
    seq_len(nrow(pairs)),
    function(k) {
      outer <- f$outer[[pairs$outer[[k]]]]
      z <- if (identical(outer$stan$form, "scalar")) z_short else z_long
      reference <- .fb_stan_reference_effects(
        outer$r,
        f$inner[[pairs$inner[[k]]]]$r,
        z
      )
      stan <- as.vector(draws[1L, sprintf("u_%d[%d]", k, seq_along(reference))])
      max(abs(stan - reference) / pmax(1, abs(reference)))
    },
    numeric(1)
  ))
}

test_that("every pair of factor forms gives the Kronecker effects in Stan", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  f <- compose_factors()
  pairs <- compose_pairs()
  program <- compose_program(f, pairs)
  expect_lt(compose_max_difference(program, f, pairs), 1e-12)

  # A planted defect: the inner dense factor not transposed.
  planted <- gsub("* L_i')", "* L_i)", program, fixed = TRUE)
  expect_false(identical(planted, program))
  expect_gt(compose_max_difference(planted, f, pairs), 1e-8)
})
