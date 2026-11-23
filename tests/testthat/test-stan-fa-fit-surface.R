# The fit surface of an fa term on the native Stan route: the derived draws
# (G, its correlations, the specific SDs and the aligned loadings) computed
# draw by draw from the sampled loadings and specific SDs, kept chain by
# chain; the variance-component table; and the row-by-row methods refused by
# name.

fafs_data <- function() {
  withr::with_seed(11, {
    d <- expand.grid(
      rep = 1:2,
      g = factor(sprintf("g%02d", 1:10)),
      e = factor(sprintf("e%d", 1:5))
    )
    d$y <- stats::rnorm(nrow(d), 3, 1) + stats::rnorm(5)[as.integer(d$e)]
  })
  d
}

# A draws_array of the program's fa parameters, `n_iter` x `n_chain`.
fafs_raw <- function(p, k, n_free, n_iter = 3L, n_chain = 2L, seed = 3) {
  withr::with_seed(seed, {
    vars <- c(
      sprintf("lambda_1[%d]", seq_len(p * k)),
      if (n_free > 0L) sprintf("psi_1[%d]", seq_len(n_free))
    )
    arr <- array(
      stats::rnorm(n_iter * n_chain * length(vars)),
      c(n_iter, n_chain, length(vars)),
      list(NULL, NULL, vars)
    )
    if (n_free > 0L) {
      psi <- vars[startsWith(vars, "psi_")]
      arr[,, psi] <- abs(arr[,, psi])
    }
  })
  posterior::as_draws_array(arr)
}

test_that("each derived draw is computed from the same draw of the loadings", {
  skip_if_not_installed("posterior")
  d <- fafs_data()
  ir <- fb_from_asreml(fixed = y ~ e, random = ~ fa(e, 2):g, data = d)
  p <- 5L
  k <- 2L
  raw <- fafs_raw(p, k, p)
  out <- .fb_stan_fa_derived_draws(ir, raw)
  expect_identical(posterior::nchains(out), 2L)
  expect_identical(posterior::niterations(out), 3L)
  for (ch in 1:2) {
    for (it in 1:3) {
      L <- matrix(raw[it, ch, sprintf("lambda_1[%d]", 1:10)], p, k)
      psi <- as.numeric(raw[it, ch, sprintf("psi_1[%d]", 1:5)])
      G <- tcrossprod(L) + diag(psi^2)
      expect_equal(
        as.numeric(out[it, ch, "var_g__ee3"]),
        G[3, 3],
        tolerance = 1e-12
      )
      expect_equal(
        as.numeric(out[it, ch, "cov_g__ee2__ee4"]),
        G[2, 4],
        tolerance = 1e-12
      )
      expect_equal(
        as.numeric(out[it, ch, "cor_g__ee2__ee4"]),
        G[2, 4] / sqrt(G[2, 2] * G[4, 4]),
        tolerance = 1e-12
      )
      expect_equal(
        as.numeric(out[it, ch, "specific_g__ee5"]),
        psi[[5]],
        tolerance = 1e-12
      )
      # The aligned loadings carry the same common part as the sampled ones.
      La <- matrix(
        as.numeric(out[
          it,
          ch,
          sprintf(
            "loading_g__fa%d_ee%d",
            rep(1:2, each = 5),
            rep(1:5, 2)
          )
        ]),
        p,
        k
      )
      expect_equal(tcrossprod(La), tcrossprod(L), tolerance = 1e-10)
    }
  }
})

test_that("rr() and zero = derive no specific SD where none is sampled", {
  skip_if_not_installed("posterior")
  d <- fafs_data()
  ir <- fb_from_asreml(fixed = y ~ e, random = ~ rr(e, 1):g, data = d)
  out <- .fb_stan_fa_derived_draws(ir, fafs_raw(5L, 1L, 0L))
  expect_false(any(startsWith(posterior::variables(out), "specific_")))
  expect_true("var_g__ee1" %in% posterior::variables(out))

  ir <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ fa(e, 1, zero = "e2"):g,
    data = d
  )
  raw <- fafs_raw(5L, 1L, 4L)
  out <- .fb_stan_fa_derived_draws(ir, raw)
  expect_identical(
    grep("^specific_", posterior::variables(out), value = TRUE),
    sprintf("specific_g__ee%d", c(1, 3, 4, 5))
  )
  # The second sampled SD belongs to the third level.
  expect_equal(
    as.numeric(out[,, "specific_g__ee3"]),
    as.numeric(raw[,, "psi_1[2]"])
  )
  expect_equal(
    as.numeric(out[,, "var_g__ee2"]),
    as.numeric(raw[,, "lambda_1[2]"])^2
  )
})

test_that("a model with no fa term derives nothing", {
  skip_if_not_installed("posterior")
  ir <- fb_from_asreml(fixed = y ~ e, random = ~g, data = fafs_data())
  expect_null(.fb_stan_fa_derived_draws(ir, fafs_raw(5L, 1L, 0L)))
})

test_that("only backend = \"stan\" passes an fa term on to its rank check", {
  d <- fafs_data()
  for (backend in c("inla", "brms", "auto")) {
    err <- tryCatch(
      flexybayes(y ~ e, random = ~ fa(e, 1):g, data = d, backend = backend),
      error = function(e) e
    )
    expect_identical(err$reason_code, "factor_analytic_not_repeatable")
  }
  ir <- fb_from_asreml(fixed = y ~ e, random = ~ fa(e, 1):g, data = d)
  expect_null(.refuse_unrepresentable_structures(ir, "stan"))
  err <- tryCatch(.fb_stan_fa_check(ir), error = function(e) e)
  expect_identical(err$reason_code, "fa_rank_not_validated")
})

test_that("a native fa fit reports G and refuses row-by-row methods by name", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.fa_validation = TRUE
  )
  fit <- suppressMessages(flexybayes(
    y ~ e,
    random = ~ fa(e, 1):g,
    data = fafs_data(),
    backend = "stan",
    chains = 2,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  ))
  expect_s3_class(fit, "flexybayes_stan")
  vc <- fit$extras$variance_comps
  expect_identical(vc$component[[1L]], "sigma")
  expect_true(all(
    c(
      "var_g__ee1",
      "cov_g__ee1__ee2",
      "cor_g__ee1__ee2",
      "specific_g__ee1",
      "loading_g__fa1_ee5"
    ) %in%
      vc$component
  ))
  expect_true(all(vc$estimate[startsWith(vc$component, "var_")] > 0))
  draws <- posterior::as_draws(fit)
  expect_identical(posterior::nchains(draws), 2L)
  expect_true("var_g__ee3" %in% posterior::variables(draws))
  expect_false(any(grepl("^(lambda|psi)_", posterior::variables(draws))))
  for (method in list(fitted, residuals)) {
    err <- tryCatch(method(fit), error = function(e) e)
    expect_identical(err$reason_code, "fa_method_not_available")
  }
})
