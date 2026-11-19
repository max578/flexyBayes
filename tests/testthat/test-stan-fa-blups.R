# The effects of an fa term on the native Stan route, drawn on demand: the
# conditional means of the K1 and K2 modules (fa_marg_cond_mean,
# fa_k2m_cond_mean) against the dense Gaussian formula of helper-fa-dense.R
# at 20 points per rank k = 1-4 and for rr(), within 1e-8 relative; the
# conditional draws (fa_marg_cond_rng, fa_k2m_cond_rng) against the dense
# conditional mean and covariance; a planted defect per kernel that the mean
# comparison must catch; and the random-effect table of a live fit.

fab_tol <- 1e-8

fab_program <- function(body) {
  files <- c("fa_core.stan", "cov_fa_k1.stan", "cov_fa_k2.stan")
  functions <- unlist(lapply(files, function(f) {
    readLines(system.file("stan", "functions", f, package = "flexyBayes"))
  }))
  c("functions {", functions, "}", body)
}

fab_k1_body <- c(
  "data {",
  "  int<lower=1> N;",
  "  int<lower=1> n;",
  "  int<lower=1> p;",
  "  int<lower=1> k;",
  "  int<lower=0> np;",
  "  int<lower=1> T;",
  "  vector[N] y;",
  "  array[N] int<lower=1, upper=p> env;",
  "  array[N] int<lower=1, upper=N> idx;",
  "  array[n] int<lower=1> start;",
  "  array[n] int<lower=0> len;",
  "  vector<lower=0>[N] wt;",
  "  vector<lower=0>[N] kv;",
  "  array[T] vector[N] mu;",
  "  array[T] matrix[p, k] Lam;",
  "  array[T] vector[np] psi;",
  "  array[T] vector[N] sig;",
  "}",
  "generated quantities {",
  "  array[T] matrix[n, k + p] cm;",
  "  array[T] matrix[n, k + p] cr;",
  "  for (t in 1:T) {",
  "    cm[t] = fa_marg_cond_mean(y, mu[t], sig[t], Lam[t], psi[t], env, idx,",
  "                              start, len, wt, kv);",
  "    cr[t] = fa_marg_cond_rng(y, mu[t], sig[t], Lam[t], psi[t], env, idx,",
  "                             start, len, wt, kv);",
  "  }",
  "}"
)

fab_k2_body <- c(
  "data {",
  "  int<lower=1> N;",
  "  int<lower=1> n;",
  "  int<lower=1> p;",
  "  int<lower=1> k;",
  "  int<lower=0> np;",
  "  int<lower=1> T;",
  "  vector[N] y;",
  "  vector<lower=0>[N] wt;",
  "  array[N] int idx;",
  "  array[p] int start;",
  "  array[p] int len;",
  "  array[p] int m;",
  "  int<lower=1> mmax;",
  "  matrix[N, mmax] V;",
  "  matrix[p, mmax] s;",
  "  matrix[N, n] H;",
  "  int<lower=1> nq;",
  "  matrix[nq, n] Q;",
  "  array[p] int qstart;",
  "  array[p] matrix[n, n] Rres;",
  "  matrix[n, n] LK;",
  "  array[T] vector[N] mu;",
  "  array[T] matrix[p, k] Lam;",
  "  array[T] vector[np] psi;",
  "  array[T] vector[N] sig;",
  "}",
  "generated quantities {",
  "  array[T] matrix[n, k + p] cm;",
  "  array[T] matrix[n, k + p] cr;",
  "  for (t in 1:T) {",
  "    cm[t] = fa_k2m_cond_mean(y, mu[t], sig[t], Lam[t], psi[t], idx, start,",
  "                             len, m, V, s, wt, H, Q, qstart, Rres, LK);",
  "    cr[t] = fa_k2m_cond_rng(y, mu[t], sig[t], Lam[t], psi[t], idx, start,",
  "                            len, m, V, s, wt, H, Q, qstart, Rres, LK);",
  "  }",
  "}"
)

# The draws of one run, as a matrix: iterations x variables.
fab_run <- function(model, data, iterations = 1L) {
  fit <- .fb_stan_sample(
    model,
    data,
    seed = 1L,
    chains = 1L,
    iter_warmup = 0L,
    iter_sampling = as.integer(iterations),
    fixed_param = TRUE,
    sig_figs = 18L
  )
  dm <- posterior::as_draws_matrix(fit$draws())
  matrix(unclass(dm), nrow(dm), dimnames = list(NULL, colnames(dm)))
}

# Matrix `name`[t] (n x c) from the draw in row `row`.
fab_pick <- function(draws, name, t, n, c, row = 1L) {
  cols <- sprintf(
    "%s[%d,%d,%d]",
    name,
    t,
    rep(seq_len(n), c),
    rep(seq_len(c), each = n)
  )
  matrix(draws[row, cols], n, c)
}

# T parameter points; the last four put a residual SD of 0.005 in
# environment 1 and a specific SD of 0.001 in environment 2.
fab_points <- function(env, p, k, rr, n_point = 20L) {
  N <- length(env)
  pts <- lapply(seq_len(n_point), function(t) {
    sig_env <- exp(stats::rnorm(p, log(0.5), 0.6))
    psi <- if (rr) numeric(0) else exp(stats::rnorm(p, log(0.4), 0.6))
    if (t > n_point - 4L) {
      sig_env[1L] <- 0.005
      if (!rr) psi[2L] <- 0.001
    }
    list(
      mu = stats::rnorm(p)[env] + stats::rnorm(N, 0, 0.1),
      Lam = matrix(stats::rnorm(p * k, 0, 0.8), p, k),
      psi = psi,
      sig = sig_env[env]
    )
  })
  list(
    T = n_point,
    np = if (rr) 0L else p,
    pts = pts,
    mu = t(vapply(pts, `[[`, numeric(N), "mu")),
    Lam = aperm(
      array(unlist(lapply(pts, `[[`, "Lam")), c(p, k, n_point)),
      c(3L, 1L, 2L)
    ),
    psi = matrix(
      unlist(lapply(pts, `[[`, "psi")),
      n_point,
      if (rr) 0L else p,
      byrow = TRUE
    ),
    sig = t(vapply(pts, `[[`, numeric(N), "sig"))
  )
}

fab_rel <- function(native, dense) {
  max(abs(native - dense) / pmax(abs(dense), 1))
}

# A K1 case on the trial of helper-fa-dense.R (missing cells, an empty
# genotype, unequal weights, known variances), with its dense means.
fab_k1_case <- function(k, rr, seed, n_point = 20L) {
  withr::with_seed(seed, {
    tr <- .fad_trial(seed = seed, p = 5L, n = 9L, k = k)
    pt <- fab_points(tr$env, tr$p, k, rr, n_point)
  })
  sets <- .fb_fa_index_sets(tr$gen, tr$env, tr$n)
  data <- list(
    N = length(tr$y),
    n = tr$n,
    p = tr$p,
    k = k,
    np = pt$np,
    T = pt$T,
    y = tr$y,
    env = tr$env,
    idx = sets$idx,
    start = sets$start,
    len = sets$len,
    wt = tr$wt,
    kv = tr$kv,
    mu = pt$mu,
    Lam = pt$Lam,
    psi = pt$psi,
    sig = pt$sig
  )
  dense <- lapply(pt$pts, function(q) {
    .fad_cond(
      tr$y,
      q$mu,
      q$sig,
      q$Lam,
      q$psi,
      tr$gen,
      tr$env,
      tr$n,
      tr$wt,
      tr$kv,
      cov_for = 2L
    )
  })
  list(data = data, dense = dense)
}

# A K2 case: a complete design with unit weights, or an incomplete one with
# unequal weights, over a dense relationship matrix K.
fab_k2_case <- function(k, rr, complete, seed, n_point = 20L) {
  withr::with_seed(seed, {
    n <- 10L
    p <- 4L
    d <- expand.grid(rep = 1:2, gen = seq_len(n), env = seq_len(p))
    if (complete) {
      d$wt <- 1
    } else {
      d <- d[stats::runif(nrow(d)) > 0.25, ]
      d$wt <- stats::runif(nrow(d), 0.5, 2)
    }
    d <- d[sample.int(nrow(d)), ]
    M <- matrix(stats::rnorm(n * n), n, n)
    K <- crossprod(M) / n + diag(0.1, n)
    K <- K / mean(diag(K))
    y <- stats::rnorm(nrow(d), 2, 1)
    pt <- fab_points(d$env, p, k, rr, n_point)
  })
  LK <- t(chol(K))
  basis <- .fb_fa_k2_basis(d$gen, d$env, d$wt, LK, p)
  data <- c(
    list(
      N = nrow(d),
      n = n,
      p = p,
      k = k,
      np = pt$np,
      T = pt$T,
      y = y,
      wt = d$wt,
      LK = LK,
      mu = pt$mu,
      Lam = pt$Lam,
      psi = pt$psi,
      sig = pt$sig
    ),
    basis[c(
      "idx",
      "start",
      "len",
      "m",
      "mmax",
      "V",
      "s",
      "H",
      "nq",
      "Q",
      "qstart",
      "Rres"
    )]
  )
  dense <- lapply(pt$pts, function(q) {
    .fad_cond(
      y,
      q$mu,
      q$sig,
      q$Lam,
      q$psi,
      d$gen,
      d$env,
      n,
      d$wt,
      rep(0, nrow(d)),
      cov_for = 2L,
      K = K
    )
  })
  list(data = data, dense = dense)
}

# The largest relative gap of the conditional means over the case's points.
fab_mean_gap <- function(model, case) {
  draws <- fab_run(model, case$data)
  d <- case$data
  max(vapply(
    seq_len(d$T),
    function(t) {
      fab_rel(
        fab_pick(draws, "cm", t, d$n, d$k + d$p),
        case$dense[[t]]$mean
      )
    },
    numeric(1)
  ))
}

# Conditional draws at one point against the dense mean and covariance: the
# largest |z| of the draws' mean over every genotype and column, and of the
# draws' covariance of genotype 2 over its entries, with the covariance's
# standard error sqrt((S_ii S_jj + S_ij^2) / draws) under normality.
fab_draw_z <- function(model, case, draws = 4000L) {
  case$data$T <- 1L
  case$data$mu <- case$data$mu[1L, , drop = FALSE]
  case$data$Lam <- case$data$Lam[1L, , , drop = FALSE]
  case$data$psi <- case$data$psi[1L, , drop = FALSE]
  case$data$sig <- case$data$sig[1L, , drop = FALSE]
  d <- case$data
  dense <- case$dense[[1L]]
  out <- fab_run(model, d, iterations = draws)
  cols <- d$k + d$p
  arr <- vapply(
    seq_len(draws),
    function(r) fab_pick(out, "cr", 1L, d$n, cols, row = r),
    matrix(0, d$n, cols)
  )
  emp_mean <- apply(arr, c(1L, 2L), mean)
  emp_se <- apply(arr, c(1L, 2L), stats::sd) / sqrt(draws)
  Sigma <- dense$cov[["2"]]
  emp_cov <- stats::cov(t(arr[2L, , ]))
  cov_se <- sqrt((tcrossprod(diag(Sigma)) + Sigma^2) / draws)
  live <- emp_se > 1e-10
  list(
    mean = max(abs(emp_mean - dense$mean)[live] / emp_se[live]),
    cov = max(abs(emp_cov - Sigma)[cov_se > 1e-10] / cov_se[cov_se > 1e-10])
  )
}


# Engine-free -----------------------------------------------------------------

fab_data <- function() {
  withr::with_seed(11, {
    d <- expand.grid(
      rep = 1:2,
      g = factor(sprintf("g%02d", 1:8)),
      e = factor(sprintf("e%d", 1:4))
    )
    d$y <- stats::rnorm(nrow(d), 3, 1) + stats::rnorm(4)[as.integer(d$e)]
  })
  d
}

fab_relationship <- function() {
  withr::with_seed(3, {
    M <- matrix(stats::rnorm(64), 8)
  })
  K <- crossprod(M) / 8 + diag(0.1, 8)
  dimnames(K) <- list(sprintf("g%02d", 1:8), sprintf("g%02d", 1:8))
  K
}

test_that("only the program that draws the effects carries them", {
  withr::local_options(flexyBayes.fa_validation = TRUE)
  d <- fab_data()
  ir <- .fb_stan_fa_fill(
    fb_from_asreml(fixed = y ~ e, random = ~ fa(e, 1):g, data = d),
    d
  )
  sampling <- .fb_emit_stan(ir)
  drawing <- .fb_emit_stan(ir, blups = TRUE)
  expect_false(any(grepl("generated quantities", sampling, fixed = TRUE)))
  expect_identical(drawing[seq_along(sampling)], as.character(sampling))
  gq <- drawing[-seq_along(sampling)]
  expect_true(any(grepl("fa_mean_1 = fa_marg_cond_mean(", gq, fixed = TRUE)))
  expect_true(any(grepl("fa_draw_1 = fa_marg_cond_rng(", gq, fixed = TRUE)))
  expect_length(.fb_stan_fa_blup_data(ir, 1L, d), 0L)

  # Form A draws the K2 effects through the form-B data, added to its own.
  K <- fab_relationship()
  ir <- .fb_stan_fa_fill(
    fb_from_asreml(fixed = y ~ e, random = ~ fa(e, 1):vm(g, Km), data = d),
    d,
    list(Km = K)
  )
  expect_identical(ir$random_terms[[1L]]$fa_form, "A")
  sampling <- .fb_emit_stan(ir)
  drawing <- .fb_emit_stan(ir, blups = TRUE)
  expect_false(any(grepl("fa_LK_1", sampling, fixed = TRUE)))
  expect_true(any(grepl(
    "matrix[fa_n_1, fa_n_1] fa_LK_1;",
    drawing,
    fixed = TRUE
  )))
  expect_true(any(grepl("fa_Rres_1;", drawing, fixed = TRUE)))
  extra <- .fb_stan_fa_blup_data(ir, 1L, d)
  expect_true(all(c("fa_LK_1", "fa_Rres_1", "fa_idx_1") %in% names(extra)))
  expect_equal(unname(tcrossprod(extra$fa_LK_1)), unname(K), tolerance = 1e-12)
})

test_that("the effects carry ASReml's coefficient names", {
  d <- fab_data()
  term <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ fa(e, 1):g,
    data = d
  )$random_terms[[1L]]
  expect_identical(
    .fb_stan_fa_coef_names(term, c("e1", "Comp1"), c("g01", "g08")),
    c("fa(e, 1)_e1:g_g01", "fa(e, 1)_Comp1:g_g08")
  )
  term <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ g:rr(e, 1),
    data = d
  )$random_terms[[1L]]
  expect_identical(
    .fb_stan_fa_coef_names(term, "e3", "g02"),
    "g_g02:rr(e, 1)_e3"
  )
  term <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ fa(e, 1):vm(g, Km),
    data = d
  )$random_terms[[1L]]
  expect_identical(
    .fb_stan_fa_coef_names(term, "e4", "g05"),
    "fa(e, 1)_e4:vm(g, Km)_g05"
  )
})


# Live: the point values ------------------------------------------------------

test_that("K1 conditional means match the dense formula at 20 points per rank", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  model <- .fb_stan_compile(fab_program(fab_k1_body))
  for (k in 1:4) {
    for (rr in c(FALSE, if (k == 2L) TRUE)) {
      case <- fab_k1_case(k, rr, seed = 20261119L + k)
      expect_lt(fab_mean_gap(model, case), fab_tol)
    }
  }
})

test_that("K2 conditional means match the dense formula at 20 points per rank", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  model <- .fb_stan_compile(fab_program(fab_k2_body))
  for (k in 1:4) {
    for (rr in c(FALSE, if (k == 2L) TRUE)) {
      for (complete in c(TRUE, FALSE)) {
        case <- fab_k2_case(k, rr, complete, seed = 20261219L + k)
        expect_lt(fab_mean_gap(model, case), fab_tol)
      }
    }
  }
})

test_that("the conditional draws have the dense mean and covariance", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  k1 <- .fb_stan_compile(fab_program(fab_k1_body))
  k2 <- .fb_stan_compile(fab_program(fab_k2_body))
  cases <- list(
    list(k1, fab_k1_case(2L, FALSE, seed = 31L, n_point = 1L)),
    list(k1, fab_k1_case(2L, TRUE, seed = 32L, n_point = 1L)),
    list(k2, fab_k2_case(2L, FALSE, FALSE, seed = 33L, n_point = 1L)),
    list(k2, fab_k2_case(1L, TRUE, FALSE, seed = 34L, n_point = 1L))
  )
  for (cs in cases) {
    z <- fab_draw_z(cs[[1L]], cs[[2L]])
    # About 60 means and 40 covariance entries per case: |z| < 5 holds for
    # all of them with probability above 0.99 when the draws are right.
    expect_lt(z$mean, 5)
    expect_lt(z$cov, 5)
  }
})


# Live: the planted defects ---------------------------------------------------

test_that("the mean comparison fails on a planted defect in each kernel", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  plant <- function(code, from, to) {
    out <- sub(from, to, code, fixed = TRUE)
    expect_false(identical(out, code))
    out
  }
  # K1: the specific part of the effects with psi in place of psi^2.
  k1 <- .fb_stan_compile(plant(
    fab_program(fab_k1_body),
    "um += square(psi) .* za;",
    "um += psi .* za;"
  ))
  case <- fab_k1_case(2L, FALSE, seed = 20261121L)
  expect_gt(fab_mean_gap(k1, case), fab_tol)

  # K2: the Woodbury correction added in place of subtracted.
  k2 <- .fb_stan_compile(plant(
    fab_program(fab_k2_body),
    "Zw[, e] -= Qe' * ((Qe * v) ./ dd) + Rres[e] * v / s2;",
    "Zw[, e] += Qe' * ((Qe * v) ./ dd) + Rres[e] * v / s2;"
  ))
  case <- fab_k2_case(2L, FALSE, FALSE, seed = 20261221L)
  expect_gt(fab_mean_gap(k2, case), fab_tol)
})


# Live: a fit -----------------------------------------------------------------

# The dense conditional effects at draw s of a native fit with one fa term
# and no other random term.
fab_dense_at_draw <- function(fit, s, K = NULL) {
  ir <- .fb_stan_fa_fit_ir(fit)
  term <- ir$random_terms[[1L]]
  d <- fit$data
  raw <- posterior::as_draws_matrix(fit$stan$draws())
  X <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))$X
  p <- length(term$outer_levels)
  k <- as.integer(term$k)
  n <- length(term$inner_levels)
  b <- as.numeric(raw[s, sprintf("b[%d]", seq_len(ncol(X)))])
  L <- matrix(as.numeric(raw[s, sprintf("lambda_1[%d]", seq_len(p * k))]), p, k)
  psi <- if (isTRUE(term$rr)) {
    numeric(0)
  } else {
    as.numeric(raw[s, sprintf("psi_1[%d]", seq_len(p))])
  }
  .fad_cond(
    d$y,
    drop(X %*% b),
    rep(as.numeric(raw[s, "sigma"]), nrow(d)),
    L,
    psi,
    match(as.character(d[[term$inner]]), term$inner_levels),
    match(as.character(d[[term$outer]]), term$outer_levels),
    n,
    rep(1, nrow(d)),
    rep(0, nrow(d)),
    K = K %||% diag(n)
  )$mean[, k + seq_len(p)]
}

fab_fit <- function(random, data, known_matrices = NULL) {
  suppressWarnings(suppressMessages(flexybayes(
    y ~ e,
    random = random,
    data = data,
    known_matrices = known_matrices,
    backend = "stan",
    chains = 2,
    warmup = 200,
    n_samples = 200,
    seed = 7L,
    verbose = FALSE
  )))
}

test_that("a native fa fit reports its effects under ASReml's names", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.fa_validation = TRUE
  )
  d <- fab_data()
  fit <- fab_fit(~ rr(e, 2):g, d)
  tab <- coef(fit, what = "random")[["rr(e, 2):g"]]
  expect_identical(nrow(tab), 8L * (4L + 2L))
  expect_identical(rownames(tab)[[1L]], "rr(e, 2)_e1:g_g01")
  expect_identical(rownames(tab)[[nrow(tab)]], "rr(e, 2)_Comp2:g_g08")
  expect_identical(tab$level[[1L]], "e1:g01")
  expect_true(all(tab$conf.low < tab$estimate & tab$estimate < tab$conf.high))

  # Each draw's effects are the dense conditional means at that draw.
  eff <- .fb_stan_fa_effects(fit)
  for (s in c(1L, 150L, 400L)) {
    expect_lt(
      fab_rel(eff$u_mean[s, , ], fab_dense_at_draw(fit, s)),
      fab_tol
    )
  }
  # rr() has no specific part, so the turned scores times the reported
  # loadings give the effects back, draw by draw.
  loads <- posterior::as_draws_matrix(posterior::as_draws(fit))
  for (s in c(1L, 400L)) {
    L <- matrix(
      as.numeric(loads[
        s,
        sprintf(
          "loading_g__fa%d_ee%d",
          rep(1:2, each = 4),
          rep(1:4, 2)
        )
      ]),
      4L,
      2L
    )
    expect_equal(
      eff$f_mean[s, , ] %*% t(L),
      eff$u_mean[s, , ],
      tolerance = 1e-8
    )
  }
  # The estimate averages the conditional means.
  expect_equal(
    tab$estimate[seq_len(32L)],
    as.numeric(colMeans(matrix(eff$u_mean, dim(eff$u_mean)[[1L]]))),
    tolerance = 1e-12
  )

  # One run per fit and seed: a second call reads the session's copy, and a
  # fresh run under the same seed draws the same values.
  expect_identical(.fb_stan_fa_effects(fit), eff)
  again <- .fb_stan_fa_effects_run(fit)
  expect_identical(again$u_draw, eff$u_draw)
})

test_that("a K2 fit's effects match the dense formula in both forms", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("posterior")
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.fa_validation = TRUE
  )
  K <- fab_relationship()
  complete <- fab_data()
  withr::with_seed(5, {
    incomplete <- complete[stats::runif(nrow(complete)) > 0.25, ]
  })
  for (data in list(complete, incomplete)) {
    fit <- fab_fit(~ fa(e, 1):vm(g, Km), data, list(Km = K))
    form <- .fb_stan_fa_fit_ir(fit)$random_terms[[1L]]$fa_form
    expect_identical(form, if (nrow(data) == nrow(complete)) "A" else "B")
    tab <- coef(fit, what = "random")[["fa(e, 1):vm(g, Km)"]]
    expect_identical(rownames(tab)[[1L]], "fa(e, 1)_e1:vm(g, Km)_g01")
    eff <- .fb_stan_fa_effects(fit)
    for (s in c(1L, 400L)) {
      expect_lt(
        fab_rel(eff$u_mean[s, , ], fab_dense_at_draw(fit, s, K)),
        fab_tol
      )
    }
  }
})
