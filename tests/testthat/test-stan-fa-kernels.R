# The factor-analytic modules of the native Stan route (fa_core, fa_k1,
# fa_k2 in inst/stan/functions/) against the dense multivariate normal of
# helper-fa-dense.R: 20 parameter points per rank k = 1-4 and for rr(),
# within 1e-8 relative, and a planted defect in the kernel text that the
# same comparison must catch at every point.

fak_tol <- 1e-8

# A program: the three module files, then `body`.
fak_program <- function(body) {
  files <- c("fa_core.stan", "cov_fa_k1.stan", "cov_fa_k2.stan")
  functions <- unlist(lapply(files, function(f) {
    readLines(system.file("stan", "functions", f, package = "flexyBayes"))
  }))
  c("functions {", functions, "}", body)
}

fak_k1_body <- c(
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
  "  vector[T] lp;",
  "  matrix[T, n] llg;",
  "  for (t in 1:T) {",
  "    lp[t] = fa_marg_lpdf(y | mu[t], sig[t], Lam[t], psi[t], env, idx,",
  "                         start, len, wt, kv);",
  "    llg[t] = fa_marg_loglik_gen(y, mu[t], sig[t], Lam[t], psi[t], env,",
  "                                idx, start, len, wt, kv)';",
  "  }",
  "}"
)

fak_k2_body <- c(
  "data {",
  "  int<lower=1> N;",
  "  int<lower=1> n;",
  "  int<lower=1> p;",
  "  int<lower=1> k;",
  "  int<lower=0> np;",
  "  int<lower=1> T;",
  "  vector[N] y;",
  "  array[N] int<lower=1, upper=n> gen;",
  "  array[N] int<lower=1, upper=p> env;",
  "  vector<lower=0>[N] wt;",
  "  int<lower=0, upper=1> use_a;",
  "  matrix[n, n] QK;",
  "  vector[n] dK;",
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
  "  array[T] vector[N] mu;",
  "  array[T] matrix[p, k] Lam;",
  "  array[T] vector[np] psi;",
  "  array[T] vector[N] sig;",
  "}",
  "generated quantities {",
  "  vector[T] lp_a = rep_vector(not_a_number(), T);",
  "  vector[T] lp_b;",
  "  for (t in 1:T) {",
  "    lp_b[t] = fa_k2m_wb_lpdf(y | mu[t], sig[t], Lam[t], psi[t], idx, start,",
  "                             len, m, V, s, wt, H, Q, qstart, Rres);",
  "    if (use_a == 1) {",
  "      lp_a[t] = fa_k2m_eig_lpdf(y | mu[t], sig[t], Lam[t], psi[t], gen, env,",
  "                                QK, dK, wt);",
  "    }",
  "  }",
  "}"
)

# The generated quantities of one fixed-parameter iteration, by name. CmdStan
# writes its output to six significant figures unless told otherwise, which
# alone moves a log density by about 1e-7 relative, so 18 are asked for.
fak_run <- function(model, data) {
  fit <- .fb_stan_sample(
    model,
    data,
    seed = 1L,
    chains = 1L,
    iter_warmup = 0L,
    iter_sampling = 1L,
    fixed_param = TRUE,
    sig_figs = 18L
  )
  draws <- fit$draws(format = "draws_matrix")
  stats::setNames(as.numeric(draws[1L, ]), colnames(draws))
}

fak_pick <- function(values, name, n) {
  unname(values[paste0(name, "[", seq_len(n), "]")])
}

# T parameter points over p environments and N rows. The last four put a
# residual SD of 0.005 in environment 1 and a specific SD of 0.001 in
# environment 2, where a kernel's conditioning is worst.
fak_points <- function(env, p, k, rr, n_point = 20L) {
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

fak_rel <- function(native, dense) {
  max(abs(native - dense) / pmax(abs(dense), 1))
}


# K1 ---------------------------------------------------------------------------

fak_k1_case <- function(k, rr, seed) {
  withr::with_seed(seed, {
    tr <- .fad_trial(seed = seed, p = 5L, n = 9L, k = k)
    pt <- fak_points(tr$env, tr$p, k, rr)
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
    .fad_loglik(
      tr$y,
      q$mu,
      q$sig,
      q$Lam,
      q$psi,
      tr$gen,
      tr$env,
      tr$n,
      tr$wt,
      tr$kv
    )
  })
  list(
    data = data,
    total = vapply(dense, `[[`, numeric(1), "total"),
    per_gen = t(vapply(dense, `[[`, numeric(tr$n), "per_gen"))
  )
}

fak_k1_native <- function(model, case) {
  v <- fak_run(model, case$data)
  n <- case$data$n
  T <- case$data$T
  llg <- matrix(
    unname(v[sprintf(
      "llg[%d,%d]",
      rep(seq_len(T), n),
      rep(seq_len(n), each = T)
    )]),
    T,
    n
  )
  list(total = fak_pick(v, "lp", T), per_gen = llg)
}


# K2 ---------------------------------------------------------------------------

# A complete design (every cell, two replicates, unit weights), on which
# form A applies, or an incomplete one with unequal weights, on which only
# form B does.
fak_k2_case <- function(k, rr, complete, seed) {
  withr::with_seed(seed, {
    n <- 12L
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
    pt <- fak_points(d$env, p, k, rr)
  })
  LK <- t(chol(K))
  ek <- eigen(K, symmetric = TRUE)
  basis <- .fb_fa_k2_basis(d$gen, d$env, d$wt, LK, p)
  use_a <- .fb_fa_k2_form_a(d$gen, d$env, d$wt, n, p)
  data <- c(
    list(
      N = nrow(d),
      n = n,
      p = p,
      k = k,
      np = pt$np,
      T = pt$T,
      y = y,
      gen = d$gen,
      env = d$env,
      wt = d$wt,
      use_a = as.integer(use_a),
      QK = ek$vectors,
      dK = ek$values,
      mu = pt$mu,
      Lam = pt$Lam,
      psi = pt$psi,
      sig = pt$sig
    ),
    basis
  )
  dense <- vapply(
    pt$pts,
    function(q) {
      G <- .fad_G(q$Lam, q$psi)
      S <- G[d$env, d$env] * K[d$gen, d$gen] + diag(q$sig^2 / d$wt, nrow(d))
      .fad_ldmvn(y - q$mu, S)
    },
    numeric(1)
  )
  list(data = data, dense = dense, use_a = use_a)
}


# Engine-free -----------------------------------------------------------------

test_that("the index sets list every row once, by level, then by the key", {
  group <- c(3L, 1L, 3L, 2L, 1L, 3L)
  within <- c(2L, 1L, 1L, 4L, 1L, 2L)
  s <- .fb_fa_index_sets(group, within, 4L)
  expect_identical(sort(s$idx), seq_along(group))
  expect_identical(s$len, c(2L, 1L, 3L, 0L))
  expect_identical(s$idx[s$start[3L] + 0:2], c(3L, 1L, 6L))
  expect_identical(s$idx[s$start[1L] + 0:1], c(2L, 5L))
})

test_that("form A applies only to a complete design with equal cell weights", {
  gen <- rep(1:3, times = 2)
  env <- rep(1:2, each = 3)
  expect_true(.fb_fa_k2_form_a(gen, env, rep(1, 6), 3L, 2L))
  expect_false(.fb_fa_k2_form_a(gen[-6], env[-6], rep(1, 5), 3L, 2L))
  expect_false(.fb_fa_k2_form_a(gen, env, c(1, 1, 2, 1, 1, 1), 3L, 2L))
  # Two rows summing to the weight of one: the cell weights still agree.
  expect_true(.fb_fa_k2_form_a(
    c(gen, 1L),
    c(env, 1L),
    c(0.5, 1, 1, 1, 1, 1, 0.5),
    3L,
    2L
  ))
})

test_that("the form-B basis reproduces each environment's weighted design", {
  case <- fak_k2_case(k = 2L, rr = FALSE, complete = FALSE, seed = 11L)
  b <- case$data
  for (e in seq_len(b$p)) {
    pos <- b$start[e] + seq_len(b$len[e]) - 1L
    j <- seq_len(b$m[e])
    He <- b$H[pos, , drop = FALSE]
    Ve <- b$V[pos, j, drop = FALSE]
    Qe <- b$Q[b$qstart[e] + j - 1L, , drop = FALSE]
    expect_equal(
      Ve %*% (b$s[e, j] * t(Ve)),
      tcrossprod(He),
      tolerance = 1e-10
    )
    expect_equal(
      crossprod(Qe) + b$Rres[e, , ],
      crossprod(He),
      tolerance = 1e-10
    )
  }
})


# Live: the point values ------------------------------------------------------

test_that("K1 matches the dense density at 20 points for k = 1-4 and rr()", {
  skip_on_cran()
  skip_if_no_native_stan()
  model <- .fb_stan_compile(fak_program(fak_k1_body))
  for (k in 1:4) {
    for (rr in c(FALSE, if (k == 2L) TRUE)) {
      case <- fak_k1_case(k, rr, seed = 20261118L + k)
      native <- fak_k1_native(model, case)
      expect_lt(fak_rel(native$total, case$total), fak_tol)
      expect_lt(fak_rel(native$per_gen, case$per_gen), fak_tol)
      expect_equal(rowSums(native$per_gen), native$total, tolerance = 1e-10)
    }
  }
})

test_that("K2 forms A and B match the dense density at 20 points per rank", {
  skip_on_cran()
  skip_if_no_native_stan()
  model <- .fb_stan_compile(fak_program(fak_k2_body))
  for (k in 1:4) {
    for (rr in c(FALSE, if (k == 2L) TRUE)) {
      for (complete in c(TRUE, FALSE)) {
        case <- fak_k2_case(k, rr, complete, seed = 20261218L + k)
        expect_identical(case$use_a, complete)
        v <- fak_run(model, case$data)
        expect_lt(fak_rel(fak_pick(v, "lp_b", 20L), case$dense), fak_tol)
        if (complete) {
          expect_lt(fak_rel(fak_pick(v, "lp_a", 20L), case$dense), fak_tol)
        }
      }
    }
  }
})


# Live: the planted defects ---------------------------------------------------

test_that("the comparison fails on a planted defect in each kernel", {
  skip_on_cran()
  skip_if_no_native_stan()
  # G built with psi in place of psi^2: K1 and form A read G.
  plant_g <- function(code) {
    out <- sub(
      "return add_diag(tcrossprod(Lambda), square(psi));",
      "return add_diag(tcrossprod(Lambda), psi);",
      code,
      fixed = TRUE
    )
    expect_false(identical(out, code))
    out
  }
  # Form B with the specific SD in place of its square in the eigenbasis
  # variances. (Unscaling Rres would not do: Rres is zero up to the dropped
  # eigenvalues whenever the kept eigenvectors span H_e.)
  plant_b <- function(code) {
    out <- sub(
      "dd = square(psi[e]) * s[e, 1:me]' + s2;",
      "dd = psi[e] * s[e, 1:me]' + s2;",
      code,
      fixed = TRUE
    )
    expect_false(identical(out, code))
    out
  }

  k1 <- .fb_stan_compile(plant_g(fak_program(fak_k1_body)))
  case <- fak_k1_case(2L, FALSE, seed = 20261120L)
  native <- fak_k1_native(k1, case)
  expect_gt(min(abs(native$total - case$total) / abs(case$total)), fak_tol)

  k2 <- .fb_stan_compile(plant_b(plant_g(fak_program(fak_k2_body))))
  case <- fak_k2_case(2L, FALSE, complete = TRUE, seed = 20261220L)
  v <- fak_run(k2, case$data)
  for (form in c("lp_a", "lp_b")) {
    native <- fak_pick(v, form, 20L)
    expect_gt(min(abs(native - case$dense) / abs(case$dense)), fak_tol)
  }
})
