# Dense reference formulas for the factor-analytic model, the oracle for the
# fa modules of the native Stan route (inst/stan/functions/cov_fa_*.stan).
#
# Written from the model definition, independently of the Stan kernel and of
# the package's per-genotype algebra: every covariance is a full matrix over
# all rows, with no per-genotype factorisation and no index sets.
#
#   u_ge = sum_j Lambda[e, j] f_gj + delta_ge,   G = Lambda Lambda' + diag(psi^2)
#   y_i  = mu_i + u_{gen_i, env_i} + e_i,       Var(e_i) = sigma_i^2 / wt_i + kv_i
#
# Cells are ordered environment-major, c = (e - 1) * n + g, so the cell vector
# is vec(U) of the n x p matrix U, and Cov(vec(U)) = G (x) I_n.

.fad_G <- function(Lambda, psi) {
  G <- tcrossprod(Lambda)
  if (length(psi) > 0L) {
    G <- G + diag(psi^2, nrow(Lambda))
  }
  G
}

# Row-to-cell incidence matrix, N x (n * p).
.fad_Z <- function(gen, env, n, p) {
  Z <- matrix(0, length(gen), n * p)
  Z[cbind(seq_along(gen), (env - 1L) * n + gen)] <- 1
  Z
}

# log N(x | 0, V), by a Cholesky factor of the full matrix.
.fad_ldmvn <- function(x, V) {
  R <- chol(V)
  z <- backsolve(R, x, transpose = TRUE)
  -0.5 * (length(x) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(z^2))
}

.fad_V <- function(Lambda, psi, sigma, wt, kv, gen, env, n) {
  Z <- .fad_Z(gen, env, n, nrow(Lambda))
  Z %*%
    kronecker(.fad_G(Lambda, psi), diag(n)) %*%
    t(Z) +
    diag(sigma^2 / wt + kv, length(gen))
}

# The log density of each genotype's rows (marginal sub-blocks of V), and the
# total.
.fad_loglik <- function(y, mu, sigma, Lambda, psi, gen, env, n, wt, kv) {
  V <- .fad_V(Lambda, psi, sigma, wt, kv, gen, env, n)
  r <- y - mu
  per_gen <- vapply(
    seq_len(n),
    function(g) {
      i <- which(gen == g)
      if (length(i) == 0L) {
        return(0)
      }
      .fad_ldmvn(r[i], V[i, i, drop = FALSE])
    },
    numeric(1)
  )
  list(total = .fad_ldmvn(r, V), per_gen = per_gen)
}

# Conditional means of (vec(F), vec(U)) given y by the full Gaussian formula,
# n x (k + p) (scores, then effects), and the joint conditional covariance of
# genotype g's (f_g, u_g) for the genotypes asked for. K is the genotypes'
# relationship matrix: Cov(vec(F)) = I_k (x) K and Cov(vec(U)) = G (x) K
# (the identity for K1).
.fad_cond <- function(
  y,
  mu,
  sigma,
  Lambda,
  psi,
  gen,
  env,
  n,
  wt,
  kv,
  cov_for = integer(0),
  K = diag(n)
) {
  p <- nrow(Lambda)
  k <- ncol(Lambda)
  G <- .fad_G(Lambda, psi)
  Z <- .fad_Z(gen, env, n, p)
  V <- Z %*%
    kronecker(G, K) %*%
    t(Z) +
    diag(sigma^2 / wt + kv, length(gen))
  C_fy <- kronecker(t(Lambda), K) %*% t(Z)
  C_uy <- kronecker(G, K) %*% t(Z)
  a <- solve(V, y - mu)
  mean <- cbind(matrix(C_fy %*% a, n, k), matrix(C_uy %*% a, n, p))
  cov <- list()
  for (g in cov_for) {
    jf <- (seq_len(k) - 1L) * n + g
    ju <- (seq_len(p) - 1L) * n + g
    Cx_y <- rbind(C_fy[jf, , drop = FALSE], C_uy[ju, , drop = FALSE])
    prior <- K[g, g] * rbind(cbind(diag(k), t(Lambda)), cbind(Lambda, G))
    cov[[as.character(g)]] <- prior - Cx_y %*% solve(V, t(Cx_y))
  }
  list(mean = mean, cov = cov)
}

# A small trial with every complication the kernel's index sets must handle:
# rows in random order, genotype-by-environment cells missing, one genotype
# level with no rows at all, replicates, unequal weights, a known variance on
# some rows and one residual SD per environment.
.fad_trial <- function(seed = 7L, p = 4L, n = 9L, k = 2L) {
  set.seed(seed)
  d <- expand.grid(rep = 1:2, g = seq_len(n), e = seq_len(p))
  keep <- stats::runif(nrow(d)) > 0.2 & d$g != n
  d <- d[keep, ]
  d <- d[sample.int(nrow(d)), ]
  N <- nrow(d)
  list(
    gen = d$g,
    env = d$e,
    n = n,
    p = p,
    k = k,
    y = stats::rnorm(N, 3, 1.5),
    mu = stats::rnorm(N, 3, 0.3),
    Lambda = matrix(stats::rnorm(p * k, 0, 0.8), p, k),
    psi = stats::runif(p, 0.2, 0.7),
    sig_env = stats::runif(p, 0.5, 1.1),
    wt = stats::runif(N, 0.5, 2),
    kv = ifelse(stats::runif(N) < 0.3, stats::runif(N, 0, 0.2), 0)
  )
}
