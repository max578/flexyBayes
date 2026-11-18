# stan_fa.R, the data of the factor-analytic modules of the native Stan
# route.
#
# Module fa_k1 (inst/stan/functions/cov_fa_k1.stan) reads the rows of each
# genotype through index sets. Module fa_k2 reads them in one of two forms:
# form A, the eigenbasis of the relationship matrix K, when every genotype
# is observed in every environment with the same summed weight per
# environment; form B, a per-environment eigenbasis of the weighted design,
# for any design. The functions below build those inputs from level numbers,
# weights and K, and decide which form applies.

# Eigenvalues of a form-B block below this fraction of the block's largest
# are dropped: their directions carry the residual variance alone.
.FB_FA_K2_TOL_EIG <- 1e-10

#' The rows of each level, as the fa modules read them
#'
#' The rows of level g are `idx[start[g]:(start[g] + len[g] - 1)]`. Within a
#' level the rows are taken in `within` order, then in row order, so two
#' levels observed in the same environments read their rows in the same
#' order. A level with no rows has `len` 0, and its `start` is never read.
#'
#' @param group The level number of each row, in any row order.
#' @param within The secondary sort key of each row.
#' @param n The number of levels of `group`.
#' @return A list of integer vectors: `idx`, `start` and `len`.
#' @noRd
#' @keywords internal
.fb_fa_index_sets <- function(group, within, n) {
  idx <- order(group, within, seq_along(group))
  len <- tabulate(group, nbins = n)
  start <- cumsum(c(1L, len[-n]))
  list(
    idx = as.integer(idx),
    start = as.integer(start),
    len = as.integer(len)
  )
}


#' Whether form A of module fa_k2 applies
#'
#' Form A needs every genotype-by-environment cell observed and the summed
#' weight of the cells of an environment equal across genotypes. It is the
#' condition `fa_k2m_eig_check()` enforces in the program, decided here so
#' that the program never meets data it would reject.
#'
#' @param gen,env The genotype and environment number of each row.
#' @param wt The weight of each row.
#' @param n,p The numbers of genotypes and environments.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_fa_k2_form_a <- function(gen, env, wt, n, p) {
  w <- matrix(0, n, p)
  for (i in seq_along(gen)) {
    w[gen[i], env[i]] <- w[gen[i], env[i]] + wt[i]
  }
  if (any(w <= 0)) {
    return(FALSE)
  }
  all(abs(sweep(w, 2L, w[1L, ])) <= 1e-12 * rep(w[1L, ], each = n))
}


#' The data of form B of module fa_k2
#'
#' For environment e, with H_e the rows' `sqrt(wt)` times their genotype's
#' row of `LK` (`LK %*% t(LK)` = K), the eigenbasis
#' `H_e %*% t(H_e)` = `V_e diag(s_e) t(V_e)` keeps the eigenvalues above
#' `.FB_FA_K2_TOL_EIG` times the largest; `Q_e` = `t(V_e) %*% H_e` and
#' `Rres_e` = `t(H_e) %*% H_e - t(Q_e) %*% Q_e`, symmetrised.
#'
#' @param gen,env The genotype and environment number of each row.
#' @param wt The weight of each row.
#' @param LK A lower Cholesky factor of K, genotypes in level order.
#' @param p The number of environments.
#' @return A list named as the arguments of `fa_k2m_wb_lpdf()`: `idx`,
#'   `start`, `len` (the rows of each environment), `m`, `V`, `s`, `H`,
#'   `Q`, `qstart` and `Rres` (an array, environment first), with `mmax`
#'   and `nq`, the sizes the program declares.
#' @noRd
#' @keywords internal
.fb_fa_k2_basis <- function(gen, env, wt, LK, p) {
  n <- ncol(LK)
  N <- length(gen)
  sets <- .fb_fa_index_sets(env, seq_len(N), p)

  # One eigenbasis per environment ----------------------------------------
  blocks <- lapply(seq_len(p), function(e) {
    if (sets$len[e] == 0L) {
      return(list(V = matrix(0, 0L, 0L), s = numeric(0), H = matrix(0, 0L, n)))
    }
    rows <- sets$idx[sets$start[e] + seq_len(sets$len[e]) - 1L]
    H <- sqrt(wt[rows]) * LK[gen[rows], , drop = FALSE]
    ed <- eigen(tcrossprod(H), symmetric = TRUE)
    keep <- ed$values > .FB_FA_K2_TOL_EIG * max(ed$values)
    list(
      V = ed$vectors[, keep, drop = FALSE],
      s = ed$values[keep],
      H = H
    )
  })
  m <- vapply(blocks, function(b) length(b$s), integer(1))
  mmax <- max(1L, m)
  nq <- max(1L, sum(m))

  # Stacked as the program declares them ------------------------------------
  V <- matrix(0, N, mmax)
  s <- matrix(0, p, mmax)
  H <- matrix(0, N, n)
  Q <- matrix(0, nq, n)
  Rres <- array(0, c(p, n, n))
  qstart <- as.integer(cumsum(c(1L, m[-p])))
  for (e in seq_len(p)) {
    if (m[e] == 0L) {
      next
    }
    pos <- sets$start[e] + seq_len(sets$len[e]) - 1L
    b <- blocks[[e]]
    q <- crossprod(b$V, b$H)
    r <- crossprod(b$H) - crossprod(q)
    V[pos, seq_len(m[e])] <- b$V
    s[e, seq_len(m[e])] <- b$s
    H[pos, ] <- b$H
    Q[qstart[e] + seq_len(m[e]) - 1L, ] <- q
    Rres[e, , ] <- 0.5 * (r + t(r))
  }
  list(
    idx = sets$idx,
    start = sets$start,
    len = sets$len,
    m = m,
    mmax = mmax,
    V = V,
    s = s,
    H = H,
    nq = nq,
    Q = Q,
    qstart = qstart,
    Rres = Rres
  )
}
