# Factor-analytic genotype-by-environment covariance, fa(f, k):g and
# rr(f, k):g: the checks on the term's arguments, the choice of anchor
# levels, the identified covariance of a fit, and the agreement of several
# fits on it.
#
# The INLA emit fixes the loading of factor j to one at its anchor level and
# enters factor j only at the anchor and the levels placed after it. That is
# a reparameterisation of G = Lambda Lambda' + Psi only when the anchors'
# loadings are not zero, so the anchors are chosen from the data, not
# taken from factor-level order.

# .fb_fa_zero_levels(): the levels written in fa(f, k, zero = ), whose
# specific variance is fixed at zero. Strings only, each once.
.fb_fa_zero_levels <- function(expr, fn) {
  if (!"zero" %in% names(expr)) {
    return(character(0))
  }
  written <- paste(deparse(expr), collapse = "")
  refuse <- function(why) {
    stop(.fb_refusal_condition(
      reason_code = "fa_zero_invalid",
      message = paste0("`", written, "`: ", why)
    ))
  }
  if (identical(fn, "rr")) {
    refuse(paste0(
      "rr() has no specific variances to fix at zero. Write ",
      "fa(f, k, zero = ...) to fix some of them."
    ))
  }
  raw <- expr[["zero"]]
  args <- if (is.call(raw) && identical(raw[[1L]], as.name("c"))) {
    as.list(raw)[-1L]
  } else {
    list(raw)
  }
  is_string <- function(a) is.character(a) && length(a) == 1L && !is.na(a)
  vals <- if (length(args) > 0L && all(vapply(args, is_string, TRUE))) {
    unlist(args)
  } else {
    NULL
  }
  if (is.null(vals) || anyDuplicated(vals) > 0L) {
    refuse(paste0(
      "`zero` names levels of the first argument as strings, each once, ",
      "for example zero = c(\"E1\", \"E3\")."
    ))
  }
  vals
}


# .fb_fa_check_zero(): refuse a `zero` level that is not a level of f.
.fb_fa_check_zero <- function(term) {
  unknown <- setdiff(term$zero %||% character(0), term$outer_levels)
  if (length(unknown) == 0L) {
    return(invisible(NULL))
  }
  stop(.fb_refusal_condition(
    reason_code = "fa_zero_invalid",
    message = paste0(
      "fa(",
      term$outer,
      ", ",
      term$k,
      ", zero = ) names ",
      paste0("\"", unknown, "\"", collapse = ", "),
      ", which ",
      if (length(unknown) > 1L) "are not levels" else "is not a level",
      " of ",
      term$outer,
      "."
    )
  ))
}


# .fb_fa_spelling(): the term as it was written, fa(env, k):gen,
# gen:rr(env, k) or fa(env, k):vm(gen, K), without `zero`.
.fb_fa_spelling <- function(term, rr = isTRUE(term$rr)) {
  fa <- paste0(if (rr) "rr" else "fa", "(", term$outer, ", ", term$k, ")")
  inner <- term$inner
  if (identical(term$inner_cov, "vm")) {
    mat <- term$mat
    inner <- paste0(
      "vm(",
      inner,
      if (is.character(mat) && !is.na(mat)) paste0(", ", mat) else "",
      ")"
    )
  }
  if (isFALSE(term$fa_left)) {
    paste0(inner, ":", fa)
  } else {
    paste0(fa, ":", inner)
  }
}


# .fb_fa_check_rank(): refuse a rank k that the p levels of f cannot
# identify.
#
# G has p(p + 1) / 2 distinct entries. fa(f, k) spends pk - k(k - 1) / 2 of
# them on the loadings and one on each specific variance not fixed at zero.
# With every specific variance free the count is Ledermann's bound,
# (p - k)^2 >= p + k (Ledermann 1937). rr() has no specific variances and
# is bounded by k < p only, which .enrich() checks.
.fb_fa_check_rank <- function(term) {
  k <- term$k
  p <- term$n_outer
  if (isTRUE(term$rr) || is.null(k) || is.null(p) || k >= p) {
    return(invisible(NULL))
  }
  n_zero <- length(term$zero %||% character(0))
  slack <- function(k) (p - k)^2 - (p + k) + 2L * n_zero
  if (slack(k) >= 0L) {
    return(invisible(NULL))
  }
  k_all <- seq_len(p - 1L)
  k_max <- max(c(0L, k_all[slack(k_all) >= 0L]))
  stop(.fb_refusal_condition(
    reason_code = "fa_rank_not_identified",
    message = paste0(
      .fb_fa_spelling(term),
      " on ",
      p,
      " levels of ",
      term$outer,
      " has more loadings and specific variances than G has distinct ",
      "entries (the Ledermann bound, (p - k)^2 >= p + k, with one more ",
      "entry for each specific variance fixed at zero), so the split into ",
      "common and specific variance is not identified. ",
      if (k_max >= 1L) {
        paste0("With ", p, " levels fa() takes k <= ", k_max, ". ")
      } else {
        ""
      },
      .fb_fa_spelling(term, rr = TRUE),
      " has no specific variances and needs only k < ",
      p,
      "."
    )
  ))
}


# .fb_fa_levels(): the levels of f in the order the emit enters factors:
# the k anchors first, then the other levels in factor order.
.fb_fa_levels <- function(term, levs) {
  if (is.null(term$fa_order)) {
    return(levs)
  }
  levs[term$fa_order]
}


# .fb_fa_choose_anchors(): set `fa_order` on every fa(f, k):g term.
#
# `response` is the IR's response part, read by .fb_working_response().
.fb_fa_choose_anchors <- function(random_terms, data, response) {
  y <- .fb_working_response(response, data)
  lapply(random_terms, function(term) {
    if (!identical(term$type, "fa_gxe")) {
      return(term)
    }
    term$fa_order <- .fb_fa_anchor_order(term, data, y)
    term
  })
}


# .fb_fa_anchor_order(): a permutation of the levels of f that puts the
# anchors first.
#
# The genotype-by-environment table of cell means gives a moment estimate S
# of G. Its common part is estimated by replacing each diagonal entry with
# the variance the other environments predict, S_ee - 1 / (S^-1)_ee (the
# squared multiple correlation, Guttman 1956, doi:10.1007/BF02289137), so a
# level whose variance is all specific variance or error is not mistaken for
# one that carries the factors. A pivoted Cholesky step then takes the level
# with the largest common variance not yet explained by the earlier anchors.
# NULL, which keeps factor order, when the data give no estimate.
.fb_fa_anchor_order <- function(term, data, y) {
  if (!all(c(term$outer, term$inner) %in% names(data)) || !is.numeric(y)) {
    return(NULL)
  }
  ok <- is.finite(y)
  outer_f <- factor(data[[term$outer]])[ok]
  inner_f <- factor(data[[term$inner]])[ok]
  mat_m <- tapply(y[ok], list(inner_f, outer_f), mean)
  mat_s <- suppressWarnings(stats::cov(mat_m, use = "pairwise.complete.obs"))
  if (anyNA(diag(mat_s))) {
    return(NULL)
  }
  # A pair of environments with fewer than two genotypes in common.
  mat_s[is.na(mat_s)] <- 0

  mat_c <- mat_s
  if (rcond(mat_s) > sqrt(.Machine$double.eps)) {
    diag(mat_c) <- diag(mat_s) - 1 / diag(solve(mat_s))
  }

  s1 <- ncol(mat_c)
  vec_ord <- integer(0)
  for (j1 in seq_len(min(term$k, s1))) {
    vec_d <- diag(mat_c)
    vec_d[vec_ord] <- -Inf
    p1 <- unname(which.max(vec_d))
    vec_ord <- c(vec_ord, p1)
    if (mat_c[p1, p1] > 0) {
      vec_l <- mat_c[, p1] / sqrt(mat_c[p1, p1])
      mat_c <- mat_c - tcrossprod(vec_l)
    }
  }
  c(vec_ord, setdiff(seq_len(s1), vec_ord))
}


# .fb_fa_g(): G = Lambda Lambda' + diag(psi^2) on every posterior draw.
#
# `arr_l` holds the loadings, draws x levels x factors, and `mat_psi` the
# specific SDs, draws x levels, zero for rr() and at the levels in
# zero =. Returns draws x levels x levels, with the level names of `arr_l`.
.fb_fa_g <- function(arr_l, mat_psi) {
  .fb_fa_check_loadings(arr_l)
  s1 <- dim(arr_l)[[1L]]
  p <- dim(arr_l)[[2L]]
  if (!is.numeric(mat_psi) || !is.matrix(mat_psi) || nrow(mat_psi) != s1) {
    stop(
      "The specific SDs must be a matrix with one row for each of the ",
      s1,
      " draws of the loadings.",
      call. = FALSE
    )
  }
  if (ncol(mat_psi) != p) {
    stop(
      "The loadings cover ",
      p,
      " levels and the specific SDs ",
      ncol(mat_psi),
      ".",
      call. = FALSE
    )
  }
  if (!all(is.finite(mat_psi))) {
    stop("The draws carry values that are not finite.", call. = FALSE)
  }

  # Column a + p (b - 1) of each product holds entry (a, b) of every draw,
  # the order array() fills draws x levels x levels in.
  at_a <- rep(seq_len(p), times = p)
  at_b <- rep(seq_len(p), each = p)
  vec_g <- numeric(s1 * p * p)
  for (j1 in seq_len(dim(arr_l)[[3L]])) {
    mat_lj <- matrix(arr_l[, , j1], nrow = s1)
    vec_g <- vec_g + as.vector(mat_lj[, at_a] * mat_lj[, at_b])
  }
  levs <- dimnames(arr_l)[[2L]]
  arr_g <- array(vec_g, c(s1, p, p), list(NULL, levs, levs))
  idx_diag <- cbind(
    rep(seq_len(s1), times = p),
    rep(seq_len(p), each = s1),
    rep(seq_len(p), each = s1)
  )
  arr_g[idx_diag] <- arr_g[idx_diag] + as.vector(mat_psi^2)
  arr_g
}


# .fb_fa_check_loadings(): refuse loadings that are not a finite numeric
# array of draws x levels x factors.
.fb_fa_check_loadings <- function(arr_l) {
  if (!is.numeric(arr_l) || length(dim(arr_l)) != 3L) {
    stop(
      "The loadings must be an array of draws x levels x factors.",
      call. = FALSE
    )
  }
  if (!all(is.finite(arr_l))) {
    stop("The draws carry values that are not finite.", call. = FALSE)
  }
  invisible(NULL)
}


# .fb_fa_rotate(): loadings sampled with no constraint, aligned for
# reporting.
#
# The target is the principal axes of the posterior mean of Lambda Lambda',
# the common part of G: its leading k eigenvectors times the square roots of
# their eigenvalues, factor 1 explaining the most, each column signed so its
# loadings sum to a positive number. That is the rotation ASReml reports.
# The target is invariant, so it does not depend on the orientation any
# draw happens to sit in. Each draw is turned onto it by the orthogonal
# matrix closest in least squares (orthogonal Procrustes: with
# Lambda' T = U D V', R = U V'), which for k = 1 is a sign flip.
#
# `arr_l` is draws x levels x factors. Returned: `L`, the aligned loadings
# in the same shape; `R`, draws x factors x factors, with L = arr_l R draw
# by draw, so scores turn as F R; `target`, levels x factors; and `plt`,
# .fb_fa_plt() of the draws, each column pointing the way the target's does.
.fb_fa_rotate <- function(arr_l) {
  .fb_fa_check_loadings(arr_l)
  s1 <- dim(arr_l)[[1L]]
  p <- dim(arr_l)[[2L]]
  k <- dim(arr_l)[[3L]]
  levs <- dimnames(arr_l)[[2L]]
  nm_f <- paste0("fa", seq_len(k))

  # The target -----------------------------------------------------------
  arr_c <- .fb_fa_g(arr_l, matrix(0, s1, p))
  mat_c <- matrix(colMeans(matrix(arr_c, nrow = s1)), p, p)
  eg <- eigen(mat_c, symmetric = TRUE)
  mat_t <- eg$vectors[, seq_len(k), drop = FALSE] %*%
    diag(sqrt(pmax(eg$values[seq_len(k)], 0)), k)
  sgn <- ifelse(colSums(mat_t) < 0, -1, 1)
  mat_t <- mat_t %*% diag(sgn, k)
  dimnames(mat_t) <- list(levs, nm_f)

  # Each draw turned onto the target ---------------------------------------
  arr_rot <- arr_l
  arr_r <- array(NA_real_, c(s1, k, k), list(NULL, nm_f, nm_f))
  for (i1 in seq_len(s1)) {
    mat_l <- matrix(arr_l[i1, , ], p, k)
    mat_r <- if (k == 1L) {
      matrix(if (sum(mat_l * mat_t) < 0) -1 else 1, 1L, 1L)
    } else {
      sv <- svd(crossprod(mat_l, mat_t))
      sv$u %*% t(sv$v)
    }
    arr_r[i1, , ] <- mat_r
    arr_rot[i1, , ] <- mat_l %*% mat_r
  }

  mat_ref <- .fb_fa_plt(array(mat_t, c(1L, p, k)))[1L, , , drop = TRUE]
  list(
    L = arr_rot,
    R = arr_r,
    target = mat_t,
    plt = .fb_fa_plt(arr_rot, matrix(mat_ref, p, k))
  )
}


# .fb_fa_plt(): ASReml's raw loadings, zero above the diagonal, from each
# draw of loadings sampled with no constraint.
#
# With Lambda_1 the loadings of the first k levels, t(Lambda_1) = Q R and
# Lambda Q is zero above its diagonal: its leading block is t(R), the
# Cholesky factor of Lambda_1 Lambda_1' up to the column signs, and
# Lambda Q Q' Lambda' = Lambda Lambda'. The form depends only on G's common
# part, not on the draw's orientation. ASReml leaves each column's sign to
# its optimiser. Here a column points the way the same column of `mat_ref`
# does, levels x factors, and with no `mat_ref` its own-level loading is
# positive.
.fb_fa_plt <- function(arr_l, mat_ref = NULL) {
  .fb_fa_check_loadings(arr_l)
  s1 <- dim(arr_l)[[1L]]
  p <- dim(arr_l)[[2L]]
  k <- dim(arr_l)[[3L]]
  lead <- seq_len(k)
  zero <- upper.tri(matrix(0, p, k))
  arr_out <- arr_l
  for (i1 in seq_len(s1)) {
    mat_l <- matrix(arr_l[i1, , ], p, k)
    # tol = 0: no column pivoting, so the levels keep their order.
    mat_q <- qr.Q(qr(t(mat_l[lead, , drop = FALSE]), tol = 0))
    mat_p <- mat_l %*% mat_q
    mat_p[zero] <- 0
    sgn <- if (is.null(mat_ref)) {
      sign(diag(mat_p[lead, , drop = FALSE]))
    } else {
      sign(colSums(mat_p * mat_ref))
    }
    sgn[sgn == 0] <- 1
    arr_out[i1, , ] <- mat_p %*% diag(sgn, k)
  }
  arr_out
}


# .fb_fa_identified(): the genetic covariance G and the genetic
# correlations of a fa(f, k):g fit on INLA.
#
# Both are computed on each of `n` joint draws of the hyperparameters
# (fb_variance_draws()) and summarised by their posterior medians, entry by
# entry. G and the correlations do not change when the loadings are rotated
# or change sign. The loadings themselves do. Rows and columns follow the
# level order of f.
.fb_fa_identified <- function(fit, n = 2000L, seed = 1L) {
  is_fa <- vapply(
    fit$fb$random_terms,
    function(t) identical(t$type, "fa_gxe"),
    logical(1L)
  )
  if (!any(is_fa)) {
    stop("`fit` carries no fa(f, k):g term.", call. = FALSE)
  }
  term <- fit$fb$random_terms[[which(is_fa)[[1L]]]]
  levs <- term$outer_levels
  levs_fa <- .fb_fa_levels(term, levs)
  k <- term$k
  s1 <- length(levs)
  dr <- fb_variance_draws(fit, n, seed = seed)

  nm_psi <- paste0("sd_", term$inner, "__", term$outer, levs)
  nm_sf <- paste0("sd_fa", seq_len(k))
  # The loading of factor j at each level: one at its anchor, a draw at the
  # levels after it, zero before it.
  lst_l <- lapply(seq_len(k), function(j1) {
    mat <- matrix(0, nrow(dr), s1, dimnames = list(NULL, levs))
    mat[, levs_fa[[j1]]] <- 1
    for (lev in levs_fa[-seq_len(j1)]) {
      mat[, lev] <- dr[[paste0("fa", j1, "_", term$outer, lev)]]
    }
    mat
  })

  # Each factor's loadings times its SD, so G is Lambda Lambda' + Psi.
  arr_l <- array(0, c(nrow(dr), s1, k))
  for (j1 in seq_len(k)) {
    arr_l[, , j1] <- lst_l[[j1]] * dr[[nm_sf[[j1]]]]
  }
  arr_g <- .fb_fa_g(arr_l, as.matrix(dr[nm_psi]))
  arr_r <- arr_g
  for (i1 in seq_len(nrow(dr))) {
    arr_r[i1, , ] <- stats::cov2cor(arr_g[i1, , ])
  }

  mat_g <- apply(arr_g, c(2L, 3L), stats::median)
  mat_r <- apply(arr_r, c(2L, 3L), stats::median)
  dimnames(mat_g) <- list(levs, levs)
  dimnames(mat_r) <- list(levs, levs)
  list(
    G = mat_g,
    cor = mat_r,
    anchors = levs_fa[seq_len(k)],
    k = k,
    n_draws = nrow(dr)
  )
}


# .fb_fa_agreement(): how far several fits of one fa(f, k):g model are
# apart on the identified covariance.
#
# `fits` is a list of at least two results of .fb_fa_identified() (or any
# lists carrying `G` and `cor` over the same levels). Returned:
#   g_rel    per level, (max - min) / min of the genetic variance G_ee
#   cor_abs  per pair of levels, max - min of the genetic correlation
# and the largest of each. Covariances off the diagonal are compared through
# the correlations, because a covariance near zero has no stable relative
# difference.
.fb_fa_agreement <- function(fits) {
  if (length(fits) < 2L) {
    stop("Agreement needs at least two fits.", call. = FALSE)
  }
  levs <- rownames(fits[[1L]]$G)
  same <- vapply(
    fits,
    function(x) {
      identical(rownames(x$G), levs) && identical(rownames(x$cor), levs)
    },
    logical(1L)
  )
  if (!all(same)) {
    stop(
      "The fits do not cover the same levels in the same order.",
      call. = FALSE
    )
  }
  mat_g <- vapply(fits, function(x) diag(x$G), numeric(length(levs)))
  mat_g <- matrix(mat_g, nrow = length(levs), dimnames = list(levs, NULL))
  g_min <- apply(mat_g, 1L, min)
  g_rel <- (apply(mat_g, 1L, max) - g_min) / g_min

  idx <- which(upper.tri(fits[[1L]]$cor), arr.ind = TRUE)
  nm_pair <- paste0(levs[idx[, 1L]], ":", levs[idx[, 2L]])
  mat_r <- vapply(fits, function(x) x$cor[idx], numeric(nrow(idx)))
  mat_r <- matrix(mat_r, nrow = nrow(idx), dimnames = list(nm_pair, NULL))
  cor_abs <- apply(mat_r, 1L, max) - apply(mat_r, 1L, min)

  list(
    g_rel_max = max(g_rel),
    cor_abs_max = if (length(cor_abs)) max(cor_abs) else 0,
    g_rel = g_rel,
    cor_abs = cor_abs,
    n_fits = length(fits)
  )
}


# Thresholds of the k-fit agreement gate: the largest relative
# spread of a genetic variance and the largest absolute spread of a genetic
# correlation across the k fits.
.FB_FA_GATE_G_REL <- 0.10
.FB_FA_GATE_COR_ABS <- 0.05


# .fb_fa_term(): the first fa(f, k):g term of an IR, or NULL.
.fb_fa_term <- function(fb) {
  for (t in fb$random_terms %||% list()) {
    if (identical(t$type, "fa_gxe")) {
      return(t)
    }
  }
  NULL
}


# .fb_fa_mode_identified(): G and the genetic correlations at an INLA
# fit's joint hyperparameter mode, `inla_fit$mode$theta`.
#
# Read on the coordinates INLA ran on. A standardised response scales every
# entry of G by the same factor, which leaves the relative spreads and the
# correlations the gate compares unchanged.
.fb_fa_mode_identified <- function(inla_fit, term) {
  th <- inla_fit$mode$theta
  levs <- term$outer_levels
  levs_fa <- .fb_fa_levels(term, levs)
  k <- term$k
  sd_of <- function(idx) exp(-th[[paste0("Log precision for ", idx)]] / 2)
  mat_l <- matrix(0, length(levs), k, dimnames = list(levs, NULL))
  vec_sf <- numeric(k)
  for (j1 in seq_len(k)) {
    vec_sf[[j1]] <- sd_of(.fb_inla_fa_index(
      term$outer,
      term$inner,
      j1,
      levs_fa[[j1]]
    ))
    mat_l[levs_fa[[j1]], j1] <- 1
    for (lev in levs_fa[-seq_len(j1)]) {
      idx <- .fb_inla_fa_index(term$outer, term$inner, j1, lev)
      mat_l[lev, j1] <- th[[paste0("Beta_intern for ", idx)]]
    }
  }
  vec_psi <- vapply(
    levs,
    function(lev) sd_of(.fb_inla_fa_specific(term$outer, term$inner, lev)),
    numeric(1L)
  )
  mat_g <- .fb_fa_g(
    array(mat_l %*% diag(vec_sf, k), c(1L, length(levs), k)),
    matrix(vec_psi, 1L)
  )[1L, , ]
  dimnames(mat_g) <- list(levs, levs)
  list(G = mat_g, cor = stats::cov2cor(mat_g))
}


# .fb_fa_gate(): the k-fit agreement record of a fa(f, k):g fit.
#
# `fits` holds the k INLA fits. `agree` is TRUE when both spreads are within
# the thresholds.
.fb_fa_gate <- function(fits, term) {
  agr <- .fb_fa_agreement(lapply(fits, .fb_fa_mode_identified, term = term))
  c(
    agr,
    list(
      g_tol = .FB_FA_GATE_G_REL,
      cor_tol = .FB_FA_GATE_COR_ABS,
      agree = agr$g_rel_max <= .FB_FA_GATE_G_REL &&
        agr$cor_abs_max <= .FB_FA_GATE_COR_ABS
    )
  )
}
