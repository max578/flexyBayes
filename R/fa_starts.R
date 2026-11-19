# What the data say about a fa(f, k):g term before a fit: the
# genotype-by-environment cell moments, the scale of the default prior on
# the loadings, and moment starting values for the loadings and specific
# SDs. None of them reads an engine.


# .fb_fa_cell_moments(): per level of `outer`, the cell means of `inner`
# and the moment estimate of the genetic variance.
#
# cell_mean_sd   sample SD (n - 1) of the cell means at that level
# moment_var     var(cell means) - mean over cells of (cell variance / cell
#                count); a cell with one record has no variance and is left
#                out of that mean
# uninformative  TRUE where moment_var is not positive
.fb_fa_cell_moments <- function(data, outer, inner, y) {
  ok <- is.finite(y)
  vec_e <- as.character(data[[outer]])[ok]
  vec_g <- as.character(data[[inner]])[ok]
  vec_y <- y[ok]
  levs <- levels(factor(data[[outer]]))
  rows <- lapply(levs, function(lev) {
    at <- vec_e == lev
    cell_mean <- tapply(vec_y[at], vec_g[at], mean)
    cell_var <- tapply(vec_y[at], vec_g[at], stats::var)
    cell_n <- tapply(vec_y[at], vec_g[at], length)
    moment <- stats::var(cell_mean) - mean(cell_var / cell_n, na.rm = TRUE)
    data.frame(
      level = lev,
      n_inner = length(cell_mean),
      cell_mean_sd = stats::sd(cell_mean),
      moment_var = moment,
      uninformative = !isTRUE(moment > 0),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}


# .fb_fa_loading_scale(): the scale s of the default normal(0, s) prior on
# the loadings, the pooled SD of the cell means within the levels of f,
# sqrt(mean over levels of their variance). `y` is the working response.
.fb_fa_loading_scale <- function(data, term, y) {
  moments <- .fb_fa_cell_moments(data, term$outer, term$inner, y)
  s <- sqrt(mean(moments$cell_mean_sd^2, na.rm = TRUE))
  if (!isTRUE(is.finite(s) && s > 0)) {
    stop(
      "The loading prior of ",
      .fb_fa_spelling(term),
      " is scaled by the SD of the cell means within the levels of ",
      term$outer,
      ", which is ",
      format(s),
      ".",
      call. = FALSE
    )
  }
  s
}


# .fb_fa_moment_start(): starting loadings and specific SDs from the moment
# estimate of G.
#
# S is the covariance over genotypes of the cell means, each diagonal entry
# less the mean sampling variance of a cell mean at that level and kept
# above 5% of itself. The loadings are S's leading k eigenvectors times the
# square roots of their eigenvalues, so they sit on the principal axes
# .fb_fa_rotate() reports, each column summing to a positive number. The
# specific variances are what the loadings leave of S's diagonal, kept above
# 10% of it, and zero for rr() and at the levels in zero =.
#
# Returned: `L`, levels x factors, and `psi`, the specific SDs, both in the
# level order of f. NULL when two levels share fewer than two genotypes, so
# S has no entry for them.
.fb_fa_moment_start <- function(term, data, y) {
  levs <- term$outer_levels
  k <- term$k
  ok <- is.finite(y)
  env <- factor(as.character(data[[term$outer]])[ok], levels = levs)
  gen <- factor(as.character(data[[term$inner]])[ok])
  mat_m <- tapply(y[ok], list(gen, env), mean)
  mat_v <- tapply(y[ok], list(gen, env), stats::var)
  mat_n <- tapply(y[ok], list(gen, env), length)
  mat_s <- stats::cov(mat_m, use = "pairwise.complete.obs")
  if (anyNA(mat_s)) {
    return(NULL)
  }

  # The sampling variance of a cell mean. A level whose cells hold one
  # record each has none to read.
  noise <- colMeans(mat_v / mat_n, na.rm = TRUE)
  noise[!is.finite(noise)] <- 0
  diag(mat_s) <- pmax(diag(mat_s) - noise, 0.05 * diag(mat_s))

  eg <- eigen(mat_s, symmetric = TRUE)
  vec_d <- pmax(eg$values[seq_len(k)], 1e-6 * eg$values[[1L]])
  mat_l <- eg$vectors[, seq_len(k), drop = FALSE] %*% diag(sqrt(vec_d), k)
  mat_l <- mat_l %*% diag(ifelse(colSums(mat_l) < 0, -1, 1), k)
  dimnames(mat_l) <- list(levs, paste0("fa", seq_len(k)))

  psi2 <- pmax(diag(mat_s) - rowSums(mat_l^2), 0.1 * diag(mat_s))
  psi2[isTRUE(term$rr) | levs %in% (term$zero %||% character(0))] <- 0
  list(L = mat_l, psi = stats::setNames(sqrt(psi2), levs))
}
