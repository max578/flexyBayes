# A toy engine for the engine-socket test (unit 2.1j). It is pure base R: a
# Gibbs sampler for y ~ x + (1 | g) with a flat prior on the fixed effects
# and weak inverse-gamma priors on the variances. It returns draws under the
# canonical names: (Intercept), the design columns, sigma, sd_<group> and
# r_<group>[<level>]. It draws under the seed it is given and leaves the
# caller's random stream as it found it.

.toy_gibbs <- function(y, X, idx, n_levels, n_draws) {
  n <- length(y)
  p <- ncol(X)
  beta <- rep(0, p)
  u <- rep(0, n_levels)
  s2 <- 1
  su2 <- 1
  XtXi <- solve(crossprod(X))
  out <- matrix(
    NA_real_,
    nrow = n_draws,
    ncol = p + 2L + n_levels
  )
  for (i1 in seq_len(n_draws)) {
    r <- y - u[idx]
    beta <- as.numeric(XtXi %*% crossprod(X, r)) +
      as.numeric(t(chol(s2 * XtXi)) %*% stats::rnorm(p))
    e <- y - as.numeric(X %*% beta)
    prec <- tabulate(idx, n_levels) / s2 + 1 / su2
    mu <- as.numeric(rowsum(e, idx)) / s2 / prec
    u <- stats::rnorm(n_levels, mu, sqrt(1 / prec))
    s2 <- 1 /
      stats::rgamma(
        1L,
        shape = 0.001 + n / 2,
        rate = 0.001 + sum((e - u[idx])^2) / 2
      )
    su2 <- 1 /
      stats::rgamma(
        1L,
        shape = 0.001 + n_levels / 2,
        rate = 0.001 + sum(u^2) / 2
      )
    out[i1, ] <- c(beta, sqrt(s2), sqrt(su2), u)
  }
  out
}

.toy_emit <- function(fb, data, settings) {
  group <- fb$random_terms[[1L]]$var
  f <- flexyBayes:::.fb_to_fixed_only_formula(fb)
  X <- stats::model.matrix(f, data = data)
  g <- factor(data[[group]], levels = fb$random_terms[[1L]]$var_levels)
  list(
    y = data[[all.vars(f)[[1L]]]],
    X = X,
    idx = as.integer(g),
    group = group,
    levels = levels(g)
  )
}

.toy_run <- function(program, data, settings) {
  list(
    program = program,
    mat = flexyBayes:::.fb_with_seed(
      settings$seed %||% 1L,
      .toy_gibbs(
        program$y,
        program$X,
        program$idx,
        length(program$levels),
        n_draws = settings$n_samples %||% 500L
      )
    )
  )
}

.toy_draws <- function(raw) {
  p <- raw$program
  nm <- c(
    colnames(p$X),
    "sigma",
    paste0("sd_", p$group),
    sprintf("r_%s[%s]", p$group, p$levels)
  )
  m <- raw$mat
  colnames(m) <- nm
  posterior::as_draws_array(posterior::as_draws_matrix(m))
}
