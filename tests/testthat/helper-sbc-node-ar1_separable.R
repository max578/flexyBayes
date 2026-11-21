# The SBC simulator of the separable AR1 x AR1 residual module
# (helper-sbc.R, R/stan_separable.R). Each section's plot residuals are
# drawn on its complete grid as E = L2 Z L1', with Z standard normal and
# L1, L2 the lower Cholesky factors of D1 A1(rho) D1 and D2 A2(rho2) D2, so
# vec(E) has covariance (D1 A1 D1) (x) (D2 A2 D2) with the second factor
# fastest. The SDs and correlations are drawn from their prior slots, the
# rows take their plots' residuals, and the missing plots' values are the
# program's `miss_<i>`. Its log likelihood is the observed rows' marginal
# density, from the dense covariance of their plots. The SDs, correlations
# and the first missing plot are ranked.
sbc_node_ar1_separable <- function() {
  ar1 <- function(rho, n) rho^abs(outer(seq_len(n), seq_len(n), "-"))
  # The covariance of section s's plots, and the plots, at one parameter
  # value.
  section_cov <- function(scale, s, n1, n2, sd, rho, rho2) {
    d1 <- switch(scale, section = rep(sd[[s]], n1), first = sd, rep(1, n1))
    d2 <- if (identical(scale, "second")) sd else rep(1, n2)
    list(
      B1 = diag(d1, n1) %*% ar1(rho[[s]], n1) %*% diag(d1, n1),
      B2 = diag(d2, n2) %*% ar1(rho2[[s]], n2) %*% diag(d2, n2)
    )
  }
  names_of <- function(fmt, i, n) sprintf(fmt, i, seq_len(n))
  list(
    prior_samplers = list(
      fb_uniform = function(n, location, scale) {
        stats::runif(n, location, scale)
      }
    ),
    simulate = function(ir, i, design, draw_prior) {
      sd_data <- design$stan_data
      get <- function(what) sd_data[[sprintf("%s_%d", what, i)]]
      scale <- .fb_stan_sep_scale(ir$random_terms[[i]])
      G <- get("G")
      sd <- draw_prior(sprintf("sd_%d", i), get("S"))
      rho <- draw_prior(sprintf("rho_%d", i), G)
      rho2 <- draw_prior(sprintf("rho2_%d", i), G)
      e <- numeric(get("T"))
      for (s in seq_len(G)) {
        n1 <- get("R1")[[s]]
        n2 <- get("R2")[[s]]
        B <- section_cov(scale, s, n1, n2, sd, rho, rho2)
        E <- t(chol(B$B2)) %*% matrix(stats::rnorm(n1 * n2), n2) %*% chol(B$B1)
        e[get("off")[[s]] + seq_len(n1 * n2)] <- as.vector(E)
      }
      miss <- e[get("miss_cell")]
      values <- c(
        stats::setNames(sd, names_of("sd_%d[%d]", i, length(sd))),
        stats::setNames(rho, names_of("rho_%d[%d]", i, G)),
        stats::setNames(rho2, names_of("rho2_%d[%d]", i, G)),
        stats::setNames(miss, names_of("miss_%d[%d]", i, length(miss)))
      )
      rank <- c(
        names_of("sd_%d[%d]", i, length(sd)),
        names_of("rho_%d[%d]", i, G),
        names_of("rho2_%d[%d]", i, G),
        names_of("miss_%d[%d]", i, min(1L, length(miss)))
      )
      list(values = values, eta = e[get("cell")], rank = rank)
    },
    eta_draws = function(ir, i, design, draws) {
      matrix(0, nrow(draws), design$N)
    },
    loglik = function(ir, i, design, y, eta, draws) {
      sd_data <- design$stan_data
      get <- function(what) sd_data[[sprintf("%s_%d", what, i)]]
      scale <- .fb_stan_sep_scale(ir$random_terms[[i]])
      G <- get("G")
      cell <- get("cell")
      col <- function(fmt, n) draws[, names_of(fmt, i, n), drop = FALSE]
      sd <- col("sd_%d[%d]", get("S"))
      rho <- col("rho_%d[%d]", G)
      rho2 <- col("rho2_%d[%d]", G)
      vapply(
        seq_len(nrow(draws)),
        function(k) {
          r <- y - eta[k, ]
          total <- 0
          for (s in seq_len(G)) {
            n1 <- get("R1")[[s]]
            n2 <- get("R2")[[s]]
            local <- cell - get("off")[[s]]
            rows <- local >= 1L & local <= n1 * n2
            B <- section_cov(scale, s, n1, n2, sd[k, ], rho[k, ], rho2[k, ])
            V <- kronecker(B$B1, B$B2)[local[rows], local[rows], drop = FALSE]
            R <- chol(V)
            z <- backsolve(R, r[rows], transpose = TRUE)
            total <- total -
              0.5 * (sum(rows) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(z^2))
          }
          total
        },
        numeric(1)
      )
    }
  )
}
