# The SBC simulator of the us() covariance module (helper-sbc.R), which
# lowers us(f):g, corgh(f):g and the full-order chol(f):g: one standard
# deviation per level of f from the slot of sd_<i>, a correlation matrix
# Omega from LKJ with the shape the slot of Lcorr_<i> states (drawn by the
# C-vine method of Lewandowski, Kurowicka and Joe, 2009), and effects
# u_<i> = vec(L Z) with L the lower Cholesky factor of
# G = diag(sd) Omega diag(sd) and Z a w x J standard normal matrix, the
# level of f fastest. The first two SDs, the first correlation (or, for
# chol(), U[2, 1] and D[1] of G = U D U') and the first two effects are
# ranked.

# A correlation matrix of dimension d drawn from LKJ(eta).
sbc_rlkj <- function(d, eta) {
  beta <- eta + (d - 1) / 2
  partial <- matrix(0, d, d)
  omega <- diag(d)
  for (k in seq_len(d - 1L)) {
    beta <- beta - 1 / 2
    for (i in (k + 1L):d) {
      partial[k, i] <- 2 * stats::rbeta(1L, beta, beta) - 1
      p <- partial[k, i]
      for (l in rev(seq_len(k - 1L))) {
        p <- p *
          sqrt((1 - partial[l, i]^2) * (1 - partial[l, k]^2)) +
          partial[l, i] * partial[l, k]
      }
      omega[k, i] <- p
      omega[i, k] <- p
    }
  }
  omega
}

sbc_node_us <- function() {
  list(
    prior_samplers = list(
      # Draws one correlation matrix; the node reads its shape from scale.
      fb_lkj_corr_cholesky = function(n, location, scale) scale
    ),
    simulate = function(ir, i, design, draw_prior) {
      w <- design$stan_data[[sprintf("W_%d", i)]]
      J <- design$stan_data[[sprintf("J_%d", i)]]
      sd <- draw_prior(sprintf("sd_%d", i), w)
      omega <- sbc_rlkj(w, draw_prior(sprintf("Lcorr_%d", i)))
      G <- diag(sd, w) %*% omega %*% diag(sd, w)
      L <- t(chol(G))
      u <- as.vector(L %*% matrix(stats::rnorm(w * J), w, J))
      sd_names <- sprintf("sd_%d[%d]", i, seq_len(w))
      u_names <- sprintf("u_%d[%d]", i, seq_along(u))
      reported <- if (identical(ir$random_terms[[i]]$param, "chol")) {
        c(
          stats::setNames(L[2L, 1L] / L[1L, 1L], sprintf("U_%d[2,1]", i)),
          stats::setNames(L[1L, 1L]^2, sprintf("D_%d[1]", i))
        )
      } else {
        stats::setNames(omega[2L, 1L], sprintf("Omega_%d[2,1]", i))
      }
      list(
        values = c(
          stats::setNames(sd, sd_names),
          reported,
          stats::setNames(u, u_names)
        ),
        eta = u[design$stan_data[[sprintf("idx_%d", i)]]],
        rank = c(sd_names[1:2], names(reported), u_names[1:2])
      )
    },
    eta_draws = function(ir, i, design, draws) {
      idx <- design$stan_data[[sprintf("idx_%d", i)]]
      draws[, sprintf("u_%d[%d]", i, idx), drop = FALSE]
    }
  )
}
