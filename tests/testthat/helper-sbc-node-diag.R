# The SBC simulator of the diag() covariance module (helper-sbc.R), for
# diag(f):g, idh(f):g and at(f):g: one standard deviation per kept level of
# f, sd_<i>[a], from the term's one prior slot (or, under an r2d2m2()
# budget, the share the fixed part set), and independent effects
# u_<i> = vec(U), U the W x J matrix with U[a, j] = sd_<i>[a] * z, the
# level of f fastest. A row in a kept level of f reads its effect through
# obs_<i> and idx_<i>; a row outside them reads none. Every SD and the
# effects of the first two positions are ranked.
sbc_node_diag <- function() {
  list(
    simulate = function(ir, i, design, draw_prior) {
      sd_name <- sprintf("sd_%d", i)
      W <- design$stan_data[[sprintf("W_%d", i)]]
      J <- design$stan_data[[sprintf("J_%d", i)]]
      sd <- draw_prior(sd_name, W)
      u <- rep(sd, times = J) * stats::rnorm(W * J)
      sd_names <- sprintf("sd_%d[%d]", i, seq_len(W))
      u_names <- sprintf("u_%d[%d]", i, seq_len(W * J))
      eta <- numeric(design$N)
      obs <- design$stan_data[[sprintf("obs_%d", i)]]
      eta[obs] <- u[design$stan_data[[sprintf("idx_%d", i)]]]
      list(
        values = c(stats::setNames(sd, sd_names), stats::setNames(u, u_names)),
        eta = eta,
        rank = c(sd_names, u_names[seq_len(min(2L, W * J))])
      )
    },
    eta_draws = function(ir, i, design, draws) {
      obs <- design$stan_data[[sprintf("obs_%d", i)]]
      idx <- design$stan_data[[sprintf("idx_%d", i)]]
      out <- matrix(0, nrow(draws), design$N)
      out[, obs] <- draws[, sprintf("u_%d[%d]", i, idx), drop = FALSE]
      out
    }
  )
}
