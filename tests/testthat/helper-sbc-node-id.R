# The SBC simulator of the id() covariance module (helper-sbc.R): one
# standard deviation sd_<i> from its prior slot, independent effects
# u_<i>[j] = sd_<i> * z_j with z_j standard normal, one per level, reaching
# the rows through the level index idx_<i>. The SD and the effects of the
# first two levels are ranked.
sbc_node_id <- function() {
  list(
    simulate = function(ir, i, design, draw_prior) {
      sd_name <- sprintf("sd_%d", i)
      n_levels <- design$stan_data[[sprintf("J_%d", i)]]
      sd <- draw_prior(sd_name)
      u <- sd * stats::rnorm(n_levels)
      u_names <- sprintf("u_%d[%d]", i, seq_len(n_levels))
      list(
        values = c(stats::setNames(sd, sd_name), stats::setNames(u, u_names)),
        eta = u[design$stan_data[[sprintf("idx_%d", i)]]],
        rank = c(sd_name, u_names[seq_len(min(2L, n_levels))])
      )
    },
    eta_draws = function(ir, i, design, draws) {
      idx <- design$stan_data[[sprintf("idx_%d", i)]]
      draws[, sprintf("u_%d[%d]", i, idx), drop = FALSE]
    }
  )
}
