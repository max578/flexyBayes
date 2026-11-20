# The SBC simulator of the banded chol(f, k):g module (helper-sbc.R): one
# standard deviation per level of f from the slot of sd_<i>, the band
# entries of U from the slot of lband_<i>, set by row and then by column at
# the positions 0 < a - b <= k of the unit lower triangular U, and effects
# u_<i> = vec(U diag(sd) Z) with Z a w x J standard normal matrix, the level
# of f fastest. The first two SDs, the first two band entries (U[2, 1] and
# the next) and the first two effects are ranked.
sbc_node_chol_banded <- function() {
  list(
    simulate = function(ir, i, design, draw_prior) {
      w <- design$stan_data[[sprintf("W_%d", i)]]
      J <- design$stan_data[[sprintf("J_%d", i)]]
      k <- design$stan_data[[sprintf("B_%d", i)]]
      a <- rep(seq_len(w), times = w)
      b <- rep(seq_len(w), each = w)
      keep <- a > b & a - b <= k
      pairs <- cbind(a[keep], b[keep])
      pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
      sd <- draw_prior(sprintf("sd_%d", i), w)
      band <- draw_prior(sprintf("lband_%d", i), nrow(pairs))
      U <- diag(w)
      U[pairs] <- band
      u <- as.vector(U %*% diag(sd, w) %*% matrix(stats::rnorm(w * J), w, J))
      sd_names <- sprintf("sd_%d[%d]", i, seq_len(w))
      band_names <- sprintf("lband_%d[%d]", i, seq_along(band))
      u_names <- sprintf("u_%d[%d]", i, seq_along(u))
      reported <- stats::setNames(
        band,
        sprintf("U_%d[%d,%d]", i, pairs[, 1L], pairs[, 2L])
      )
      list(
        values = c(
          stats::setNames(sd, sd_names),
          stats::setNames(band, band_names),
          reported,
          stats::setNames(u, u_names)
        ),
        eta = u[design$stan_data[[sprintf("idx_%d", i)]]],
        rank = c(sd_names[1:2], names(reported)[1:2], u_names[1:2])
      )
    },
    eta_draws = function(ir, i, design, draws) {
      idx <- design$stan_data[[sprintf("idx_%d", i)]]
      draws[, sprintf("u_%d[%d]", i, idx), drop = FALSE]
    }
  )
}
