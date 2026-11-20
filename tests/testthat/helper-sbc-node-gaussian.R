# The SBC simulator of the gaussian family module (helper-sbc.R): the
# residual SD from its prior slot and a normal response about the linear
# predictor. The SD is ranked. Under dsum(~ units | f) the program's
# `sigma` holds one SD per level of f, each row reading its level's
# through `sigma_idx`; each SD is drawn from the one sigma slot and ranked.
sbc_node_gaussian <- function() {
  list(
    simulate = function(ir, design, eta, draw_prior) {
      idx <- design$stan_data$sigma_idx
      if (is.null(idx)) {
        sigma <- draw_prior("sigma")
        return(list(
          values = c(sigma = sigma),
          y = stats::rnorm(length(eta), eta, sigma),
          rank = "sigma"
        ))
      }
      sigma <- draw_prior("sigma", design$stan_data$n_sigma)
      names(sigma) <- sprintf("sigma[%d]", seq_along(sigma))
      list(
        values = sigma,
        y = stats::rnorm(length(eta), eta, sigma[idx]),
        rank = names(sigma)
      )
    },
    loglik = function(ir, design, y, eta, draws) {
      idx <- design$stan_data$sigma_idx
      sd <- if (is.null(idx)) {
        draws[, "sigma"]
      } else {
        draws[, sprintf("sigma[%d]", idx), drop = FALSE]
      }
      Y <- matrix(y, nrow = nrow(eta), ncol = length(y), byrow = TRUE)
      rowSums(stats::dnorm(Y, eta, sd, log = TRUE))
    }
  )
}
