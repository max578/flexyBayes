# The SBC simulator of the gaussian family module (helper-sbc.R): the
# residual SD from its prior slot and a normal response about the linear
# predictor. The SD is ranked.
sbc_node_gaussian <- function() {
  list(
    simulate = function(ir, design, eta, draw_prior) {
      sigma <- draw_prior("sigma")
      list(
        values = c(sigma = sigma),
        y = stats::rnorm(length(eta), eta, sigma),
        rank = "sigma"
      )
    },
    loglik = function(ir, design, y, eta, draws) {
      Y <- matrix(y, nrow = nrow(eta), ncol = length(y), byrow = TRUE)
      rowSums(stats::dnorm(Y, eta, draws[, "sigma"], log = TRUE))
    }
  )
}
