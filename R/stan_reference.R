# stan_reference.R, the dense R log density of a native Stan program.
#
# The point-value gate compares the log density a native program computes
# with this one at points on the unconstrained scale. The reference is
# composed from each module's `reference_layout()` and
# `reference_density()` (R/emit_stan.R), which are written from the model
# with base R densities and a dense design, so they share no code with the
# Stan text. The parameters are read in the program's declaration order:
# fixed effects, then the family, then the random terms in IR order.

#' The reference parts of a model, in declaration order
#'
#' @param ir An `fb_terms` object.
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A list of parts, each with `kind`, `module` (the manifest entry,
#'   `NULL` for the fixed effects), `i` and `layout`.
#' @noRd
#' @keywords internal
.fb_stan_reference_parts <- function(ir, data) {
  plan <- .fb_stan_lowering_plan(ir)
  modules <- .fb_stan_modules()
  family <- modules[[plan$family]]
  fixed <- list(
    kind = "fixed",
    module = NULL,
    i = NULL,
    layout = list(b = list(size = ncol(data$X), lower = -Inf))
  )
  terms <- lapply(seq_along(plan$terms), function(i) {
    module <- modules[[plan$terms[[i]]]]
    list(
      kind = "covariance",
      module = module,
      i = i,
      layout = module$reference_layout(ir, i, data)
    )
  })
  c(
    list(
      fixed,
      list(
        kind = "family",
        module = family,
        i = NULL,
        layout = family$reference_layout(ir, NULL, data)
      )
    ),
    terms
  )
}


#' The dense R log density of a native Stan program
#'
#' Each point is split by the parts' layouts and each parameter is
#' constrained as Stan constrains it ([.fb_stan_reference_constrain()]).
#'
#' @param fb An `fb_terms` object.
#' @param points A numeric vector, one point on the unconstrained scale, or
#'   a matrix with one point per row.
#' @param data The analysis data, as the missing-response layer left it.
#' @param jacobian `TRUE` to include the Jacobian of the constraining
#'   transform, as Stan's `log_prob(jacobian = TRUE)` does.
#' @return A numeric vector, one log density per point.
#' @noRd
#' @keywords internal
.fb_stan_reference_log_density <- function(fb, points, data, jacobian = TRUE) {
  fb <- .fb_stan_cov_fill(fb, data)
  design <- fb_fixed_design(.fb_to_fixed_only_formula(fb), data)
  X <- design$X
  ref <- list(
    y = as.numeric(stats::model.response(design$frame)),
    X = matrix(X, nrow = nrow(X)),
    frame = data
  )
  parts <- .fb_stan_reference_parts(fb, ref)
  sizes <- unlist(lapply(parts, function(p) {
    vapply(p$layout, function(par) as.integer(par$size), integer(1))
  }))
  if (!is.matrix(points)) {
    points <- matrix(points, nrow = 1L)
  }
  if (ncol(points) != sum(sizes)) {
    stop(
      "A point has ",
      ncol(points),
      " values and the model's layout has ",
      sum(sizes),
      ".",
      call. = FALSE
    )
  }

  vapply(
    seq_len(nrow(points)),
    function(r) {
      # Constrain, part by part ---------------------------------------------
      x <- points[r, ]
      position <- 0L
      log_jacobian <- 0
      thetas <- lapply(parts, function(p) {
        lapply(p$layout, function(par) {
          value <- x[position + seq_len(par$size)]
          position <<- position + par$size
          constrained <- .fb_stan_reference_constrain(value, par)
          log_jacobian <<- log_jacobian + constrained$log_jacobian
          constrained$value
        })
      })

      # Densities -------------------------------------------------------------
      b <- thetas[[1L]]$b
      eta <- drop(ref$X %*% b)
      log_density <- .fb_stan_reference_prior(fb, "b", b)
      marginal <- vapply(
        parts,
        function(p) isTRUE(p$module$marginal),
        logical(1)
      )
      for (k in seq_along(parts)[-c(1L, 2L)]) {
        if (marginal[[k]]) {
          next
        }
        term <- parts[[k]]$module$reference_density(
          fb,
          parts[[k]]$i,
          thetas[[k]],
          ref
        )
        eta <- eta + term$eta
        log_density <- log_density + term$log_density
      }
      # A marginal term's density of the response replaces the family's;
      # the family keeps its prior on sigma (gaussian is the only family a
      # marginal module accepts), and has no sigma under a nugget-free
      # residual.
      if (any(marginal)) {
        k <- which(marginal)[[1L]]
        sigma <- thetas[[2L]]$sigma
        if (!is.null(sigma)) {
          log_density <- log_density +
            .fb_stan_reference_prior(fb, "sigma", sigma)
        }
        log_density <- log_density +
          parts[[k]]$module$reference_density(
            fb,
            parts[[k]]$i,
            thetas[[k]],
            ref,
            eta = eta,
            sigma = sigma
          )
      } else {
        log_density <- log_density +
          parts[[2L]]$module$reference_density(fb, thetas[[2L]], eta, ref)
      }
      if (jacobian) log_density + log_jacobian else log_density
    },
    numeric(1)
  )
}


#' One parameter constrained from Stan's unconstrained scale
#'
#' Written from the Stan Reference Manual's chapter on constraint
#' transforms:
#'
#' - a lower bound a only: x = a + exp(u), log Jacobian u;
#' - bounds a and b: x = a + (b - a) logit^-1(u), log Jacobian
#'   log(b - a) + log logit^-1(u) + log(1 - logit^-1(u));
#' - the Cholesky factor of a K x K correlation matrix
#'   (`transform = "cholesky_corr"`, `dim = K`): the K(K - 1) / 2 values,
#'   row by row along the strict lower triangle, become canonical partial
#'   correlations z = tanh(u), log Jacobian sum log(1 - z^2). Row i of the
#'   factor is then z_i1, z_ij sqrt(1 - s_ij) for j = 2, ..., i - 1, and
#'   sqrt(1 - s_ii) on the diagonal, with s_ij the sum of squares of the
#'   row's entries before column j; each off-diagonal entry after the first
#'   adds 0.5 log(1 - s_ij) to the log Jacobian.
#'
#' @param value The unconstrained values.
#' @param par The layout entry: `size`, `lower`, and `upper` or
#'   `transform` and `dim` where they apply.
#' @return A list: `value`, the constrained value (a matrix for a Cholesky
#'   factor), and `log_jacobian`.
#' @noRd
#' @keywords internal
.fb_stan_reference_constrain <- function(value, par) {
  if (identical(par$transform, "cholesky_corr")) {
    K <- par$dim
    z <- tanh(value)
    log_jacobian <- sum(log1p(-z^2))
    L <- matrix(0, K, K)
    L[1L, 1L] <- 1
    k <- 0L
    for (i in seq_len(K)[-1L]) {
      k <- k + 1L
      L[i, 1L] <- z[[k]]
      sum_sqs <- L[i, 1L]^2
      for (j in seq_len(i - 1L)[-1L]) {
        k <- k + 1L
        log_jacobian <- log_jacobian + 0.5 * log1p(-sum_sqs)
        L[i, j] <- z[[k]] * sqrt(1 - sum_sqs)
        sum_sqs <- sum_sqs + L[i, j]^2
      }
      L[i, i] <- sqrt(1 - sum_sqs)
    }
    return(list(value = L, log_jacobian = log_jacobian))
  }
  lower <- par$lower %||% -Inf
  upper <- par$upper %||% Inf
  if (is.finite(lower) && is.finite(upper)) {
    p <- stats::plogis(value)
    return(list(
      value = lower + (upper - lower) * p,
      log_jacobian = sum(
        log(upper - lower) +
          stats::plogis(value, log.p = TRUE) +
          stats::plogis(value, lower.tail = FALSE, log.p = TRUE)
      )
    ))
  }
  if (is.finite(lower)) {
    return(list(value = lower + exp(value), log_jacobian = sum(value)))
  }
  list(value = value, log_jacobian = 0)
}


#' The point-value hook of the native Stan backend
#'
#' @param fb An `fb_terms` object.
#' @param pars Points on the unconstrained scale, as for
#'   [.fb_stan_reference_log_density()].
#' @param data The analysis data.
#' @return The reference log density at each point, Jacobian included.
#' @noRd
#' @keywords internal
.fb_stan_hook_point_value <- function(fb, pars, data) {
  .fb_stan_reference_log_density(fb, pars, data, jacobian = TRUE)
}
