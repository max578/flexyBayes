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
#' Each point is split by the parts' layouts; a parameter with lower bound
#' 0 is the exponential of its unconstrained value, and the Jacobian of that
#' transform is the unconstrained value itself.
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
  design <- fb_fixed_design(.fb_to_fixed_only_formula(fb), data)
  X <- design$X
  ref <- list(
    y = as.numeric(stats::model.response(design$frame)),
    X = matrix(X, nrow = nrow(X)),
    frame = data
  )
  parts <- .fb_stan_reference_parts(fb, ref)
  sizes <- unlist(lapply(parts, function(p) {
    vapply(p$layout, `[[`, integer(1), "size")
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
          if (identical(par$lower, 0)) {
            log_jacobian <<- log_jacobian + sum(value)
            value <- exp(value)
          }
          value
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
      # marginal module accepts).
      if (any(marginal)) {
        k <- which(marginal)[[1L]]
        sigma <- thetas[[2L]]$sigma
        log_density <- log_density +
          .fb_stan_reference_prior(fb, "sigma", sigma) +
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
