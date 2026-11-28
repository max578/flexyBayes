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
    layout = .fb_stan_reference_fixed_layout(ir, data)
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
      fixed <- .fb_stan_reference_fixed(
        fb,
        thetas[[1L]],
        thetas[[2L]]$sigma,
        ref
      )
      eta <- drop(ref$X %*% fixed$b)
      log_density <- fixed$log_density
      marginal <- vapply(
        parts,
        function(p) isTRUE(p$module$marginal),
        logical(1)
      )
      for (k in seq_along(parts)[-c(1L, 2L)]) {
        # A standard deviation the r2d2m2() budget sets joins the term's
        # parameters from the fixed part.
        thetas[[k]] <- c(
          thetas[[k]],
          fixed$shares[[as.character(parts[[k]]$i)]]
        )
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


#' The fixed effects' parameters, in declaration order
#'
#' @param ir An `fb_terms` object.
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A layout: `b` alone without a block prior; otherwise `b_fix`,
#'   then per block its standardised coefficients `zb_<j>` and its scales.
#' @noRd
#' @keywords internal
.fb_stan_reference_fixed_layout <- function(ir, data) {
  block_design <- .fb_stan_block_design(ir, data$frame)
  if (is.null(block_design)) {
    return(list(b = list(size = ncol(data$X), lower = -Inf)))
  }
  layout <- list(b_fix = list(size = length(block_design$fix), lower = -Inf))
  for (j in seq_along(block_design$blocks)) {
    block <- block_design$blocks[[j]]
    n <- length(block$idx)
    scales <- switch(
      block$family,
      ridge_reml = list(sb = list(size = 1L, lower = 0)),
      group_ridge = list(sb = list(size = max(block$group), lower = 0)),
      horseshoe = list(
        hs_local = list(size = n, lower = 0),
        hs_global = list(size = 1L, lower = 0),
        hs_slab = list(size = 1L, lower = 0)
      ),
      r2d2m2 = {
        # One share per coefficient, then one per random-term standard
        # deviation the budget sets (a diag() term has one per kept level).
        n_phi <- n +
          sum(vapply(
            .fb_stan_budget_shares(ir),
            `[[`,
            integer(1),
            "count"
          ))
        c(
          list(r2d2_R2 = list(size = 1L, lower = 0, upper = 1)),
          if (identical(block$args$decomposition, "dirichlet")) {
            list(r2d2_g = list(size = n_phi, lower = 0))
          } else {
            list(r2d2_zphi = list(size = n_phi - 1L, lower = -Inf))
          }
        )
      }
    )
    part <- c(list(zb = list(size = n, lower = -Inf)), scales)
    names(part) <- paste0(names(part), "_", j)
    layout <- c(layout, part)
  }
  lapply(layout, function(par) {
    par$size <- as.integer(par$size)
    par
  })
}


#' The fixed effects and their prior density, from the model
#'
#' Each block's coefficient is its standardised coefficient times
#' sigma / sd(x). Written from the sources, not from the Stan text:
#' ridge_reml() and group_ridge() scale a standard normal by the block's or
#' the term's scale; the regularised horseshoe (Piironen and Vehtari 2017,
#' eq. 2.8) is z * tau * lambda_tilde with lambda_tilde^2 = c^2 lambda^2 /
#' (c^2 + tau^2 lambda^2), tau = tau0 * (global scale), tau0 = p0 / (D -
#' p0) / sqrt(n) on the standardised scale, and c^2 = slab_scale^2 *
#' (slab variable). r2d2m2() on the block alone (Aguilar and Bürkner 2023)
#' gives coefficient k the standard deviation sqrt(phi_k * R2 / (1 - R2)) on
#' the standardised scale, with phi the normalised gammas or the inverse
#' additive log-ratio of the free log-ratios and a last one of 0 (Aguilar
#' and Bürkner 2025, eq. 14). The shares after the block's set the random
#' terms' standard deviations, sigma * sqrt(phi_k * R2 / (1 - R2) / C_k).
#'
#' @param ir An `fb_terms` object.
#' @param theta The fixed part's constrained parameters, by layout name.
#' @param sigma The residual standard deviation.
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A list: `b`, the coefficients in design order, `log_density`,
#'   the summed prior density of the fixed part, and `shares`, the
#'   standard deviations the r2d2m2() budget sets, keyed by the term's
#'   position and then by the term's reference parameter name.
#' @noRd
#' @keywords internal
.fb_stan_reference_fixed <- function(ir, theta, sigma, data) {
  block_design <- .fb_stan_block_design(ir, data$frame)
  if (is.null(block_design)) {
    return(list(
      b = theta$b,
      log_density = .fb_stan_reference_prior(ir, "b", theta$b)
    ))
  }
  b <- numeric(ncol(data$X))
  b[block_design$fix] <- theta$b_fix
  log_density <- .fb_stan_reference_prior(ir, "b_fix", theta$b_fix)
  n_obs <- nrow(data$X)
  budget <- .fb_stan_budget_shares(ir)
  shares <- list()
  for (j in seq_along(block_design$blocks)) {
    block <- block_design$blocks[[j]]
    at <- function(name) theta[[paste0(name, "_", j)]]
    z <- at("zb")
    sd_x <- apply(data$X[, block$idx, drop = FALSE], 2L, stats::sd)
    standardised <- switch(
      block$family,
      ridge_reml = z * at("sb"),
      group_ridge = z * at("sb")[block$group],
      horseshoe = {
        D <- length(block$idx)
        tau <- block$args$p0 /
          (D - block$args$p0) /
          sqrt(n_obs) *
          at("hs_global")
        c_sq <- block$args$slab_scale^2 * at("hs_slab")
        lambda <- at("hs_local")
        z * tau * sqrt(c_sq * lambda^2 / (c_sq + tau^2 * lambda^2))
      },
      r2d2m2 = {
        phi <- if (identical(block$args$decomposition, "dirichlet")) {
          at("r2d2_g") / sum(at("r2d2_g"))
        } else {
          exp(c(at("r2d2_zphi"), 0)) / sum(exp(c(at("r2d2_zphi"), 0)))
        }
        tau2 <- at("r2d2_R2") / (1 - at("r2d2_R2"))
        n <- length(block$idx)
        # Each random-term standard deviation from its share: the variance
        # sigma^2 * phi_k * tau2 / C_k (Aguilar and Bürkner 2023, eq. 10-11).
        # C_k is computed here from the frame, not read from the program.
        at_share <- n
        for (k in seq_along(budget)) {
          s <- budget[[k]]
          take <- at_share + seq_len(s$count)
          at_share <- at_share + s$count
          shares[[as.character(s$i)]] <- stats::setNames(
            list(
              sigma * sqrt(phi[take] * tau2 / s$reference_scale(data$frame))
            ),
            s$reference
          )
        }
        z * sqrt(phi[seq_len(n)] * tau2)
      }
    )
    b[block$idx] <- standardised * sigma / sd_x
    scale_names <- switch(
      block$family,
      ridge_reml = ,
      group_ridge = "sb",
      horseshoe = c("hs_local", "hs_global", "hs_slab"),
      r2d2m2 = c(
        "r2d2_R2",
        if (identical(block$args$decomposition, "dirichlet")) {
          "r2d2_g"
        } else {
          "r2d2_zphi"
        }
      )
    )
    for (p in c("zb", scale_names)) {
      log_density <- log_density +
        .fb_stan_reference_prior(ir, paste0(p, "_", j), at(p))
    }
  }
  list(b = b, log_density = log_density, shares = shares)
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
