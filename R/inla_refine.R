# inla_refine.R: a finer integration over the variance parameters.
#
# INLA's default mode integrates over the hyperparameters on a small fixed
# design: 34 to 40 points with two of them, 15 with three. It does so whatever
# `int.strategy`, `dz` and `diff.logdens` ask for. The log density at each
# point is right, but the points cover a skewed posterior badly. With few
# groups the posterior of a standard deviation reaches down to zero, which on
# the log precision scale is a long tail, and the reported standard deviation
# came out too high (inst/KNOWN_ISSUES.md, item 33).
#
# The refinement runs INLA twice more at the mode of the fit kept:
#   1. an exploration in INLA's classic mode, which honours the grid settings.
#      It stores no configurations and only its points and weights are used;
#   2. a fit in the default mode on the points that carry the mass.
# The draws, the fixed and random effects and the predictions then come from
# the second fit, and the hyperparameter marginals are computed from the same
# points, so summary() and the draws describe one posterior.

# The most hyperparameters a grid is laid over. The number of points grows
# with the power of their number.
.FB_REFINE_MAX_HYPER <- 3L

# Step of the grid, in posterior standard deviations, by the number of
# hyperparameters, and the drop in log density at which it stops.
.FB_REFINE_DZ <- c(0.10, 0.20, 0.50)
.FB_REFINE_DIFF_LOGDENS <- c(15, 12, 10)

# Step of the differences that give the curvature at the mode, on the log
# precision scale. INLA's own step, 0.005, changes the log density of a weakly
# determined component by less than the error it is computed with. The
# curvature can then come out negative, INLA puts another axis's in its place
# and the grid ends inside the posterior.
.FB_REFINE_CURVATURE_STEP <- 0.1

# The least drop in log density between the best point of the grid and the
# best point on each of its faces. INLA ends each axis of the grid where the
# density has dropped by .FB_REFINE_DIFF_LOGDENS along that axis. Where two
# variance parameters trade off against each other the ridge of the posterior
# is curved and leaves the box sooner. A drop of 5 leaves about half a per
# cent of the posterior outside the face.
.FB_REFINE_MIN_EDGE <- 5

# The least share of the points a normal posterior would spread its mass over
# on this grid that the exploration must reach. INLA can return a log density
# with a few points far above their neighbours, on a treatment with no events
# and on some splines, and those points then carry all the mass. Measured on 21
# sound fits with one to three variance parameters the share was 1.06 to 1.48,
# a skewed posterior being wider than a normal one. On ten fits with such
# points it was 0.03 to 0.71.
.FB_REFINE_MIN_EFFECTIVE <- 0.90

# A fit is refined when the posterior standard deviation of some log
# precision exceeds this. 0.30 is a relative standard error of about 15 per
# cent on the standard deviation itself. Below it the default design differs
# from the exact posterior by about 3 per cent at the ends of the interval.
.FB_REFINE_MIN_SPREAD <- 0.30

# The share of the posterior mass the dropped points may carry together.
.FB_REFINE_DROP_MASS <- 1e-3

# The most points the final fit uses. A finer exploration is thinned to this
# many, each standing for an equal share of the posterior mass.
.FB_REFINE_MAX_POINTS <- 400L

# Whether the fit needs the finer integration.
.fb_inla_refine_needed <- function(fit, integration = NULL) {
  if (!isTRUE(getOption("flexyBayes.inla_refine", TRUE))) {
    return(FALSE)
  }
  # Empirical Bayes holds the hyperparameters at their mode by design.
  if (!is.null(integration)) {
    return(FALSE)
  }
  theta <- fit$mode$theta
  if (!length(theta) || length(theta) > .FB_REFINE_MAX_HYPER) {
    return(FALSE)
  }
  if (anyNA(theta)) {
    return(FALSE)
  }
  precision <- startsWith(names(theta), "Log precision for ")
  spread <- sqrt(diag(as.matrix(fit$misc$cov.intern)))
  any(precision & is.finite(spread) & spread > .FB_REFINE_MIN_SPREAD)
}

# The centre of the grid: the mode, rounded on each axis to a power of two
# near a fifth of the posterior standard deviation. Two fits of one model
# find modes that differ in the last digits. Rounded, they lay the same grid
# and return the same numbers, unless a mode falls next to a rounding
# boundary.
.fb_inla_refine_centre <- function(fit) {
  spread <- sqrt(diag(as.matrix(fit$misc$cov.intern)))
  spread[!is.finite(spread) | spread <= 0] <- 1
  step <- 2^round(log2(spread / 5))
  unname(round(fit$mode$theta / step) * step)
}

# Whether the log density has dropped far enough on every face of the grid.
.fb_inla_refine_reaches_tails <- function(explored, p) {
  joint_hyper <- as.matrix(explored$joint.hyper)
  log_density <- joint_hyper[, p + 1L]
  drop_at <- function(on_face) max(log_density) - max(log_density[on_face])
  drops <- vapply(
    seq_len(p),
    function(j) {
      x <- joint_hyper[, j]
      min(drop_at(x == min(x)), drop_at(x == max(x)))
    },
    numeric(1L)
  )
  all(drops >= .FB_REFINE_MIN_EDGE)
}

# Whether the mass is spread over enough points. 1 / sum(mass^2) is the
# effective number of points. On a normal density with step dz on each of p
# axes it is (2 sqrt(pi) / dz)^p.
.fb_inla_refine_is_spread <- function(explored, p) {
  mass <- as.matrix(explored$joint.hyper)[, p + 2L]
  mass <- mass[is.finite(mass) & mass > 0]
  effective <- sum(mass)^2 / sum(mass^2)
  normal <- (2 * sqrt(pi) / .FB_REFINE_DZ[[p]])^p
  length(mass) > 0L && effective >= .FB_REFINE_MIN_EFFECTIVE * normal
}

# Points and their shares of the posterior mass, from the exploration. The
# points that together carry no more than .FB_REFINE_DROP_MASS are dropped.
.fb_inla_refine_design <- function(explored, p) {
  joint_hyper <- as.matrix(explored$joint.hyper)
  mass <- joint_hyper[, p + 2L]
  ok <- is.finite(mass) & mass > 0
  mass <- mass[ok] / sum(mass[ok])
  o <- order(mass)
  keep <- rep(TRUE, length(mass))
  keep[o[cumsum(mass[o]) <= .FB_REFINE_DROP_MASS]] <- FALSE
  theta <- unname(joint_hyper[ok, seq_len(p), drop = FALSE])
  theta <- theta[keep, , drop = FALSE]
  mass <- mass[keep] / sum(mass[keep])
  if (length(mass) > .FB_REFINE_MAX_POINTS) {
    n <- .FB_REFINE_MAX_POINTS
    pick <- .fb_inla_refine_sample(theta, mass, n)
    theta <- .fb_inla_refine_spread(theta[pick, , drop = FALSE], explored)
    mass <- rep(1 / n, n)
  }
  cbind(theta, mass)
}

# Systematic sampling of n points with probability proportional to their
# mass, along an order in which neighbours in the list are neighbours in the
# space. A point heavier than 1 / n is returned more than once. No random
# number is used.
.fb_inla_refine_sample <- function(theta, mass, n) {
  z <- scale(theta)
  order_points <- function(i, axis) {
    if (length(i) <= 2L) {
      return(i)
    }
    i <- i[order(z[i, axis])]
    half <- sum(cumsum(mass[i]) <= sum(mass[i]) / 2)
    half <- min(max(half, 1L), length(i) - 1L)
    after <- axis %% ncol(z) + 1L
    c(
      order_points(i[seq_len(half)], after),
      rev(order_points(i[-seq_len(half)], after))
    )
  }
  o <- order_points(seq_along(mass), 1L)
  at <- (seq_len(n) - 0.5) / n
  o[pmin(findInterval(at, cumsum(mass[o])) + 1L, length(o))]
}

# Moves each grid point to a place inside its own cell, so that the points
# kept do not fall on the few values a coarse grid has on each axis. The
# places follow an additive recurrence, which spreads them evenly. The cell
# is a box along the eigenvectors of the covariance at the mode, and its
# side on each half-axis carries INLA's skewness correction.
.fb_inla_refine_spread <- function(theta, explored) {
  p <- ncol(theta)
  n <- nrow(theta)
  misc <- explored$misc
  axes <- misc$cov.intern.eigenvectors %*%
    diag(sqrt(misc$cov.intern.eigenvalues), p)
  centred <- sweep(theta, 2L, unname(explored$mode$theta))
  z <- t(solve(axes, t(centred)))
  positive <- matrix(misc$stdev.corr.positive, n, p, byrow = TRUE)
  negative <- matrix(misc$stdev.corr.negative, n, p, byrow = TRUE)
  side <- .FB_REFINE_DZ[[p]] * ifelse(z >= 0, positive, negative)
  # The generalised golden ratio: the root of x^(p + 1) = x + 1.
  phi <- stats::uniroot(
    function(x) x^(p + 1) - x - 1,
    c(1, 2),
    tol = 1e-12
  )$root
  u <- outer(seq_len(n), phi^-seq_len(p)) %% 1 - 0.5
  theta + t(axes %*% t(side * u))
}

#' Refit an INLA model on a fine integration design
#'
#' @param fit The fit kept, as `INLA::inla()` returned it.
#' @param inla_args The arguments it was fitted with.
#' @param integration The empirical-Bayes record, or NULL.
#' @returns `fit` with its posterior replaced by the refined one, and the
#'   element `fb_refine` recording the number of points before and after. The
#'   marginal likelihood, the mode and the call stay those of `fit`. When the
#'   refinement is not needed or does not run, `fit` unchanged apart from
#'   that record.
#' @noRd
#' @keywords internal
.fb_inla_refine <- function(fit, inla_args, integration = NULL) {
  if (!.fb_inla_refine_needed(fit, integration)) {
    return(fit)
  }
  centre <- .fb_inla_refine_centre(fit)
  p <- length(centre)
  record <- list(
    points_before = fit$misc$configs$nconfig,
    refined = FALSE,
    reason = NULL
  )

  explore <- inla_args
  explore$inla.mode <- "classic"
  explore$control.compute <- list(config = FALSE, return.marginals = FALSE)
  explore$control.mode <- list(theta = centre, restart = FALSE)
  explore$control.inla <- utils::modifyList(
    as.list(inla_args$control.inla),
    list(
      strategy = "gaussian",
      int.strategy = "grid",
      h = .FB_REFINE_CURVATURE_STEP,
      dz = .FB_REFINE_DZ[[p]]
    )
  )
  failed <- function(reason) {
    record$reason <- reason
    fit$fb_refine <- record
    warning(
      "flexyBayes: the finer integration over the variance parameters did ",
      "not run (",
      reason,
      "). Intervals of weakly determined standard deviations may be too ",
      "narrow at the lower end. Fit the model with backend = \"",
      if (identical(inla_args$family, "gaussian")) "stan" else "brms",
      "\" to check them.",
      call. = FALSE
    )
    fit
  }
  # A second, larger grid when the first ends inside the posterior.
  for (widen in c(1, 2)) {
    explore$control.inla$diff.logdens <- widen * .FB_REFINE_DIFF_LOGDENS[[p]]
    explored <- tryCatch(
      suppressWarnings(.inla_call(explore)),
      error = function(e) conditionMessage(e)
    )
    if (is.character(explored)) {
      return(failed(explored))
    }
    if (!identical(ncol(explored$joint.hyper), p + 2L)) {
      return(failed("INLA returned no joint density"))
    }
    if (!.fb_inla_refine_is_spread(explored, p)) {
      return(failed("the density rests on a few points of the grid"))
    }
    reaches_tails <- .fb_inla_refine_reaches_tails(explored, p)
    if (reaches_tails) {
      break
    }
  }
  if (!reaches_tails) {
    return(failed("the grid ends inside the posterior"))
  }
  design <- .fb_inla_refine_design(explored, p)

  refined_args <- inla_args
  refined_args$control.mode <- list(theta = centre, restart = FALSE)
  refined_args$control.inla <- utils::modifyList(
    as.list(inla_args$control.inla),
    list(
      int.strategy = "user.expert",
      int.design = unname(design),
      h = .FB_REFINE_CURVATURE_STEP
    )
  )
  refined <- tryCatch(
    .inla_call(refined_args),
    error = function(e) conditionMessage(e)
  )
  if (is.character(refined)) {
    return(failed(refined))
  }
  # A reduced readout stores no configurations (R/fold_refit.R).
  if (isTRUE(inla_args$control.compute$config)) {
    if (!identical(as.integer(refined$misc$configs$nconfig), nrow(design))) {
      return(failed("INLA did not keep the design points"))
    }
    refined <- .fb_inla_refine_weights(refined, design)
    if (is.null(refined)) {
      return(failed("the points INLA stored do not match the design"))
    }
  }

  for (slot in c("mlik", "mode", ".args", "call", "all.hyper")) {
    refined[[slot]] <- fit[[slot]]
  }
  refined$cpu.used <- fit$cpu.used + explored$cpu.used + refined$cpu.used
  refined <- .fb_inla_refine_marginals(refined, design)
  record$refined <- TRUE
  record$points_after <- nrow(design)
  refined$fb_refine <- record
  refined
}

# INLA takes the weight of a supplied point as its whole share of the
# posterior mass in the marginals it computes, but stores only the log density
# with each configuration, which is what every draw is taken from. Writes the
# log of the share there. NULL when a configuration cannot be matched to one
# row of the design.
.fb_inla_refine_weights <- function(fit, design) {
  p <- ncol(design) - 1L
  config <- fit$misc$configs$config
  theta <- do.call(rbind, lapply(config, function(k) unname(k$theta)))
  key <- function(x) apply(signif(x, 7L), 1L, paste, collapse = " ")
  row <- match(key(theta), key(unname(design[, seq_len(p), drop = FALSE])))
  if (anyNA(row) || anyDuplicated(row)) {
    return(NULL)
  }
  log_mass <- log(design[row, p + 1L] / max(design[, p + 1L]))
  for (k in seq_along(log_mass)) {
    fit$misc$configs$config[[k]]$log.posterior <- log_mass[[k]]
  }
  fit
}

# Standard deviations of the normal densities a marginal is mixed from: a
# tenth of the marginal's own, which adds one per cent to the variance, or
# half the distance to the farther neighbour where that is more. The points
# lie far apart in a long tail. With one width for all, the density between
# them falls to zero and INLA::inla.qmarginal() has no curve to invert there.
.fb_inla_refine_widths <- function(x, spread) {
  o <- order(x)
  gap <- diff(x[o])
  width <- numeric(length(x))
  width[o] <- pmax(c(0, gap), c(gap, 0)) / 2
  pmax(width, spread / 10)
}

# Hyperparameter marginals and their summaries from the weighted points.
#
# The marginal is the weighted mixture of normal densities centred on the
# points (.fb_inla_refine_widths() gives their standard deviations).
.fb_inla_refine_marginals <- function(fit, design) {
  p <- ncol(design) - 1L
  theta <- unname(design[, seq_len(p), drop = FALSE])
  w <- design[, p + 1L]
  internal <- rownames(fit$internal.summary.hyperpar)
  centre <- colSums(w * theta)
  spread <- sqrt(colSums(w * sweep(theta, 2L, centre)^2))
  at <- c(0.025, 0.5, 0.975)
  row <- function(m, density, grid) {
    q <- stats::approx(m$cdf, grid, xout = at, ties = "ordered", rule = 2)$y
    list(q = q, mode = grid[which.max(density)])
  }
  for (j in seq_len(p)) {
    nm <- match(names(fit$mode$theta)[[j]], internal)
    h <- .fb_inla_refine_widths(theta[, j], spread[[j]])
    grid <- seq(
      min(theta[, j] - 4 * h),
      max(theta[, j] + 4 * h),
      length.out = 400L
    )
    z <- outer(grid, theta[, j], "-") / rep(h, each = length(grid))
    density <- drop(stats::dnorm(z) %*% (w / h))
    m <- list(cdf = drop(stats::pnorm(z) %*% w))
    s <- row(m, density, grid)
    keep <- m$cdf > 1e-5 & m$cdf < 1 - 1e-5
    fit$internal.marginals.hyperpar[[nm]] <- cbind(
      x = grid[keep],
      y = density[keep]
    )
    fit$internal.summary.hyperpar[nm, ] <- c(
      centre[[j]],
      spread[[j]],
      s$q,
      s$mode
    )[seq_len(ncol(fit$internal.summary.hyperpar))]

    from <- fit$misc$from.theta[[j]]
    value <- vapply(theta[, j], from, numeric(1L))
    x <- vapply(grid[keep], from, numeric(1L))
    # Density on the reported scale, dtheta / dx by differences.
    slope <- abs(
      diff(grid[keep])[c(1L, seq_len(sum(keep) - 1L))] /
        diff(x)[c(1L, seq_len(sum(keep) - 1L))]
    )
    y <- density[keep] * slope
    o <- order(x)
    fit$marginals.hyperpar[[nm]] <- cbind(x = x[o], y = y[o])
    q <- sort(vapply(s$q, from, numeric(1L)))
    mean_x <- sum(w * value)
    fit$summary.hyperpar[nm, ] <- c(
      mean_x,
      sqrt(sum(w * (value - mean_x)^2)),
      q,
      x[which.max(y)]
    )[seq_len(ncol(fit$summary.hyperpar))]
  }
  fit
}
