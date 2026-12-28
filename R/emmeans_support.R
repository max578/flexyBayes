# emmeans integration for flexyBayes
#
# Provides recover_data() and emm_basis() methods so that
# emmeans::emmeans(fit, ~ factor) works on brms- and INLA-backed fits
# (a brms fit reaches the bare `flexybayes` method by S3 inheritance).
# Both methods are registered for the foreign emmeans generics via
# @exportS3Method (delayed S3 registration), so emmeans stays in
# Suggests.
#
# The fixed-effect coefficients and covariance come from the fit's own
# coef() / vcov() methods. The design matrix is reconciled to the
# coefficient basis by .fb_fixef_model_matrix() (see ecosystem_support.R).
# Posterior summaries are reported on z-intervals (df = Inf), the
# Bayesian convention emmeans uses for sampled posteriors.

# Shared recover_data core for either backend.
.fb_recover_data <- function(object, ...) {
  .check_installed(
    "emmeans",
    "Package 'emmeans' is required for this method."
  )
  .fb_aggregated_rows_held(object, "emmeans::recover_data()")
  trms <- .fb_fixef_terms(object)
  data <- .fb_fit_data(object)
  if (is.null(data)) {
    stop(
      "emmeans support: the fit does not carry its model data.",
      call. = FALSE
    )
  }
  # A synthetic model call lets emmeans::recover_data.call() extract the
  # predictor variables from `data` using the fixed-effect terms. `...`
  # is deliberately not forwarded: emmeans threads its own `data` /
  # `params` arguments through it, which would clash with the explicit
  # `data` here ("formal argument 'data' matched by multiple actual
  # arguments").
  fcall <- call("lm", formula = stats::formula(object), data = quote(data))
  emmeans::recover_data(fcall, trms, na.action = NULL, data = data)
}

# Shared emm_basis core. Builds X to match the fitted coefficient names,
# carries the posterior covariance as V, and supplies a non-estimability
# basis so emmeans rejects non-estimable combinations should the fit's
# coef() carry an over-parameterised (all-levels) basis for any factor.
# df = Inf gives z-based intervals. `misc` carries the link, so the table says
# which scale it is on and `type = "response"` gives the mean response
# (R/response_scale.R).
.fb_emm_basis <- function(object, trms, xlev, grid, ...) {
  .check_installed(
    "emmeans",
    "Package 'emmeans' is required for this method."
  )
  # Here and not in recover_data(), whose errors emmeans replaces by its own.
  .fb_refuse_spline_left_out(object, "emmeans()")
  bhat <- coef(object)
  V <- vcov(object)
  data <- .fb_fit_data(object)
  X <- .fb_fixef_model_matrix(
    trms,
    grid,
    names(bhat),
    data,
    object$extras$contrasts
  )
  bhat <- bhat[colnames(X)]
  V <- V[colnames(X), colnames(X), drop = FALSE]
  # With fixed_alias = "drop", the directions the fitting rows do not
  # estimate (R/fixed_alias.R).
  aliased <- object$extras$fixed_alias$nbasis
  list(
    X = X,
    bhat = bhat,
    nbasis = if (is.null(aliased)) {
      estimability::nonest.basis(X)
    } else {
      aliased[colnames(X), , drop = FALSE]
    },
    V = V,
    dffun = function(k, dfargs) Inf,
    dfargs = list(),
    misc = .fb_emm_misc(object)
  )
}


#' emmeans support: recover model data (default method)
#'
#' The bare `flexybayes` method: reached by any fit whose engine has no
#' more specific override, which today is the brms backend.
#'
#' @param object A `flexybayes` fit.
#' @param ... Passed to [emmeans::recover_data()].
#' @return A data frame of predictors for the reference grid.
#' @exportS3Method emmeans::recover_data
recover_data.flexybayes <- function(object, ...) {
  .fb_recover_data(object, ...)
}

#' @rdname recover_data.flexybayes
#' @param object A `flexybayes_inla` fit.
#' @exportS3Method emmeans::recover_data
recover_data.flexybayes_inla <- function(object, ...) {
  .fb_recover_data(object, ...)
}

#' emmeans support: estimation basis (default method)
#'
#' The bare `flexybayes` method: reached by any fit whose engine has no
#' more specific override, which today is the brms backend.
#'
#' The table is on the scale of the linear predictor unless
#' `type = "response"` asks for the mean response, as for a [stats::glm()].
#' A contrast on a log or logit link then becomes a ratio or an odds ratio.
#'
#' The mean of a lognormal response is `exp(eta + sigma^2 / 2)`, as
#' `predict()` gives it, and the mean of a hurdle gamma response includes its
#' zeros. Both take `sigma` or the probability of a zero, `hu`, at its
#' posterior mean, and the interval leaves out the uncertainty in it. A note
#' under the table says so. Contrasts of these means stay on the link scale
#' unless `emmeans::regrid()` is called first. A lognormal fit with one
#' residual standard deviation for each level of a factor has no single mean
#' to give and is refused (`emmeans_response_scale_unavailable`).
#'
#' @param object A `flexybayes` fit.
#' @param trms Fixed-effect terms supplied by emmeans.
#' @param xlev Factor levels supplied by emmeans.
#' @param grid Reference grid supplied by emmeans.
#' @param ... Ignored. Present for compatibility with the generic.
#' @return A list with `X`, `bhat`, `nbasis`, `V`, `dffun`, `dfargs`, `misc`.
#' @exportS3Method emmeans::emm_basis
emm_basis.flexybayes <- function(object, trms, xlev, grid, ...) {
  .fb_emm_basis(object, trms, xlev, grid, ...)
}

#' @rdname emm_basis.flexybayes
#' @param object A `flexybayes_inla` fit.
#' @exportS3Method emmeans::emm_basis
emm_basis.flexybayes_inla <- function(object, trms, xlev, grid, ...) {
  .fb_emm_basis(object, trms, xlev, grid, ...)
}
