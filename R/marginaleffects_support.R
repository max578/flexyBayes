# marginaleffects integration for flexyBayes
#
# marginaleffects discovers a model through a small set of S3 generics:
# get_coef(), set_coef(), get_vcov(), get_predict() and get_data().
# We register all five for both active backends via @exportS3Method
# (delayed registration, marginaleffects stays in Suggests). Each
# generic has an explicit `flexybayes_inla` method. The bare
# `flexybayes` method is the default, reached by a brms fit via S3
# inheritance (no `flexybayes_brms`-specific override exists here).
#
# get_predict() computes population-level (fixed-effect) predictions
# from the SAME design-matrix / coefficient basis that get_coef() and
# set_coef() expose, so the delta-method standard errors marginaleffects
# builds (perturb coef via set_coef -> re-predict) are internally
# consistent. Random effects are held at their population mean. The
# identity link is assumed (the Gaussian fixed-effect surface).

# Coefficient override stash used by set_coef() -> get_predict() so the
# marginaleffects delta-method Jacobian sees perturbed coefficients.
.fb_coef_override_attr <- "fb_coef_override"

.fb_get_coef <- function(model, ...) coef(model)

.fb_set_coef <- function(model, coefs, ...) {
  attr(model, .fb_coef_override_attr) <- coefs
  model
}

.fb_get_vcov <- function(model, ...) {
  v <- vcov(model)
  if (is.null(v)) {
    stop(
      "marginaleffects support: the fit has no fixed-effect ",
      "covariance.",
      call. = FALSE
    )
  }
  v
}

.fb_get_data <- function(model, ...) {
  .fb_aggregated_rows_held(model, "insight::get_data()")
  .fb_fit_data(model)
}

.fb_get_predict <- function(model, newdata = NULL, type = "response", ...) {
  fam <- tryCatch(family(model), error = function(e) list(link = "identity"))
  if (!identical(fam$link %||% "identity", "identity")) {
    stop(.fb_refusal_condition(
      reason_code = "marginaleffects_link_not_supported",
      message = paste0(
        "marginaleffects support currently covers the identity link ",
        "only, and this fit uses link '",
        fam$link,
        "'. Work with the ",
        "posterior draws via fb_as_draws_simple() instead."
      )
    ))
  }
  # The two families whose mean is not the linear predictor on this link.
  models <- c(
    lognormal = "the mean of log(y)",
    hurdle_gamma = "the mean of the responses above zero"
  )
  if (isTRUE(fam$family %in% names(models))) {
    stop(.fb_refusal_condition(
      reason_code = "marginaleffects_link_not_supported",
      message = paste0(
        "marginaleffects support covers a mean response equal to the linear ",
        "predictor, and that of a ",
        fam$family,
        " fit is ",
        models[[fam$family]],
        ". predict() gives the mean of y."
      )
    ))
  }

  .fb_refuse_spline_left_out(model, "marginaleffects")

  if (is.null(newdata)) {
    newdata <- .fb_fit_data(model)
  }
  # Read before the design, so an absent offset column refuses by name.
  offset <- .fb_offset_values(.fb_fit_ir(model), newdata, newdata = TRUE)
  bhat <- attr(model, .fb_coef_override_attr) %||% coef(model)
  trms <- .fb_fixef_terms(model)
  data <- .fb_fit_data(model)
  X <- .fb_fixef_model_matrix(
    trms,
    newdata,
    names(bhat),
    data,
    model$extras$contrasts
  )
  eta <- as.numeric(X %*% bhat[colnames(X)])
  if (!is.null(offset)) {
    eta <- eta + offset
  }
  # marginaleffects adds rows that complete a factor's levels, marks them by a
  # negative `rowid`, and removes them again by that mark.
  rowid <- newdata[["rowid"]] %||% seq_len(nrow(newdata))
  # Refused and not NA: marginaleffects drops an NA row without a message, so
  # an average would be over the other rows.
  aliased <- .fb_fixed_alias_status(model, X) %in% "Aliased"
  if (any(aliased & rowid > 0)) {
    stop(.fb_refusal_condition(
      reason_code = "fixed_effects_aliased",
      message = paste0(
        "marginaleffects needs a prediction at ",
        sum(aliased & rowid > 0),
        " row(s) that the data do not estimate, as at an empty cell of a ",
        "factorial. This fit dropped columns with fixed_alias = \"drop\". ",
        "Ask for rows the data estimate, which predict() tells by its ",
        "status, or use emmeans(), which reports such a mean as nonEst and ",
        "still gives the contrasts the data estimate. coef() gives the slope ",
        "of a covariate."
      ),
      family_class = "flexybayes_not_estimated"
    ))
  }
  data.frame(rowid = rowid, estimate = eta)
}

# A comparison predicts at two sets of rows. marginaleffects keeps an error
# from the second set and reads `estimate` from it, which would end in "object
# 'predicted_hi' not found". Reading it raises the refusal instead.
#' @export
`[[.flexybayes_not_estimated` <- function(x, i, ...) {
  if (identical(i, "estimate")) {
    stop(x)
  }
  NextMethod()
}


#' marginaleffects support: fixed-effect coefficients (default method)
#' @param model A `flexybayes` fit.
#' @param ... Ignored. Present for compatibility with the generic.
#' @return Named numeric vector of coefficients.
#' @exportS3Method marginaleffects::get_coef
get_coef.flexybayes <- function(model, ...) .fb_get_coef(model, ...)

#' @rdname get_coef.flexybayes
#' @param model A `flexybayes_inla` fit.
#' @exportS3Method marginaleffects::get_coef
get_coef.flexybayes_inla <- function(model, ...) .fb_get_coef(model, ...)

#' marginaleffects support: set coefficients (default method)
#' @param model A `flexybayes` fit.
#' @param coefs Replacement coefficient vector.
#' @param ... Ignored. Present for compatibility with the generic.
#' @return The fit with a coefficient override attached.
#' @exportS3Method marginaleffects::set_coef
set_coef.flexybayes <- function(model, coefs, ...) {
  .fb_set_coef(model, coefs, ...)
}

#' @rdname set_coef.flexybayes
#' @param model A `flexybayes_inla` fit.
#' @exportS3Method marginaleffects::set_coef
set_coef.flexybayes_inla <- function(model, coefs, ...) {
  .fb_set_coef(model, coefs, ...)
}

#' marginaleffects support: covariance (default method)
#' @param model A `flexybayes` fit.
#' @param ... Ignored. Present for compatibility with the generic.
#' @return Fixed-effect covariance matrix.
#' @exportS3Method marginaleffects::get_vcov
get_vcov.flexybayes <- function(model, ...) .fb_get_vcov(model, ...)

#' @rdname get_vcov.flexybayes
#' @param model A `flexybayes_inla` fit.
#' @exportS3Method marginaleffects::get_vcov
get_vcov.flexybayes_inla <- function(model, ...) .fb_get_vcov(model, ...)

#' Model data accessor (default method)
#'
#' Registered for [insight::get_data()] so marginaleffects (which
#' discovers a model's data through insight) can build reference grids
#' and average predictions without an explicit `newdata`.
#'
#' @param x A `flexybayes` fit.
#' @param ... Ignored. Present for compatibility with the generic.
#' @return The model data frame.
#' @exportS3Method insight::get_data
get_data.flexybayes <- function(x, ...) .fb_get_data(x, ...)

#' @rdname get_data.flexybayes
#' @param x A `flexybayes_inla` fit.
#' @exportS3Method insight::get_data
get_data.flexybayes_inla <- function(x, ...) .fb_get_data(x, ...)

#' marginaleffects support: population-level predictions (default method)
#'
#' The fixed part of the model, its `offset()` included, with random effects
#' held at zero. A fit or a row whose number would be wrong is refused by name.
#'
#' Refused are:
#'
#' * a link other than the identity, and a `lognormal` or `hurdle_gamma` fit on
#'   any link, whose mean response is not the linear predictor
#'   (`marginaleffects_link_not_supported`),
#' * a fit with `spl(x)`, whose curve is not in the fixed part
#'   (`spline_prediction_not_supported`),
#' * new rows without a column the offset reads (`newdata_offset_missing`),
#' * on a fit with `fixed_alias = "drop"`, a call that needs a row the data do
#'   not estimate (`fixed_effects_aliased`). This includes a slope or contrast
#'   at such a row, even one the data estimate. `emmeans()` gives those
#'   contrasts and reports what is not estimated as `nonEst`, and `coef()`
#'   gives the slope of a covariate.
#'
#' Some marginaleffects calls replace the class of a refusal by their own, and
#' then only the text of the error names it.
#'
#' @param model A `flexybayes` fit.
#' @param newdata Data frame to predict on (default: fit data).
#' @param type Prediction scale (identity link only).
#' @param ... Ignored. Present for compatibility with the generic.
#' @return A data frame with `rowid` and `estimate`.
#' @exportS3Method marginaleffects::get_predict
get_predict.flexybayes <- function(
  model,
  newdata = NULL,
  type = "response",
  ...
) {
  .fb_get_predict(model, newdata = newdata, type = type, ...)
}

#' @rdname get_predict.flexybayes
#' @param model A `flexybayes_inla` fit.
#' @exportS3Method marginaleffects::get_predict
get_predict.flexybayes_inla <- function(
  model,
  newdata = NULL,
  type = "response",
  ...
) {
  .fb_get_predict(model, newdata = newdata, type = type, ...)
}


# Called from .onLoad, marginaleffects >= 0.18 auto-discovers via the
# registered S3 methods, so no explicit registration is needed.
.register_marginaleffects <- function() {
  requireNamespace("marginaleffects", quietly = TRUE)
}
