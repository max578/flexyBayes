# response_scale.R, what emmeans is told of the scale a fit's means are on.
#
# emmeans works from the fixed effects and their covariance, not from draws.
# The mean response is the inverse link of the linear predictor. Two families
# need one more parameter: a lognormal response has mean
# exp(eta + sigma^2 / 2) and a hurdle gamma response (1 - hu) times the mean
# of its positive part.

#' The family and link of a fit, in the shape the means read
#'
#' @param object A fitted `flexybayes` object of any backend.
#' @returns A list of `family`, `link` and `residual_terms`. The link is the
#'   one [family()] reports, which an aggregated fit holds and its terms
#'   object may not.
#' @noRd
#' @keywords internal
.fb_mean_family <- function(object) {
  fam <- family(object)
  list(
    family = .fb_fit_ir(object)$family %||% fam$family,
    link = fam$link %||% "identity",
    residual_terms = .fb_fit_ir(object)$residual_terms
  )
}

#' The draws of the parameters the mean response reads beside the fixed effects
#'
#' @param object A fitted `flexybayes` object of any backend.
#' @returns `NULL` for a family whose mean is the inverse link of the linear
#'   predictor. Otherwise a matrix of draws with one column named `hu`, one
#'   named `sigma`, or one named `sigma_<level>` for each section of a
#'   residual `dsum(~ units | f)`.
#' @noRd
#' @keywords internal
.fb_mean_draws <- function(object) {
  ir <- .fb_mean_family(object)
  if (!ir$family %in% c("lognormal", "hurdle_gamma")) {
    return(NULL)
  }
  draws <- .fb_canonical_draws(object, drop = FALSE)
  if (identical(ir$family, "hurdle_gamma")) {
    return(cbind(hu = draws[["hu"]]))
  }
  by <- .fb_stan_residual_by(ir)
  if (is.null(by)) {
    return(cbind(sigma = draws[["sigma"]]))
  }
  # brms names the coefficients of `sigma ~ 0 + f` by the factor and a
  # cleaned level, in level order, and holds log(sigma).
  found <- grep(paste0("^sigma_", by$var), names(draws), value = TRUE)
  draws <- stats::setNames(
    lapply(draws[found], exp),
    paste0("sigma_", by$var_levels)
  )
  do.call(cbind, draws)
}

#' log(1 + e^x), written so that no term overflows
#'
#' @param x A numeric vector or matrix.
#' @returns An object of the shape of `x`.
#' @noRd
#' @keywords internal
.fb_softplus <- function(x) {
  pmax(x, 0) + log1p(exp(-abs(x)))
}

#' A link, its inverse and the inverse's derivative, in base R
#'
#' @param link The link's name.
#' @returns A list of `linkfun`, `linkinv` and `mu.eta`.
#' @noRd
#' @keywords internal
.fb_link_functions <- function(link) {
  switch(
    link,
    probit_approx = list(
      linkfun = stats::qnorm,
      linkinv = function(x) stats::plogis(0.07056 * x^3 + 1.5976 * x),
      mu.eta = function(x) {
        stats::dlogis(0.07056 * x^3 + 1.5976 * x) * (0.21168 * x^2 + 1.5976)
      }
    ),
    softit = list(
      linkfun = function(mu) log(expm1(mu / (1 - mu))),
      linkinv = function(x) .fb_softplus(x) / (1 + .fb_softplus(x)),
      mu.eta = function(x) stats::plogis(x) / (1 + .fb_softplus(x))^2
    ),
    softplus = list(
      linkfun = function(mu) mu + log(-expm1(-mu)),
      linkinv = .fb_softplus,
      mu.eta = stats::plogis
    ),
    squareplus = list(
      linkfun = function(mu) mu - 1 / mu,
      linkinv = function(x) (x + sqrt(x^2 + 4)) / 2,
      mu.eta = function(x) (1 + x / sqrt(x^2 + 4)) / 2
    ),
    unclass(stats::make.link(link))[c("linkfun", "linkinv", "mu.eta")]
  )
}

#' A link as emmeans takes one
#'
#' @param link The link.
#' @returns The link's name where emmeans knows it, which lets it turn
#'   contrasts on the log and logit scales into ratios. Otherwise a list of
#'   the link, its inverse, the inverse's derivative and a name.
#' @noRd
#' @keywords internal
.fb_emm_link <- function(link) {
  known <- c("log", "logit", "probit", "cloglog", "cauchit", "inverse", "sqrt")
  if (link %in% known) {
    return(link)
  }
  c(.fb_link_functions(link), list(name = link))
}

#' What emmeans is told of a fit's response scale
#'
#' @param object A fitted `flexybayes` object of any backend.
#' @returns `NULL` when the linear predictor is the mean response. Otherwise
#'   the `misc` entries of an emmeans basis: the transformation, the label of
#'   a back-transformed mean, and for a lognormal or hurdle gamma response a
#'   note under the table.
#' @noRd
#' @keywords internal
.fb_emm_misc <- function(object) {
  ir <- .fb_mean_family(object)
  extra <- .fb_mean_draws(object)
  if (is.null(extra)) {
    if (identical(ir$link, "identity")) {
      return(NULL)
    }
    label <- switch(
      ir$family,
      poisson = "rate",
      binomial = ,
      binary = "prob",
      "response"
    )
    out <- list(tran = .fb_emm_link(ir$link), inv.lbl = label)
    if (!identical(ir$family, "gaussian")) {
      out$sigma <- NA
    }
    return(out)
  }

  # The mean reads sigma or hu ----------------------------------------------
  at <- colMeans(extra)
  if (identical(ir$family, "hurdle_gamma")) {
    link <- .fb_link_functions(ir$link)
    some <- 1 - at[["hu"]]
    held <- "hu"
    tran <- list(
      linkfun = function(mu) link$linkfun(mu / some),
      linkinv = function(eta) some * link$linkinv(eta),
      mu.eta = function(eta) some * link$mu.eta(eta),
      name = paste0(ir$link, "(mean of the positive part)")
    )
  } else if (length(at) == 1L) {
    held <- "sigma"
    mean_at <- function(eta) exp(eta + at[["sigma"]]^2 / 2)
    tran <- list(
      linkfun = function(mu) log(mu) - at[["sigma"]]^2 / 2,
      linkinv = mean_at,
      mu.eta = mean_at,
      name = "log(y)"
    )
  } else {
    refuse <- function(...) {
      stop(.fb_refusal_condition(
        reason_code = "emmeans_response_scale_unavailable",
        message = paste0(
          "emmeans(type = \"response\"): the mean of a lognormal response ",
          "reads its residual standard deviation, and this fit has one for ",
          "each level of ",
          .fb_stan_residual_by(ir)$var,
          ". A marginal mean averages over those levels on the scale of ",
          "log(y), so it has no single one. predict(newdata = ) gives the ",
          "mean of y for the rows you name."
        )
      ))
    }
    return(list(
      tran = list(
        linkfun = refuse,
        linkinv = refuse,
        mu.eta = refuse,
        name = "log(y)"
      ),
      inv.lbl = "response",
      sigma = NA
    ))
  }
  list(
    tran = tran,
    inv.lbl = "response",
    sigma = NA,
    initMesg = paste0(
      "On the response scale the mean takes ",
      held,
      " at its posterior mean, and\n",
      "the interval leaves out the uncertainty in ",
      held,
      "."
    )
  )
}
