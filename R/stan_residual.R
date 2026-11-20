# stan_residual.R, the residual of a Gaussian model on the native Stan route.
#
# The gaussian family module (R/emit_stan.R) lowers two residuals: units,
# one standard deviation `sigma` for every row, and dsum(~ units | f) (also
# written at(f):units or idh(f):units), one standard deviation per level of
# f. The sectioned form declares `sigma` as a vector with one element per
# level and reads each row's element through the level index `sigma_idx`.
# Under the nugget-free separable residual (R/stan_separable.R) the field is
# the whole residual, and the family declares no `sigma`.

#' The sectioned residual of a model, or NULL
#'
#' @param ir An `fb_terms` object.
#' @return The `at_units` residual term when the model's one residual is
#'   dsum(~ units | f) over every level of f, and `NULL` otherwise.
#' @noRd
#' @keywords internal
.fb_stan_residual_by <- function(ir) {
  res <- ir$residual_terms
  if (
    length(res) == 1L &&
      identical(res[[1L]]$type, "at_units") &&
      is.null(res[[1L]]$level) &&
      !is.null(res[[1L]]$var_levels)
  ) {
    return(res[[1L]])
  }
  NULL
}


#' The canonical names of the residual standard deviations
#'
#' `sigma` for the units residual, and `sigma_<level>` for each section of
#' dsum(~ units | f), as the INLA route and ASReml's `f_<level>!R` name
#' them. None under the nugget-free residual.
#'
#' @param ir An `fb_terms` object.
#' @return A named character vector: canonical names keyed by the
#'   program's names.
#' @noRd
#' @keywords internal
.fb_stan_residual_names <- function(ir) {
  if (.fb_stan_nugget_free(ir)) {
    return(stats::setNames(character(0), character(0)))
  }
  by <- .fb_stan_residual_by(ir)
  if (is.null(by)) {
    return(c(sigma = "sigma"))
  }
  stats::setNames(
    paste0("sigma_", by$var_levels),
    sprintf("sigma[%d]", seq_along(by$var_levels))
  )
}


#' The program data of a sectioned residual
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @return `list()` for the units residual; for dsum(~ units | f), a list
#'   of `n_sigma`, the number of levels of f, and `sigma_idx`, each row's
#'   level among them. Refuses by name a value of f that is missing or
#'   outside its recorded levels.
#' @noRd
#' @keywords internal
.fb_stan_residual_data <- function(ir, data) {
  by <- .fb_stan_residual_by(ir)
  if (is.null(by)) {
    return(list())
  }
  idx <- match(as.character(data[[by$var]]), by$var_levels)
  if (anyNA(idx)) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      by$var,
      " that is missing or outside its recorded levels, in the residual ",
      "dsum(~ units | ",
      by$var,
      ")"
    ))
  }
  list(n_sigma = length(by$var_levels), sigma_idx = idx)
}


#' The program fragments of the gaussian family
#'
#' @param ir An `fb_terms` object.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_gaussian_lower <- function(ir) {
  if (.fb_stan_nugget_free(ir)) {
    return(list(data = "  vector[N] y;"))
  }
  if (is.null(.fb_stan_residual_by(ir))) {
    return(list(
      data = "  vector[N] y;",
      parameters = "  real<lower=0> sigma;",
      priors = .fb_stan_prior_line(ir, "sigma"),
      likelihood = "  target += fb_gaussian_lpdf(y | eta, sigma);"
    ))
  }
  list(
    data = c(
      "  vector[N] y;",
      "  int<lower=1> n_sigma;",
      "  array[N] int<lower=1, upper=n_sigma> sigma_idx;"
    ),
    parameters = "  vector<lower=0>[n_sigma] sigma;",
    priors = .fb_stan_prior_line(ir, "sigma"),
    likelihood = "  target += normal_lpdf(y | eta, sigma[sigma_idx]);"
  )
}


#' The parameters of the gaussian family, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_gaussian_reference_layout <- function(ir, i = NULL, data) {
  if (.fb_stan_nugget_free(ir)) {
    return(list())
  }
  by <- .fb_stan_residual_by(ir)
  list(
    sigma = list(
      size = if (is.null(by)) 1L else length(by$var_levels),
      lower = 0
    )
  )
}


#' The dense log density of the gaussian family
#'
#' Written from the model: each row's residual SD is its section's, read
#' through a dense indicator design of the rows on the levels of f, and
#' the response is normal about the linear predictor with that SD.
#'
#' @noRd
#' @keywords internal
.fb_stan_gaussian_reference_density <- function(ir, theta, eta, data) {
  by <- .fb_stan_residual_by(ir)
  sd_row <- if (is.null(by)) {
    theta$sigma
  } else {
    Z <- outer(as.character(data$frame[[by$var]]), by$var_levels, "==")
    drop(Z %*% theta$sigma)
  }
  .fb_stan_reference_prior(ir, "sigma", theta$sigma) +
    sum(stats::dnorm(data$y, eta, sd_row, log = TRUE))
}
