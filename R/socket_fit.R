# socket_fit.R, the generic fit path for an engine registered through the
# engine socket (R/backend_registry.R), the fit class it assembles and that
# class's methods.
#
# An engine joins by registering its emit, run and draws hooks. The path
# here calls them in turn, checks that the draws carry the canonical names
# the model implies, and assembles a `flexybayes_socket` fit carrying the
# `$glm` shim, the variance-component table and a convergence record read
# from the draws, so that the parent `flexybayes` methods, summary() among
# them, read it as they read a fit from a built-in engine.

# The engines the package registers at load. Each has its own route in
# .dispatch_backend(), so none of them is a socket engine.
.FB_BUILTIN_BACKENDS <- c("inla", "brms", "stan")


#' The engines registered through the engine socket
#'
#' @return The names, sorted, of the registered engines that are active,
#'   are not built in, and carry emit, run and draws hooks.
#' @noRd
#' @keywords internal
.socket_backend_names <- function() {
  nms <- setdiff(.registered_backend_names(), .FB_BUILTIN_BACKENDS)
  keep <- vapply(
    nms,
    function(nm) {
      e <- .lookup_backend(nm)
      identical(e$status, "active") &&
        is.function(e$emit) &&
        is.function(e$run) &&
        is.function(e$draws)
    },
    logical(1L)
  )
  nms[keep]
}


#' Whether a backend argument names a socket engine
#'
#' @param backend The `backend` argument, after any `fb_engine()` object is
#'   resolved to its name.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.is_socket_backend <- function(backend) {
  is.character(backend) &&
    length(backend) == 1L &&
    !is.na(backend) &&
    backend %in% .socket_backend_names()
}


#' Refuse a model a socket engine cannot fit
#'
#' The engine's capability predicate decides first. A known relationship
#' matrix is refused for every socket engine, because the hooks receive the
#' IR and the data alone and would fit the model without it.
#'
#' @param backend The engine name.
#' @param fb The `fb_terms` object.
#' @param known_matrices The call's known matrices.
#' @return `NULL`, invisibly, or does not return.
#' @noRd
#' @keywords internal
.fb_socket_refuse_capability <- function(backend, fb, known_matrices) {
  reason <- NULL
  if (length(known_matrices) > 0L) {
    reason <- paste0(
      "a known relationship matrix, which the engine socket does not pass ",
      "to an engine"
    )
  } else {
    cap <- .backend_can_fit(backend, fb)
    if (!isTRUE(cap$ok)) {
      reason <- paste0("its capability check returned ", cap$reason_code)
    }
  }
  if (is.null(reason)) {
    return(invisible(NULL))
  }
  stop(.fb_refusal_condition(
    reason_code = "socket_engine_cannot_fit",
    message = paste0(
      "backend = \"",
      backend,
      "\" cannot fit this model: ",
      reason,
      ". Pass backend = \"inla\", \"brms\" or \"stan\", or change the ",
      "model."
    ),
    family_class = "flexybayes_socket_refusal",
    backend = backend
  ))
}


#' The canonical variables a socket engine's draws must carry
#'
#' @param fb The `fb_terms` object.
#' @param fixed_names The fixed design's column names.
#' @return A character vector: the fixed columns, `sigma` on a Gaussian
#'   model, then `sd_<group>` and `r_<group>[<level>]` for each random term.
#' @noRd
#' @keywords internal
.fb_socket_expected_variables <- function(fb, fixed_names) {
  random <- unlist(lapply(fb$random_terms, function(term) {
    c(
      paste0("sd_", term$var),
      sprintf("r_%s[%s]", term$var, term$var_levels)
    )
  }))
  c(
    fixed_names,
    if (identical(fb$family, "gaussian")) "sigma",
    random
  )
}


#' Check the draws a socket engine returned
#'
#' @param draws What the engine's draws hook returned.
#' @param backend The engine name.
#' @param expected The canonical variables the model implies.
#' @return `draws`, unchanged, or does not return.
#' @noRd
#' @keywords internal
.fb_socket_check_draws <- function(draws, backend, expected) {
  problem <- NULL
  if (!inherits(draws, "draws_array")) {
    problem <- paste0(
      "returned an object of class ",
      paste(class(draws), collapse = "/"),
      ", not a posterior::draws_array"
    )
  } else {
    missing_vars <- setdiff(expected, posterior::variables(draws))
    if (length(missing_vars) > 0L) {
      shown <- utils::head(missing_vars, 12L)
      problem <- paste0(
        "returned no draws for ",
        paste0("`", shown, "`", collapse = ", "),
        if (length(missing_vars) > length(shown)) {
          paste0(" and ", length(missing_vars) - length(shown), " more")
        }
      )
    }
  }
  if (is.null(problem)) {
    return(draws)
  }
  stop(.fb_refusal_condition(
    reason_code = "socket_draws_not_canonical",
    message = paste0(
      "The draws hook of backend = \"",
      backend,
      "\" ",
      problem,
      ". A socket engine returns a posterior::draws_array under the ",
      "canonical names: the fixed-effect columns, sigma, sd_<group> and ",
      "r_<group>[<level>]."
    ),
    family_class = "flexybayes_socket_refusal",
    backend = backend,
    variables = setdiff(
      expected,
      tryCatch(
        posterior::variables(draws),
        error = function(e) character(0)
      )
    )
  ))
}


#' The convergence record of a fit read from its draws alone
#'
#' @param draws A `draws_array`.
#' @return A list in the shape the Stan route records, with the sampler's
#'   own fields (`n_divergent`, `n_max_treedepth`, `max_treedepth`, `ebfmi`)
#'   `NA`, since the draws do not carry them.
#' @noRd
#' @keywords internal
.fb_draws_convergence <- function(draws) {
  summ <- posterior::summarise_draws(
    draws,
    rhat = posterior::rhat,
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
  psrf <- matrix(
    c(summ$rhat, rep(NA_real_, nrow(summ))),
    nrow = nrow(summ),
    ncol = 2L,
    dimnames = list(summ$variable, c("Point est.", "Upper C.I."))
  )
  list(
    gelman = list(psrf = psrf),
    n_eff = stats::setNames(summ$ess_bulk, summ$variable),
    n_eff_tail = stats::setNames(summ$ess_tail, summ$variable),
    n_divergent = NA_integer_,
    n_max_treedepth = NA_integer_,
    max_treedepth = NA_real_,
    ebfmi = NA_real_
  )
}


#' Fit a model through a socket engine's hooks
#'
#' Calls the engine's emit, run and draws hooks in turn, checks the draws,
#' reads the priors back when the engine has that hook, and assembles the
#' fit.
#'
#' @param entry The engine's registry entry.
#' @param fb The `fb_terms` object.
#' @param data The analysis data.
#' @param settings The sampler settings: `seed`, `chains`, `warmup`,
#'   `n_samples` and `control`.
#' @param call_info The call record.
#' @param the_call The recorded call.
#' @return A `flexybayes_socket` fit.
#' @noRd
#' @keywords internal
.fb_fit_via_hooks <- function(entry, fb, data, settings, call_info, the_call) {
  name <- entry$name
  started <- proc.time()[["elapsed"]]
  program <- entry$emit(fb, data, settings)
  raw <- entry$run(program, data, settings)
  draws <- entry$draws(raw)
  run_time <- proc.time()[["elapsed"]] - started

  design <- fb_fixed_design(.fb_to_fixed_only_formula(fb), data)
  X <- design$X
  attr(X, "assign") <- NULL
  attr(X, "contrasts") <- NULL
  rownames(X) <- NULL
  y <- as.numeric(stats::model.response(design$frame))
  fixed_names <- colnames(X)
  groups <- vapply(fb$random_terms, `[[`, character(1), "var")

  draws <- .fb_socket_check_draws(
    draws,
    name,
    .fb_socket_expected_variables(fb, fixed_names)
  )
  prior_readback <- if (is.function(entry$prior_readback)) {
    entry$prior_readback(program, raw)
  }

  dm <- posterior::as_draws_matrix(draws)
  dm_plain <- matrix(
    unclass(dm),
    nrow = nrow(dm),
    dimnames = list(NULL, posterior::variables(dm))
  )

  # Fixed effects and the linear predictor's posterior mean ----------------
  fixed_draws <- dm_plain[, fixed_names, drop = FALSE]
  coefs <- colMeans(fixed_draws)
  vcov_mx <- stats::cov(fixed_draws)
  eta <- as.numeric(X %*% coefs)
  for (term in fb$random_terms) {
    cols <- sprintf("r_%s[%s]", term$var, term$var_levels)
    u <- colMeans(dm_plain[, cols, drop = FALSE])
    idx <- match(as.character(data[[term$var]]), term$var_levels)
    # A dense indicator, so a row whose level is missing contributes NA.
    Z <- outer(idx, seq_along(term$var_levels), `==`) * 1
    eta <- eta + as.numeric(Z %*% u)
  }
  eta <- unname(eta)
  glm_obj <- structure(
    list(
      coefficients = coefs,
      fitted.values = eta,
      linear.predictors = eta,
      residuals = y - eta,
      family = stats::gaussian(),
      formula = .fb_to_fixed_only_formula(fb),
      data = data,
      y = y
    ),
    class = c("flexybayes_glm", "list"),
    posterior_vcov = vcov_mx,
    posterior_draws = fixed_draws
  )

  components <- c(
    paste0("sd_", groups),
    intersect("sigma", colnames(dm_plain))
  )
  extras <- structure(
    list(
      fb_terms = fb,
      call_info = call_info,
      run_time = run_time,
      fingerprint = .fb_model_fingerprint(
        fb,
        data,
        prior_vc_sd = call_info$prior_vc_sd
      ),
      model_info = list(
        n_obs = length(y),
        n_fixed = length(fixed_names),
        n_random = length(groups),
        n_params = ncol(dm_plain),
        family = fb$family,
        link = fb$link,
        fixed_names = fixed_names
      ),
      the_call = the_call,
      variance_comps = .fb_stan_variance_comps(dm_plain, components),
      convergence = .fb_draws_convergence(draws),
      engine = list(
        name = name,
        version = NA_character_,
        descriptor_schema = 1L
      ),
      prior_readback = prior_readback
    ),
    class = "flexybayes_extras"
  )

  structure(
    list(
      draws = draws,
      glm = glm_obj,
      fb = fb,
      data = data,
      extras = extras
    ),
    class = c("flexybayes_socket", "flexybayes", "list")
  )
}


#' The convergence verdict of a socket engine's fit
#'
#' R-hat, bulk ESS and tail ESS are read from the draws against the
#' package's thresholds. The sampler's own diagnostics are not recorded, and
#' the reasons say so.
#'
#' @param fit A `flexybayes_socket` fit.
#' @return The verdict list every engine's verdict returns.
#' @noRd
#' @keywords internal
.fb_conv_verdict_socket <- function(fit) {
  d <- .fb_brms_diagnostics(fit)
  conv <- fit$extras$convergence
  ok <- d$ok
  reasons <- d$reasons

  tail_ess <- .fb_drop_bookkeeping(conv$n_eff_tail %||% numeric(0))
  tail_ess <- tail_ess[is.finite(tail_ess)]
  min_ess_tail <- if (length(tail_ess) > 0L) min(tail_ess) else NA_real_
  if (is.finite(min_ess_tail) && min_ess_tail < .FB_CONV_ESS_MIN) {
    ok <- FALSE
    reasons <- c(
      reasons,
      sprintf(
        "min tail ESS %.0f is below %d",
        min_ess_tail,
        as.integer(.FB_CONV_ESS_MIN)
      )
    )
  }
  reasons <- c(
    reasons,
    paste0(
      "engine \"",
      fit$extras$engine$name,
      "\" records no sampler diagnostics (divergences, E-BFMI, treedepth); ",
      "the verdict reads the draws alone"
    )
  )

  list(
    engine = fit$extras$engine$name,
    ok = ok,
    reasons = as.character(reasons),
    evidence = list(
      mode_status = NA_real_,
      mlik = NA_real_,
      numerical_confirm = NA,
      max_rhat = d$max_rhat,
      min_ess_bulk = d$min_ess_bulk,
      n_divergent = NA_integer_,
      min_ess_tail = min_ess_tail,
      min_ebfmi = NA_real_,
      n_max_treedepth = NA_integer_,
      max_treedepth = NA_real_
    )
  )
}


# --- methods ------------------------------------------------------------ #

#' Draws of a socket engine's fit
#'
#' @param x,fit A `flexybayes_socket` fit.
#' @param n_draws Accepted for compatibility with the other engines'
#'   methods. The draws are those the engine returned.
#' @param ... For `fb_as_draws_simple()`, `n_samples` is refused with
#'   `method_argument_not_supported`. Ignored elsewhere.
#' @return A \pkg{posterior} draws object, or for `fb_as_draws_simple()` a
#'   named list of draw vectors.
#' @noRd
#' @keywords internal
#' @exportS3Method posterior::as_draws
as_draws.flexybayes_socket <- function(x, n_draws = 1000L, ...) {
  x$draws
}

#' @noRd
#' @exportS3Method posterior::as_draws_df
as_draws_df.flexybayes_socket <- function(x, n_draws = 1000L, ...) {
  posterior::as_draws_df(x$draws)
}

#' @noRd
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.flexybayes_socket <- function(x, n_draws = 1000L, ...) {
  posterior::as_draws_matrix(x$draws)
}

# The fixed-effect intervals come from the `$glm` shim's draws, as on the
# native Stan route, and summary() reaches them through tidy().
#' @noRd
#' @export
confint.flexybayes_socket <- function(object, parm = NULL, level = 0.95, ...) {
  confint.flexybayes_stan(object, parm = parm, level = level, ...)
}

#' @noRd
#' @export
fb_as_draws_simple.flexybayes_socket <- function(fit, ...) {
  if ("n_samples" %in% names(list(...))) {
    .fb_refuse_method_argument(
      "fb_as_draws_simple() on a fit from a socket engine",
      "n_samples",
      "it returns every draw the engine returned."
    )
  }
  m <- posterior::as_draws_matrix(fit$draws)
  cols <- posterior::variables(m)
  stats::setNames(
    lapply(seq_along(cols), function(j) as.numeric(m[, j])),
    cols
  )
}


# --- refusal registry ---------------------------------------------------- #

# The engine socket's two refusals. Both are thrown in this file and
# triggered in tests/testthat/test-socket-refusals.R.
.populate_refusal_registry_socket <- function() {
  .register_refusal(
    reason_code = "socket_engine_cannot_fit",
    description = paste0(
      "An engine registered through the engine socket was asked to fit a ",
      "model its capability check refuses, or one with a known ",
      "relationship matrix, which the socket does not pass to an engine. ",
      "The request is refused before the engine runs."
    ),
    message_template = "%s: backend = \"%s\" cannot fit this model: %s.",
    registered_in_adr = "0.20.0 engine socket",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  .register_refusal(
    reason_code = "socket_draws_not_canonical",
    description = paste0(
      "The draws hook of an engine registered through the engine socket ",
      "returned something other than a posterior::draws_array, or draws ",
      "missing a canonical variable the model implies. The missing ",
      "variables are named, and no fit is assembled from the draws."
    ),
    message_template = paste0(
      "%s: the draws hook of backend = \"%s\" returned no draws for %s."
    ),
    registered_in_adr = "0.20.0 engine socket",
    plan_field = NA_character_,
    since_version = "0.20.0"
  )

  invisible(NULL)
}
