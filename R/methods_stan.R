# methods_stan.R, the methods a native Stan fit needs beyond the parent's.
#
# A `flexybayes_stan` fit carries the `$glm` shim, the variance-component
# table and the convergence record the parent `flexybayes` methods read, so
# print(), summary(), coef(), ranef(), vcov(), fitted() and residuals() are
# the parent's. The methods here are those whose parent reads an engine's
# own slots or refuses: confint(), prior_summary(), canonical_names(),
# fb_as_draws_simple() and the posterior draws generics. predict() and
# fb_log_posterior() refuse by name until the native route has them.
# fitted() and residuals() are the parent's on a fit with no fa term and
# refuse on one that has it.

#' Methods for a fit on the native Stan route
#'
#' A fit made with `backend = "stan"` has class
#' `c("flexybayes_stan", "flexybayes", "list")`. Most generics reach the
#' shared `flexybayes` methods. These are the ones the native route
#' answers itself.
#'
#' The route fits a Gaussian response with the identity link, written in
#' ASReml syntax. On the random side it fits `id()` (also written as a bare
#' factor, `ide()` or `idv()`), `diag()`, `idh()`, `at()`, `us()`,
#' `corgh()`, the full-order `chol(f)` and the banded `chol(f, k)`, `cor()`
#' and `corh()` over a grouping factor, `ar1()` and the AR1 x AR1 field, a
#' known relationship matrix `vm(g, K)` (with `ide(g)` beside it if
#' wanted), `str()`, a plain interaction `A:B` of two factors, and the
#' Kronecker product of an outer `diag()`, `idh()`, `at()`, `us()`,
#' `corgh()`, `chol()`, `cor()`, `corh()` or `ar1()` structure with an inner
#' `id()`, `vm(g, K)` or `ar1()` structure. On the residual side it fits
#' `units`, `dsum(~ units | f)`, the AR1 x AR1 field with no nugget,
#' `dsum(~ ar1(f):ar1(g) | s)`, `ar1v()` and `ar1h()`. Any other part of a
#' model is refused by name, the bar term `(1 | g)` and an interaction of
#' three factors included. `backend = "auto"` sends a model here
#' when it has a structure only this route fits (see the `backend` argument
#' of [flexybayes()]). Every prior the program states is listed by
#' `prior_summary()`.
#'
#' The draws carry canonical names: `(Intercept)` and the other
#' fixed-effect columns as [stats::model.matrix()] names them, `sigma` for
#' the residual standard deviation, `sd_<group>` for each random term's
#' standard deviation, and `r_<group>[<level>]` for each level's random
#' effect. A known relationship matrix `vm(g, K)` takes `sd_vm_<g>` and
#' `r_vm_<g>[<level>]`, the names every engine gives it, so
#' `vm(g, K) + ide(g)` reports the two terms apart. A term with one
#' standard deviation per level of a factor `f`
#' over a grouping factor `g` (`diag()`, `idh()`, `at()`, `us()`,
#' `corh()`) names them `sd_<g>__<f><level>`, and its correlations
#' `cor_<g>__<f><level>__<f><level>` (`us()`) or `cor_<g>__<f>` (`cor()`,
#' `corh()`). `cor(f):g` has one standard deviation, `sd_<f>:<g>`, and so
#' does a plain interaction `f:g`, which has one effect for each pair of
#' levels of `f` and `g` that occurs in the data. An AR1
#' term's standard deviation is `sd_spatial` and its correlations
#' `rho_<factor>`. The effects of a term over two factors are
#' `r_<f>:<g>[<level of f>:<level of g>]`.
#'
#' The residual takes the same names. `dsum(~ units | f)` has one standard
#' deviation per level, `sigma_<level>`. An AR1 x AR1 residual with no
#' nugget is the field alone, `sd_spatial` and `rho_<factor>`, with no
#' `sigma`; inside `dsum(ar1(f):ar1(g) | s)` each name carries the
#' suffix `__<s><level>`. `ar1v()` has the one `sd_spatial`, and `ar1h(f)`
#' beside `g` one standard deviation per level of `f`,
#' `sd_<g>__<f><level>`. Missing plots in the field are sampled with the
#' other parameters and carry no canonical name. `as_draws()` returns a
#' `draws_array` and keeps the chains, so `posterior::as_draws_array()`
#' does too.
#'
#' @param object,x,fit A `flexybayes_stan` fit.
#' @param parm Fixed-effect names to return, or `NULL` (the default) for
#'   all.
#' @param level Credible level, as a proportion.
#' @param drop `TRUE` to leave the draws with no canonical name out of the
#'   unmapped list.
#' @param n_draws Accepted for compatibility with the other engines'
#'   methods. The draws are those the sampler kept.
#' @param ... For `fb_as_draws_simple()`, `n_samples` is refused with
#'   `method_argument_not_supported`. Ignored elsewhere.
#' @returns `confint()`: a matrix of posterior quantiles, one row per
#'   fixed effect. `prior_summary()`: a `prior_summary_flexybayes` object.
#'   `canonical_names()`: the name map. `fb_as_draws_simple()`: a named list
#'   of draw vectors under the program's names. The draws generics: a
#'   \pkg{posterior} draws object. `predict()` and `fb_log_posterior()`
#'   refuse.
#' @name flexybayes_stan
NULL

#' @rdname flexybayes_stan
#' @export
confint.flexybayes_stan <- function(object, parm = NULL, level = 0.95, ...) {
  draws <- attr(object$glm, "posterior_draws")
  alpha <- 1 - level
  probs <- c(alpha / 2, 1 - alpha / 2)
  out <- t(apply(draws, 2L, stats::quantile, probs = probs, names = FALSE))
  if (ncol(draws) == 0L) {
    out <- matrix(numeric(0), 0L, 2L)
  }
  rownames(out) <- colnames(draws)
  colnames(out) <- paste0(round(probs * 100, 1), "%")
  if (!is.null(parm)) {
    out <- out[parm, , drop = FALSE]
  }
  out
}

#' @rdname flexybayes_stan
#' @export
#' @exportS3Method rstantools::prior_summary
prior_summary.flexybayes_stan <- function(object, ...) {
  out <- .prior_summary_impl(
    object,
    backend_label = "stan",
    declaration_only = FALSE
  )
  # With the scalar pair the program states normal(0, prior_fixed_sd) on
  # every coefficient whether or not the call wrote the argument; with an
  # fb_prior() and no `prior_fixed_sd` in the call it states no prior on
  # them, so each is flat. This text is printed only when the call left
  # `prior_fixed_sd` unsupplied.
  fixed_sd <- .fb_fit_ir(object)$priors$fixed_sd
  out$fixed_sd_engine_default <- if (is.numeric(fixed_sd)) {
    paste0(
      "normal(0, ",
      .fmt_num(fixed_sd),
      "), the argument's default, on each one, intercept included"
    )
  } else {
    "flat on each coefficient, intercept included; the program states no prior on them"
  }
  # A native module states the prior on each correlation it fits, and the
  # read-back lists it, so a correlation the shared walker records as the
  # engine's own default carries this package's prior here.
  if (length(out$engine_default) > 0L && !is.null(out$slots)) {
    stated <- out$slots$source == "package" &
      grepl("lkj|uniform", out$slots$emitted)
    keys <- paste0("cor_", out$slots$target_key[stated])
    out$engine_default <- out$engine_default[
      !names(out$engine_default) %in% keys
    ]
  }
  out
}

#' The prior cells of a native fit's variance-component table, read back
#'
#' Every parameter of a native program carries a prior the program states,
#' and the fit's read-back lists each one. A cell the declaration alone
#' leaves as `"engine default"` or `"legacy scalar bridge"` is replaced by
#' the prior read back on the parameter its component is drawn from. A
#' correlation matrix `Omega_<k>` is built from the sampled `Lcorr_<k>`,
#' whose slot carries its prior. The Cholesky parameters `U_<k>` and `D_<k>`
#' of a full-order chol() term are built from both `sd_<k>` and `Lcorr_<k>`,
#' and their cell names the two priors, joined by "and". Those of a banded
#' chol(f, k) term are built from one parameter each: `U_<k>` from the band
#' `lband_<k>` and `D_<k>` from `sd_<k>`.
#'
#' @param object A `flexybayes_stan` fit.
#' @param ps Its `prior_summary()`.
#' @param components Canonical component names.
#' @param cells The cells from the declaration, one per component.
#' @return `cells`, with those cells replaced.
#' @noRd
#' @keywords internal
.fb_stan_varcomp_slot_priors <- function(object, ps, components, cells) {
  slots <- ps$slots
  if (!is.data.frame(slots) || !nrow(slots)) {
    return(cells)
  }
  slots <- slots[slots$source == "package", , drop = FALSE]
  map <- .mapper_stan(object, .fb_fit_ir(object))$map
  param <- sub("\\[.*$", "", names(map))
  param <- sub("^Omega_", "Lcorr_", param)
  chol <- grepl("^[UD]_[0-9]+$", param)
  sources <- as.list(param)
  sources[chol] <- lapply(param[chol], function(p) {
    k <- sub("^[UD]_", "", p)
    if (!paste0("stan:lband_", k) %in% slots$slot_id) {
      return(paste0(c("sd_", "Lcorr_"), k))
    }
    paste0(if (startsWith(p, "U_")) "lband_" else "sd_", k)
  })
  stated <- character(0)
  for (s in ps$fb_prior$specs %||% list()) {
    stated[[.fb_manifest_spec_input_id(s)]] <- .fb_prior_spec_string(s)
  }
  for (j in which(cells %in% c("engine default", "legacy scalar bridge"))) {
    k <- match(components[[j]], unname(map))
    if (is.na(k)) {
      next
    }
    rows <- match(paste0("stan:", sources[[k]]), slots$slot_id)
    if (anyNA(rows)) {
      next
    }
    cells[[j]] <- paste(
      vapply(
        rows,
        function(row) {
          input <- slots$input_id[[row]]
          if (!is.na(input) && input %in% names(stated)) {
            unname(stated[[input]])
          } else {
            sub("^fb_", "", slots$emitted[[row]])
          }
        },
        character(1L)
      ),
      collapse = " and "
    )
  }
  cells
}

#' @rdname flexybayes_stan
#' @export
canonical_names.flexybayes_stan <- function(fit, drop = FALSE, ...) {
  res <- .mapper_stan(fit, .fb_fit_ir(fit))
  res$source <- "registry"
  .maybe_attach_unmapped(res, fit, drop, backend = "stan")
}

#' @rdname flexybayes_stan
#' @export
fb_as_draws_simple.flexybayes_stan <- function(fit, ...) {
  if ("n_samples" %in% names(list(...))) {
    .fb_refuse_method_argument(
      "fb_as_draws_simple() on a native Stan fit",
      "n_samples",
      paste0(
        "it returns every draw the sampler stored; the fit's `n_samples` ",
        "and `chains` set how many there are."
      )
    )
  }
  map <- .mapper_stan(fit, .fb_fit_ir(fit))$map
  m <- posterior::as_draws_matrix(posterior::subset_draws(
    fit$stan$draws(format = "draws_array"),
    variable = names(map)
  ))
  cols <- posterior::variables(m)
  stats::setNames(
    lapply(seq_along(cols), function(j) as.numeric(m[, j])),
    cols
  )
}

#' @rdname flexybayes_stan
#' @exportS3Method posterior::as_draws
as_draws.flexybayes_stan <- function(x, n_draws = 1000L, ...) {
  .fb_stan_canonical_draws(x)
}

#' @rdname flexybayes_stan
#' @exportS3Method posterior::as_draws_df
as_draws_df.flexybayes_stan <- function(x, n_draws = 1000L, ...) {
  posterior::as_draws_df(.fb_stan_canonical_draws(x))
}

#' @rdname flexybayes_stan
#' @exportS3Method posterior::as_draws_matrix
as_draws_matrix.flexybayes_stan <- function(x, n_draws = 1000L, ...) {
  posterior::as_draws_matrix(.fb_stan_canonical_draws(x))
}

#' @rdname flexybayes_stan
#' @export
predict.flexybayes_stan <- function(object, ...) {
  .fb_stan_method_unavailable("predict()", ...)
}

#' @rdname flexybayes_stan
#' @export
fitted.flexybayes_stan <- function(object, ...) {
  .fb_stan_fa_refuse_method(object, "fitted()")
  NextMethod()
}

#' @rdname flexybayes_stan
#' @export
residuals.flexybayes_stan <- function(object, ...) {
  .fb_stan_fa_refuse_method(object, "residuals()")
  NextMethod()
}

#' @rdname flexybayes_stan
#' @export
fb_log_posterior.flexybayes_stan <- function(fit, ...) {
  .fb_c4_abstain(
    backend = "the native Stan backend",
    detail = paste0(
      "The native route's log density is checked against an independent ",
      "evaluation before it is offered as a C4 producer, and that check ",
      "is not in this version."
    )
  )
}


#' Refuse a row-by-row method on a fit with an fa term
#'
#' @param object A `flexybayes_stan` fit.
#' @param what The call, as the user wrote it.
#' @return `NULL`, invisibly, on a fit with no fa term; otherwise does not
#'   return.
#' @noRd
#' @keywords internal
.fb_stan_fa_refuse_method <- function(object, what) {
  ir <- .fb_fit_ir(object)
  i <- .fb_stan_fa_position(ir)
  if (is.na(i)) {
    return(invisible(NULL))
  }
  stop(.fb_refusal_condition(
    reason_code = "fa_method_not_available",
    message = paste0(
      what,
      " is not available on a fit with ",
      .fb_fa_spelling(ir$random_terms[[i]]),
      ". The effects of that term are integrated out of the likelihood, ",
      "so the linear predictor leaves them out, and a value read from it ",
      "row by row would describe a different model. summary(fit) gives the ",
      "term's genotype covariance, and coef(fit, what = \"random\") its ",
      "effects given the data."
    ),
    method = what
  ))
}


#' Refuse a method the native Stan route does not have yet
#'
#' @param what The call, as the user wrote it.
#' @param ... The call's further arguments, which are not read.
#' @return Does not return.
#' @noRd
#' @keywords internal
.fb_stan_method_unavailable <- function(what, ...) {
  stop(.fb_refusal_condition(
    reason_code = "native_stan_method_unavailable",
    message = paste0(
      what,
      " is not available on a fit from the native Stan route in this ",
      "version.\n  Refit with backend = \"inla\" or backend = \"brms\" ",
      "to use it."
    )
  ))
}


#' The random-effect table of a native Stan fit
#'
#' An fa term's block is drawn on demand ([.fb_stan_fa_random()]) and named
#' as the term was written. A term whose module names its own draws
#' (`draw_names()`) is reported under the group and levels of its effects'
#' names, `r_<group>[<level>]`. A native fit's residual field (the
#' nugget-free separable residual) is the model's residual, not a random
#' effect, and has no block.
#'
#' @param object A `flexybayes_stan` fit, or a fit from a socket engine.
#' @param draws The fit's canonical draws.
#' @return A named list of data frames, one per grouping factor, in the
#'   columns every engine's table has.
#' @noRd
#' @keywords internal
.fb_random_stan <- function(object, draws = .fb_stan_canonical_draws(object)) {
  ir <- .fb_fit_ir(object)
  if (inherits(object, "flexybayes_stan")) {
    ir$random_terms <- Filter(function(t) !isTRUE(t$residual), ir$random_terms)
  }
  if (length(ir$random_terms) == 0L) {
    return(list())
  }
  dm <- posterior::as_draws_matrix(draws)
  effects <- .fb_stan_module_effect_names(object, ir)
  groups <- vapply(
    seq_along(ir$random_terms),
    function(i) {
      term <- ir$random_terms[[i]]
      if (identical(term$type, "fa_gxe")) {
        return(.fb_fa_spelling(term))
      }
      if (is.null(effects[[i]])) {
        return(term$var)
      }
      sub("^r_(.*)\\[.*$", "\\1", effects[[i]][[1L]])
    },
    character(1)
  )
  out <- lapply(seq_along(ir$random_terms), function(i) {
    term <- ir$random_terms[[i]]
    if (identical(term$type, "fa_gxe")) {
      return(.fb_stan_fa_random(object))
    }
    if (is.null(effects[[i]])) {
      levels <- term$var_levels
      cols <- sprintf("r_%s[%s]", term$var, levels)
    } else {
      cols <- effects[[i]]
      levels <- sub("^r_.*\\[(.*)\\]$", "\\1", cols)
    }
    x <- unclass(dm[, cols, drop = FALSE])
    .fb_random_rows(
      group = groups[[i]],
      level = levels,
      estimate = colMeans(x),
      std_error = apply(x, 2L, stats::sd),
      conf_low = apply(x, 2L, stats::quantile, probs = 0.025, names = FALSE),
      conf_high = apply(x, 2L, stats::quantile, probs = 0.975, names = FALSE)
    )
  })
  names(out) <- groups
  out
}


#' The effect names a native module states for each random term
#'
#' @param object A `flexybayes_stan` fit, or a fit from a socket engine.
#' @param ir Its `fb_terms` object, whose correlated terms are filled here
#'   from the fit's data.
#' @return A list with one element per random term: the canonical names of
#'   the term's effects in program order when its module carries
#'   `draw_names()`, and `NULL` otherwise and on a socket engine's fit.
#' @noRd
#' @keywords internal
.fb_stan_module_effect_names <- function(object, ir) {
  none <- vector("list", length(ir$random_terms))
  if (!inherits(object, "flexybayes_stan")) {
    return(none)
  }
  ir <- .fb_stan_cov_fill(ir, object$data)
  modules <- .fb_stan_modules()[.fb_stan_term_module_ids(ir)]
  lapply(seq_along(ir$random_terms), function(i) {
    if (is.null(modules[[i]]$draw_names) || isTRUE(modules[[i]]$marginal)) {
      return(NULL)
    }
    unname(modules[[i]]$draw_names(ir, i)$effects)
  })
}
