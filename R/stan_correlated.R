# stan_correlated.R, the native Stan modules of the correlated covariance
# structures: an outer covariance among the levels of one factor (us, cor,
# corh) and the first-order autoregressive correlation (ar1), each by the
# identity on an inner factor's levels.
#
# corgh(f):g and chol(f):g are us(f):g under the names ASReml gives them.
# They are one model with one prior: the us module lowers all three, reads
# `term$param` to choose what it reports, and reports corgh() as us()
# (standard deviations and correlations) and the full-order chol() as
# ASReml's Cholesky parameters, G = U D U' with U unit lower triangular and
# D diagonal. A banded chol(f, k):g, k below w - 1 for w levels, has its
# own module (R/stan_chol_banded.R). chol(f, w - 1):g keeps every
# sub-diagonal band, so it is the full order and this module lowers it as
# chol(f):g.
#
# Every term here states its outer Cholesky factor and has the composer
# (R/stan_compose.R) form its effects, vec(U) = (I (x) L_outer) vec(Z), with
# the outer level fastest. The priors: a
# half-normal on every standard deviation (the model's variance prior), LKJ
# with shape 1 on the Cholesky factor of an unstructured correlation matrix,
# and a uniform prior on the admissible interval of a single correlation,
# (-1 / (w - 1), 1) for an equicorrelation among w levels and (-1, 1) for an
# AR1 correlation.
#
# A term's levels are read from the data before the program is written
# ([.fb_stan_cov_fill()]), since an equicorrelation's lower bound is written
# into the program as a number. Levels follow `levels(factor(x))`: a
# factor's own level order, and sorted values for a character or numeric
# column. An AR1 correlation runs over the levels in that order, as on INLA
# (R/emit_inla.R reads `as.integer(factor(x))`), so the levels 1, 2 and 5
# are three consecutive positions and the character levels "10" and "2"
# are ordered "10" before "2".

# The kind of correlated term each IR term is, or NA.
.fb_stan_cc_kind <- function(term) {
  type <- term$type %||% ""
  if (identical(type, "us_gxe")) {
    return("us")
  }
  if (
    identical(type, "interaction_generic") &&
      identical(term$left$type, "cor") &&
      (term$right$type %||% "") %in% c("simple", "id", "ide")
  ) {
    return("cor")
  }
  if (identical(type, "corh_gxe")) {
    return("corh")
  }
  if (
    type %in%
      c("ar1", "ar1_spatial") &&
      !isTRUE(term$residual) &&
      is.null(term$at_var)
  ) {
    return("ar1")
  }
  NA_character_
}


#' The outer and inner variables of a correlated term
#'
#' @param term A term [.fb_stan_cc_kind()] accepts.
#' @return A list: `outer`, the variable the covariance runs over, and
#'   `inner`, the variable it is repeated over, `NULL` for a one-factor
#'   term.
#' @noRd
#' @keywords internal
.fb_stan_cc_vars <- function(term) {
  switch(
    term$type,
    us_gxe = ,
    corh_gxe = list(outer = term$outer, inner = term$inner),
    ar1 = list(outer = term$var, inner = NULL),
    interaction_generic = list(outer = term$left$var, inner = term$right$var),
    ar1_spatial = list(outer = term$row_var, inner = term$col_var)
  )
}


#' The term as the user wrote it
#'
#' @param term A term [.fb_stan_cc_kind()] accepts.
#' @return A string.
#' @noRd
#' @keywords internal
.fb_stan_cc_spelling <- function(term) {
  if (.fb_term_native_only(term)) {
    return(.fb_native_only_spelling(term))
  }
  v <- .fb_stan_cc_vars(term)
  switch(
    .fb_stan_cc_kind(term),
    us = ,
    cor = ,
    corh = paste0(
      .fb_stan_cc_kind(term),
      "(",
      v$outer,
      ")",
      if (!is.null(v$inner)) paste0(":", v$inner)
    ),
    ar1 = .ar1_term_spelling(term)
  )
}


#' Record the levels of each correlated term from the data
#'
#' Each correlated term gains `stan_outer_levels` and `stan_inner_levels`
#' (`NULL` for a one-factor term). An outer factor with one level is
#' refused by name: it has no correlation to estimate. So is a us(),
#' corgh() or chol() term with no inner factor ([.fb_stan_us_bare_refuse()]).
#' A separable residual gains its sections and grids ([.fb_stan_sep_fill()]),
#' a composed term its levels and outer structure ([.fb_stan_kron_fill()]),
#' and an interaction term the levels of its interaction factor
#' ([.fb_stan_interaction_fill()]).
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @return The IR, its correlated terms filled.
#' @noRd
#' @keywords internal
.fb_stan_cov_fill <- function(ir, data) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (identical(term$type, "us")) {
      .fb_stan_us_bare_refuse(term)
    }
    if (is.na(.fb_stan_cc_kind(term))) {
      next
    }
    v <- .fb_stan_cc_vars(term)
    outer_levels <- if (identical(term$type, "us_gxe")) {
      term$outer_levels %||% levels(factor(data[[v$outer]]))
    } else {
      levels(factor(data[[v$outer]]))
    }
    if (length(outer_levels) < 2L) {
      .fb_stan_not_lowered(
        paste0(
          .fb_stan_cc_spelling(term),
          " over one level of ",
          v$outer
        ),
        instead = paste0(
          "A correlation needs two levels or more; with one level the ",
          "term is id(",
          v$outer,
          ")."
        )
      )
    }
    term$stan_outer_levels <- outer_levels
    term$stan_inner_levels <- if (!is.null(v$inner)) {
      levels(factor(data[[v$inner]]))
    }
    ir$random_terms[[i]] <- term
  }
  ir <- .fb_stan_kron_fill(.fb_stan_sep_fill(ir, data), data)
  .fb_stan_interaction_fill(ir, data)
}


#' Refuse an unstructured covariance with no inner factor
#'
#' us(f), corgh(f) or chol(f) written alone gives each level of f one
#' effect, so the w (w + 1) / 2 variances and covariances among the w
#' levels rest on one draw of w effects. ASReml writes the structure on an
#' interaction, us(f):g, and the native route fits that form.
#'
#' @param term A random term of type `"us"`.
#' @return Does not return.
#' @noRd
#' @keywords internal
.fb_stan_us_bare_refuse <- function(term) {
  written <- .fb_native_only_spelling(term)
  stop(.fb_refusal_condition(
    reason_code = "native_stan_us_without_inner_factor",
    message = paste0(
      written,
      " has no inner factor, so each level of ",
      term$var,
      " has one effect and the covariance among its levels rests on a ",
      "single draw of those effects. The native Stan route refuses it ",
      "instead of fitting it. Write ",
      written,
      ":g for the factor g the covariance is repeated over, or idh(",
      term$var,
      ") for one variance per level."
    ),
    written = written
  ))
}


#' A correlated term with its levels recorded
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return The term. Stops when its levels were not recorded.
#' @noRd
#' @keywords internal
.fb_stan_cc_term <- function(ir, i) {
  term <- ir$random_terms[[i]]
  if (is.null(term$stan_outer_levels)) {
    stop(
      "flexyBayes internal error: the levels of ",
      .fb_stan_cc_spelling(term),
      " were not read from the data before the program was written.",
      call. = FALSE
    )
  }
  term
}


#' A bound or interval end written as program text
#'
#' Seventeen significant digits, so the number the program reads is the
#' double R holds and a parameter's declared bound and its prior's support
#' are the same number.
#'
#' @param x A finite number.
#' @return A string.
#' @noRd
#' @keywords internal
.fb_stan_bound_text <- function(x) {
  if (x == round(x) && abs(x) < 1e9) {
    return(format(as.integer(x)))
  }
  sprintf("%.17g", x)
}


#' The admissible interval of a term's single correlation
#'
#' @param term A filled cor or corh term, or an ar1 term.
#' @return `c(lower, upper)`.
#' @noRd
#' @keywords internal
.fb_stan_cc_rho_interval <- function(term) {
  if (identical(.fb_stan_cc_kind(term), "ar1")) {
    return(c(-1, 1))
  }
  c(-1 / (length(term$stan_outer_levels) - 1L), 1)
}


#' The prior key of a correlated term's standard deviations
#'
#' The `sd(group = )` key the default prior walker gives the term
#' ([.fb_default_prior_targets()]): the inner factor of a two-factor term
#' with an outer covariance, and `spatial` for an AR1 field.
#'
#' @param term A term [.fb_stan_cc_kind()] accepts.
#' @return A string.
#' @noRd
#' @keywords internal
.fb_stan_cc_key <- function(term) {
  if (identical(.fb_stan_cc_kind(term), "ar1")) {
    return("spatial")
  }
  v <- .fb_stan_cc_vars(term)
  v$inner %||% v$outer
}


#' Whether a us term is written chol(f):g, reported by its Cholesky factors
#'
#' @noRd
#' @keywords internal
.fb_stan_cc_is_chol <- function(term) {
  identical(term$param, "chol")
}


#' Whether an ar1 term has a second AR1 correlation, along its inner factor
#'
#' @noRd
#' @keywords internal
.fb_stan_cc_ar1_col <- function(term) {
  identical(term$type, "ar1_spatial") && isTRUE(term$col_ar1)
}


#' The factors of correlated term i
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A list of the `outer` and `inner` factors.
#' @noRd
#' @keywords internal
.fb_stan_cc_factors <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  outer <- switch(
    .fb_stan_cc_kind(term),
    us = s("fb_us_factor(sd_%d, Lcorr_%d)"),
    cor = s("sd_%d * fb_equicor_factor(rho_%d, W_%d)"),
    corh = s("diag_pre_multiply(sd_%d, fb_equicor_factor(rho_%d, W_%d))"),
    ar1 = s("sd_%d * fb_ar1_factor(rho_%d, W_%d)")
  )
  inner <- if (.fb_stan_cc_ar1_col(term)) {
    .fb_stan_factor("dense", s("J_%d"), s("fb_ar1_factor(rho2_%d, J_%d)"))
  } else {
    .fb_stan_factor("identity", s("J_%d"))
  }
  list(outer = .fb_stan_factor("dense", s("W_%d"), outer), inner = inner)
}


#' The program fragments of correlated term i
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_cc_lower <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  kind <- .fb_stan_cc_kind(term)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  factors <- .fb_stan_cc_factors(ir, i)
  rho <- function(name) {
    interval <- .fb_stan_cc_rho_interval(term)
    sprintf(
      "  real<lower=%s, upper=%s> %s_%d;",
      .fb_stan_bound_text(interval[[1L]]),
      .fb_stan_bound_text(interval[[2L]]),
      name,
      i
    )
  }
  sd <- .fb_stan_sd_declaration(
    ir,
    s("sd_%d"),
    switch(
      kind,
      us = ,
      corh = s("  vector<lower=0>[W_%d] sd_%d;"),
      s("  real<lower=0> sd_%d;")
    )
  )
  correlation <- switch(
    kind,
    us = s("  cholesky_factor_corr[W_%d] Lcorr_%d;"),
    ar1 = c(rho("rho"), if (.fb_stan_cc_ar1_col(term)) rho("rho2")),
    rho("rho")
  )
  correlation_priors <- switch(
    kind,
    us = .fb_stan_prior_line(ir, s("Lcorr_%d")),
    ar1 = c(
      .fb_stan_prior_line(ir, s("rho_%d")),
      if (.fb_stan_cc_ar1_col(term)) .fb_stan_prior_line(ir, s("rho2_%d"))
    ),
    .fb_stan_prior_line(ir, s("rho_%d"))
  )
  list(
    data = s(c(
      "  int<lower=2> W_%d;",
      "  int<lower=1> J_%d;",
      "  array[N] int<lower=1, upper=W_%d * J_%d> idx_%d;"
    )),
    parameters = c(sd, correlation, s("  vector[W_%d * J_%d] z_%d;")),
    transformed = c(
      .fb_stan_compose(i, factors$outer, factors$inner),
      if (identical(kind, "us") && !.fb_stan_cc_is_chol(term)) {
        s(
          paste0(
            "  matrix[W_%d, W_%d] Omega_%d = ",
            "multiply_lower_tri_self_transpose(Lcorr_%d);"
          )
        )
      },
      if (.fb_stan_cc_is_chol(term)) {
        s(c(
          "  matrix[W_%d, W_%d] U_%d = fb_chol_unit_factor(sd_%d, Lcorr_%d);",
          "  vector[W_%d] D_%d = fb_chol_diagonal(sd_%d, Lcorr_%d);"
        ))
      }
    ),
    eta = s("  eta += u_%d[idx_%d];"),
    priors = c(
      .fb_stan_prior_line(ir, s("sd_%d")),
      correlation_priors,
      s("  target += std_normal_lpdf(z_%d);")
    )
  )
}


#' The program data of correlated term i
#'
#' Each row's effect is at position a + (b - 1) w of vec(U), with a its
#' level of the outer factor among w, and b its level of the inner factor.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list: `W_i`, `J_i` and `idx_i`. Refuses by name a value
#'   that is missing or outside the recorded levels.
#' @noRd
#' @keywords internal
.fb_stan_cc_data <- function(ir, i, data) {
  term <- .fb_stan_cc_term(.fb_stan_cov_fill(ir, data), i)
  v <- .fb_stan_cc_vars(term)
  w <- length(term$stan_outer_levels)
  a <- match(as.character(data[[v$outer]]), term$stan_outer_levels)
  b <- if (is.null(v$inner)) {
    rep(1L, nrow(data))
  } else {
    match(as.character(data[[v$inner]]), term$stan_inner_levels)
  }
  if (anyNA(a) || anyNA(b)) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      paste(c(v$outer, v$inner), collapse = " or "),
      " that is missing or outside its recorded levels"
    ))
  }
  # Under an r2d2m2() budget a per-level standard deviation's scaling
  # constant is its level's share of the rows, n_e / N; a level with no
  # rows would have C = 0. Only a us() term can have one: it keeps the
  # levels recorded when the model was specified (`term$outer_levels`),
  # where corh() reads its levels from these data, dropping unused ones.
  if (
    identical(.fb_stan_cc_kind(term), "us") &&
      .fb_stan_budget_sets(ir, sprintf("sd_%d", i))
  ) {
    empty <- term$stan_outer_levels[tabulate(a, w) == 0L]
    if (length(empty) > 0L) {
      .fb_stan_not_lowered(
        paste0(
          "an r2d2m2() budget over ",
          .fb_stan_cc_spelling(term),
          ", whose level ",
          empty[[1L]],
          " of ",
          v$outer,
          " has no rows in the data"
        ),
        instead = paste0(
          "Drop the unused level from ",
          v$outer,
          " (droplevels()), or fit the data the model was specified on."
        )
      )
    }
  }
  out <- list(w, max(length(term$stan_inner_levels), 1L), a + (b - 1L) * w)
  stats::setNames(out, paste0(c("W_", "J_", "idx_"), i))
}


#' The prior slots of correlated term i
#'
#' The standard deviations' row has no distribution: the model's variance
#' prior fills it ([.fb_stan_ir_prior_slots()]), keyed by
#' [.fb_stan_cc_key()]. The correlation rows carry the package's fixed
#' priors: `fb_lkj_corr_cholesky` with its shape in `scale`, and
#' `fb_uniform` with the interval's lower end in `location` and its upper
#' end in `scale`.
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return Slot rows in the columns of [.fb_stan_ir_prior_slots()].
#' @noRd
#' @keywords internal
.fb_stan_cc_prior_slots <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  kind <- .fb_stan_cc_kind(term)
  key <- .fb_stan_cc_key(term)
  interval <- .fb_stan_cc_rho_interval(term)
  rho_names <- if (identical(kind, "us")) {
    sprintf("Lcorr_%d", i)
  } else {
    sprintf(
      c("rho_%d", if (.fb_stan_cc_ar1_col(term)) "rho2_%d"),
      i
    )
  }
  n_rho <- length(rho_names)
  data.frame(
    parameter = c(sprintf("sd_%d", i), rho_names),
    section = "random",
    target_key = key,
    structure = c(kind, rep(paste0(kind, "_correlation"), n_rho)),
    input_id = NA_character_,
    distribution = c(
      NA_character_,
      rep(
        if (identical(kind, "us")) "fb_lkj_corr_cholesky" else "fb_uniform",
        n_rho
      )
    ),
    location = c(
      NA_real_,
      rep(if (identical(kind, "us")) NA_real_ else interval[[1L]], n_rho)
    ),
    scale = c(
      NA_real_,
      rep(if (identical(kind, "us")) 1 else interval[[2L]], n_rho)
    ),
    stringsAsFactors = FALSE
  )
}


#' The parameters of correlated term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_cc_reference_layout <- function(ir, i, data) {
  term <- .fb_stan_cc_term(.fb_stan_cov_fill(ir, data$frame), i)
  kind <- .fb_stan_cc_kind(term)
  w <- length(term$stan_outer_levels)
  j <- max(length(term$stan_inner_levels), 1L)
  interval <- .fb_stan_cc_rho_interval(term)
  rho <- list(size = 1L, lower = interval[[1L]], upper = interval[[2L]])
  sd <- list(size = if (kind %in% c("us", "corh")) w else 1L, lower = 0)
  z <- list(size = w * j, lower = -Inf)
  layout <- switch(
    kind,
    us = list(
      sd = sd,
      Lcorr = list(
        size = (w * (w - 1L)) %/% 2L,
        transform = "cholesky_corr",
        dim = w
      ),
      z = z
    ),
    ar1 = if (.fb_stan_cc_ar1_col(term)) {
      list(sd = sd, rho = rho, rho2 = rho, z = z)
    } else {
      list(sd = sd, rho = rho, z = z)
    },
    list(sd = sd, rho = rho, z = z)
  )
  # Under an r2d2m2() budget the standard deviations are not parameters of
  # the term: the fixed part sets them from their shares.
  if (.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
    layout$sd <- NULL
  }
  layout
}


#' The AR1 correlation matrix in dense R
#'
#' @noRd
#' @keywords internal
.fb_stan_reference_ar1 <- function(rho, n) {
  rho^abs(outer(seq_len(n), seq_len(n), "-"))
}


#' The dense log density and effects of correlated term i
#'
#' Written from the model: the outer covariance G is built as a matrix (an
#' unstructured covariance from its SDs and correlation matrix, an
#' equicorrelation (1 - rho) I + rho J scaled by its SDs, or the AR1
#' correlation rho^|a - b| scaled by its variance), the covariance of the
#' whole term is the Kronecker product with the inner factor's identity (or
#' its AR1 correlation), and the effects are its lower Cholesky factor, from
#' chol(), times the standardised effects. They reach the rows through a
#' dense indicator design over the cells, the outer level fastest.
#'
#' @noRd
#' @keywords internal
.fb_stan_cc_reference_density <- function(ir, i, theta, data) {
  term <- .fb_stan_cc_term(.fb_stan_cov_fill(ir, data$frame), i)
  kind <- .fb_stan_cc_kind(term)
  v <- .fb_stan_cc_vars(term)
  w <- length(term$stan_outer_levels)
  j <- max(length(term$stan_inner_levels), 1L)
  G_outer <- switch(
    kind,
    us = {
      omega <- theta$Lcorr %*% t(theta$Lcorr)
      diag(theta$sd, w) %*% omega %*% diag(theta$sd, w)
    },
    cor = theta$sd^2 * ((1 - theta$rho) * diag(w) + theta$rho),
    corh = diag(theta$sd, w) %*%
      ((1 - theta$rho) * diag(w) + theta$rho) %*%
      diag(theta$sd, w),
    ar1 = theta$sd^2 * .fb_stan_reference_ar1(theta$rho, w)
  )
  G_inner <- if (.fb_stan_cc_ar1_col(term)) {
    .fb_stan_reference_ar1(theta$rho2, j)
  } else {
    diag(j)
  }
  u <- drop(t(chol(kronecker(G_inner, G_outer))) %*% theta$z)

  cells <- paste(
    rep(term$stan_outer_levels, times = j),
    rep(term$stan_inner_levels %||% "", each = w),
    sep = "\r"
  )
  rows <- paste(
    as.character(data$frame[[v$outer]]),
    if (is.null(v$inner)) "" else as.character(data$frame[[v$inner]]),
    sep = "\r"
  )
  Z <- outer(rows, cells, "==")

  rho_prior <- switch(
    kind,
    us = .fb_stan_reference_prior(ir, sprintf("Lcorr_%d", i), theta$Lcorr),
    .fb_stan_reference_prior(ir, sprintf("rho_%d", i), theta$rho) +
      if (.fb_stan_cc_ar1_col(term)) {
        .fb_stan_reference_prior(ir, sprintf("rho2_%d", i), theta$rho2)
      } else {
        0
      }
  )
  list(
    eta = drop(Z %*% u),
    log_density = .fb_stan_reference_sd_prior(
      ir,
      sprintf("sd_%d", i),
      theta$sd
    ) +
      rho_prior +
      sum(stats::dnorm(theta$z, log = TRUE))
  )
}


#' The LKJ log density of a correlation Cholesky factor, in base R
#'
#' Written from Lewandowski, Kurowicka and Joe (2009): the density of a
#' K x K correlation matrix Omega is det(Omega)^(eta - 1) / c_K(eta), with
#' c_K(eta) = prod_{k = 1}^{K - 1} [2^(2 eta - 2 + K - k)
#' B(eta + (K - k - 1) / 2, eta + (K - k - 1) / 2)]^(K - k). On the Cholesky
#' factor L, with Omega = L L', the Jacobian is prod_{i = 2}^K L_ii^(K - i).
#'
#' @param L The Cholesky factor, lower triangular.
#' @param eta The shape.
#' @return The log density.
#' @noRd
#' @keywords internal
.fb_stan_reference_lkj <- function(L, eta) {
  K <- nrow(L)
  if (K < 2L) {
    return(0)
  }
  k <- seq_len(K - 1L)
  b <- eta + (K - k - 1) / 2
  log_c <- sum((K - k) * ((2 * eta - 2 + K - k) * log(2) + lbeta(b, b)))
  i <- 2:K
  -log_c + sum((K - i + 2 * eta - 2) * log(diag(L)[i]))
}


#' The shares of a correlated term in the r2d2m2() budget
#'
#' A us(f):g term (corgh(f):g and the full-order chol(f):g with it) and a
#' corh(f):g term have one standard deviation per level of f, so they take
#' one share per level; a cor(f):g or ar1 term has one standard deviation
#' and takes one share. The scaling constant is the expected marginal
#' variance of the term's contribution per unit variance, averaged over the
#' N rows (Ferrari and Ventrucci 2025, eq. 4; plan v0.2, section 2). Every
#' correlation matrix here has a unit diagonal, so a row in level e of f has
#' variance sd_e^2: C_e = n_e / N for a per-level standard deviation, and
#' C = 1 for a single one. The correlations keep their own priors outside
#' the budget. The program counts n_e / N in transformed data from
#' `idx_i`, whose level of f is `(idx_i - 1) % W_i + 1`; the reference
#' counts it from the data frame.
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A share entry, as [.fb_stan_budget_shares()] lists it.
#' @noRd
#' @keywords internal
.fb_stan_cc_budget_share <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  if (!.fb_stan_cc_kind(term) %in% c("us", "corh")) {
    return(.fb_stan_id_budget_share(ir, i))
  }
  outer <- .fb_stan_cc_vars(term)$outer
  lev <- term$stan_outer_levels
  list(
    parameter = sprintf("sd_%d", i),
    size = sprintf("W_%d", i),
    count = length(lev),
    declaration = sprintf("  vector<lower=0>[W_%d] sd_%d;", i, i),
    scale = sprintf("C_%d", i),
    scale_data = c(
      sprintf("  vector[W_%d] C_%d = rep_vector(0, W_%d);", i, i, i),
      "  for (n in 1:N) {",
      sprintf("    C_%d[((idx_%d[n] - 1) %% W_%d) + 1] += 1.0 / N;", i, i, i),
      "  }"
    ),
    reference = "sd",
    reference_scale = function(frame) {
      f <- as.character(frame[[outer]])
      tabulate(match(f, lev), length(lev)) / length(f)
    }
  )
}


#' The canonical names of correlated term i's draws
#'
#' Standard deviations and correlations take the names the INLA and brms
#' routes give the same quantities where one exists: `sd_<g>__<f><a>` and
#' `cor_<g>__<f><a>__<f><b>` for us(f):g, `sd_spatial` and `rho_<f>` for an
#' AR1 field. An equicorrelation's one correlation is `cor_<g>__<f>`, and
#' cor(f):g's one SD is `sd_<f>:<g>`. Effects are `r_<f>:<g>[<a>:<b>]`, or
#' `r_<f>[<a>]` for a one-factor term.
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_cc_draw_names <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  kind <- .fb_stan_cc_kind(term)
  v <- .fb_stan_cc_vars(term)
  lev <- term$stan_outer_levels
  w <- length(lev)
  key <- .fb_stan_cc_key(term)
  per_level <- paste0("sd_", key, "__", v$outer, lev)
  parameters <- switch(
    kind,
    us = if (.fb_stan_cc_is_chol(term)) {
      .fb_stan_cc_chol_names(term, i)
    } else {
      pairs <- which(lower.tri(diag(w)), arr.ind = TRUE)
      pairs <- pairs[order(pairs[, 2L], pairs[, 1L]), , drop = FALSE]
      c(
        stats::setNames(per_level, sprintf("sd_%d[%d]", i, seq_len(w))),
        stats::setNames(
          paste0(
            "cor_",
            key,
            "__",
            v$outer,
            lev[pairs[, 2L]],
            "__",
            v$outer,
            lev[pairs[, 1L]]
          ),
          sprintf("Omega_%d[%d,%d]", i, pairs[, 1L], pairs[, 2L])
        )
      )
    },
    cor = stats::setNames(
      c(
        paste0("sd_", v$outer, ":", v$inner),
        paste0("cor_", key, "__", v$outer)
      ),
      sprintf(c("sd_%d", "rho_%d"), i)
    ),
    corh = c(
      stats::setNames(per_level, sprintf("sd_%d[%d]", i, seq_len(w))),
      stats::setNames(paste0("cor_", key, "__", v$outer), sprintf("rho_%d", i))
    ),
    ar1 = {
      rho <- .fb_ar1_rho_names(term)
      out <- c(sd_spatial = "sd_spatial", rho = rho[["row"]])
      raw <- sprintf(c("sd_%d", "rho_%d"), i)
      if (.fb_stan_cc_ar1_col(term)) {
        out <- c(out, rho[["col"]])
        raw <- c(raw, sprintf("rho2_%d", i))
      }
      stats::setNames(unname(out), raw)
    }
  )
  cells <- if (is.null(v$inner)) {
    lev
  } else {
    paste0(
      rep(lev, times = length(term$stan_inner_levels)),
      ":",
      rep(term$stan_inner_levels, each = w)
    )
  }
  group <- paste(c(v$outer, v$inner), collapse = ":")
  list(
    parameters = parameters,
    effects = stats::setNames(
      sprintf("r_%s[%s]", group, cells),
      sprintf("u_%d[%d]", i, seq_along(cells))
    )
  )
}


#' The canonical names of a chol(f):g term's Cholesky parameters
#'
#' ASReml reports chol(f):g as the entries of G = U D U' under the names it
#' gives us(f):g, `<f>:<g>!<f>_<a>:<b>` for a >= b, the later level first,
#' holding `U[a, b]` for a > b and `D[a]` for a = b. Since those names mean a
#' covariance and a variance under us(), the native route names the two
#' kinds apart: `U_<g>__<f><a>__<f><b>` for `U[a, b]`, later level first as
#' ASReml lists it, and `D_<g>__<f><a>` for `D[a]`, in ASReml's order (by
#' row, then column).
#'
#' @param term A filled chol(f):g term.
#' @param i The term's position among the random terms.
#' @return Canonical names keyed by the program's names.
#' @noRd
#' @keywords internal
.fb_stan_cc_chol_names <- function(term, i) {
  v <- .fb_stan_cc_vars(term)
  lev <- term$stan_outer_levels
  w <- length(lev)
  key <- .fb_stan_cc_key(term)
  pairs <- which(lower.tri(diag(w), diag = TRUE), arr.ind = TRUE)
  pairs <- pairs[order(pairs[, 1L], pairs[, 2L]), , drop = FALSE]
  a <- pairs[, 1L]
  b <- pairs[, 2L]
  stats::setNames(
    ifelse(
      a == b,
      paste0("D_", key, "__", v$outer, lev[a]),
      paste0("U_", key, "__", v$outer, lev[a], "__", v$outer, lev[b])
    ),
    ifelse(
      a == b,
      sprintf("D_%d[%d]", i, a),
      sprintf("U_%d[%d,%d]", i, a, b)
    )
  )
}


#' Whether the us module takes a term
#'
#' It takes us(f):g, corgh(f):g and the full-order chol(f):g. With w
#' levels of f, chol(f, k):g is the full order for k = w - 1, where the
#' band holds every entry below the diagonal, and for k = w. chol(f, k):g
#' with k below w - 1 is left to the banded module (R/stan_chol_banded.R).
#'
#' @param term One IR term.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_stan_us_selects <- function(term) {
  if (!identical(.fb_stan_cc_kind(term), "us")) {
    return(FALSE)
  }
  if (!.fb_stan_cc_is_chol(term)) {
    return(TRUE)
  }
  w <- as.integer(term$n_outer %||% length(term$outer_levels))
  isTRUE(as.integer(term$rank) %in% c(w - 1L, w))
}


#' The manifest entry of a correlated covariance module
#'
#' @param id The module id.
#' @param file The module file under `inst/stan/functions/`.
#' @param term_types The IR term types it lowers.
#' @param kinds The kinds of term ([.fb_stan_cc_kind()]) it selects.
#' @param version The module's version.
#' @param parameterisations The parameterisation keys it lowers besides the
#'   plain spelling (R/emit_stan.R).
#' @param selects The term filter, by default the term's kind.
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_cc_module <- function(
  id,
  file,
  term_types,
  kinds = id,
  version = "1",
  parameterisations = "",
  selects = function(term) isTRUE(.fb_stan_cc_kind(term) %in% kinds)
) {
  list(
    id = id,
    kind = "covariance",
    version = version,
    stan_floor = "2.40.0",
    file = file,
    term_types = term_types,
    parameterisations = parameterisations,
    selects = selects,
    factors = .fb_stan_cc_factors,
    lower = .fb_stan_cc_lower,
    stan_data = .fb_stan_cc_data,
    budget_share = .fb_stan_cc_budget_share,
    prior_slots = .fb_stan_cc_prior_slots,
    draw_names = .fb_stan_cc_draw_names,
    reference_layout = .fb_stan_cc_reference_layout,
    reference_density = .fb_stan_cc_reference_density
  )
}
