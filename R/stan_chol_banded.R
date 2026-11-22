# stan_chol_banded.R, the native Stan module of the banded Cholesky
# covariance chol(f, k):g, k below w - 1 for the w levels of f.
#
# The covariance among the levels of f is G = U D U', with U unit lower
# triangular whose entries below the diagonal are zero outside its first k
# sub-diagonals, and D diagonal and positive. ASReml lists the same
# parameters under the names it gives us(f):g, `<f>:<g>!<f>_<a>:<b>`: U[a, b]
# for 0 < a - b <= k and D[a] for a = b. The term has w (k + 1) -
# k (k + 1) / 2 parameters, w in D and k w - k (k + 1) / 2 in the band.
#
# The program samples sqrt(D), one standard deviation per level, under the
# model's variance prior, as every standard deviation is, and the band
# entries of U, each under normal(0, 1), read by row and then by column.
# The term's outer Cholesky factor is U diag(sqrt(D)). The composer
# (R/stan_compose.R) forms its effects by the identity on g, and the
# composition module (R/stan_kronecker.R) by an inner vm() or ar1()
# structure. U and D are reported under the names the full-order chol()
# gives them, `U_<g>__<f><a>__<f><b>` and `D_<g>__<f><a>`, for the entries
# the band holds.
#
# With k = w - 1 the band covers every entry below the diagonal, so the
# term is the full order, as it is with k = w. The us module lowers both
# (R/stan_correlated.R) under the full-order names and priors.

#' Whether a term is chol(f, k):g with k below w - 1
#'
#' @param term One IR term.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_selects <- function(term) {
  if (!identical(.fb_stan_cc_kind(term), "us") || !.fb_stan_cc_is_chol(term)) {
    return(FALSE)
  }
  w <- term$n_outer %||% length(term$outer_levels)
  k <- term$rank
  !is.null(k) && isTRUE(as.integer(k) >= 1L && as.integer(k) < w - 1L)
}


#' The positions of the band entries of U
#'
#' @param w The number of levels.
#' @param k The number of sub-diagonal bands.
#' @return A two-column integer matrix of rows `a` and columns `b`, one row
#'   per entry with 0 < a - b <= k, by row and then by column.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_pairs <- function(w, k) {
  a <- rep(seq_len(w), times = w)
  b <- rep(seq_len(w), each = w)
  keep <- a > b & a - b <= k
  pairs <- cbind(a = a[keep], b = b[keep])
  pairs[order(pairs[, "a"], pairs[, "b"]), , drop = FALSE]
}


#' The factors of banded chol term i
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return A list of the `outer` and `inner` factors.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_factors <- function(ir, i) {
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  list(
    outer = .fb_stan_factor(
      "dense",
      s("W_%d"),
      s("diag_post_multiply(U_%d, sd_%d)")
    ),
    inner = .fb_stan_factor("identity", s("J_%d"))
  )
}


#' The program fragments of banded chol term i
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_lower <- function(ir, i) {
  .fb_stan_cc_term(ir, i)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  factors <- .fb_stan_chol_banded_factors(ir, i)
  list(
    data = s(c(
      "  int<lower=3> W_%d;",
      "  int<lower=1> J_%d;",
      "  int<lower=1, upper=W_%d - 2> B_%d;",
      "  array[N] int<lower=1, upper=W_%d * J_%d> idx_%d;"
    )),
    parameters = s(c(
      "  vector<lower=0>[W_%d] sd_%d;",
      "  vector[B_%d * W_%d - (B_%d * (B_%d + 1)) %/% 2] lband_%d;",
      "  vector[W_%d * J_%d] z_%d;"
    )),
    transformed = c(
      s(c(
        paste0(
          "  matrix[W_%d, W_%d] U_%d = ",
          "fb_chol_banded_unit(lband_%d, W_%d, B_%d);"
        ),
        "  vector[W_%d] D_%d = square(sd_%d);"
      )),
      .fb_stan_compose(i, factors$outer, factors$inner)
    ),
    eta = s("  eta += u_%d[idx_%d];"),
    priors = c(
      .fb_stan_prior_line(ir, s("sd_%d")),
      .fb_stan_prior_line(ir, s("lband_%d")),
      s("  target += std_normal_lpdf(z_%d);")
    )
  )
}


#' The program data of banded chol term i
#'
#' The correlated terms' data ([.fb_stan_cc_data()]) and the number of
#' bands, `B_i`.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list: `W_i`, `J_i`, `idx_i` and `B_i`.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_data <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  out <- .fb_stan_cc_data(ir, i, data)
  out[[sprintf("B_%d", i)]] <- as.integer(term$rank)
  out
}


#' The prior slots of banded chol term i
#'
#' The standard deviations' row has no distribution: the model's variance
#' prior fills it ([.fb_stan_ir_prior_slots()]), keyed by
#' [.fb_stan_cc_key()]. The band entries carry normal(0, 1).
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return Slot rows in the columns of [.fb_stan_ir_prior_slots()].
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_prior_slots <- function(ir, i) {
  data.frame(
    parameter = sprintf(c("sd_%d", "lband_%d"), i),
    section = "random",
    target_key = .fb_stan_cc_key(ir$random_terms[[i]]),
    structure = c("chol_banded", "chol_banded_band"),
    input_id = NA_character_,
    distribution = c(NA_character_, "normal"),
    location = c(NA_real_, 0),
    scale = c(NA_real_, 1),
    stringsAsFactors = FALSE
  )
}


#' The canonical names of banded chol term i's draws
#'
#' `D_<g>__<f><a>` for `D[a]` and `U_<g>__<f><a>__<f><b>` for each band entry
#' `U[a, b]`, in ASReml's order (by row, then column). The effects are named
#' as on every correlated term ([.fb_stan_cc_draw_names()]).
#'
#' @param ir An `fb_terms` object, its correlated terms filled.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_draw_names <- function(ir, i) {
  term <- .fb_stan_cc_term(ir, i)
  v <- .fb_stan_cc_vars(term)
  lev <- term$stan_outer_levels
  w <- length(lev)
  key <- .fb_stan_cc_key(term)
  pairs <- rbind(
    cbind(a = seq_len(w), b = seq_len(w)),
    .fb_stan_chol_banded_pairs(w, as.integer(term$rank))
  )
  pairs <- pairs[order(pairs[, "a"], pairs[, "b"]), , drop = FALSE]
  a <- pairs[, "a"]
  b <- pairs[, "b"]
  parameters <- stats::setNames(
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
  list(
    parameters = parameters,
    effects = .fb_stan_cc_draw_names(ir, i)$effects
  )
}


#' The parameters of banded chol term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_reference_layout <- function(ir, i, data) {
  term <- .fb_stan_cc_term(.fb_stan_cov_fill(ir, data$frame), i)
  w <- length(term$stan_outer_levels)
  k <- as.integer(term$rank)
  j <- max(length(term$stan_inner_levels), 1L)
  list(
    sd = list(size = w, lower = 0),
    lband = list(size = nrow(.fb_stan_chol_banded_pairs(w, k)), lower = -Inf),
    z = list(size = w * j, lower = -Inf)
  )
}


#' The dense log density and effects of banded chol term i
#'
#' Written from the model: U is the identity with each band entry set at
#' its row and column, D the squares of the SDs, G = U D U', the covariance
#' of the whole term is the Kronecker product with the inner factor's
#' identity, and the effects are its lower Cholesky factor, from chol(),
#' times the standardised effects. They reach the rows through a dense
#' indicator design over the cells, the outer level fastest.
#'
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_reference_density <- function(ir, i, theta, data) {
  term <- .fb_stan_cc_term(.fb_stan_cov_fill(ir, data$frame), i)
  v <- .fb_stan_cc_vars(term)
  w <- length(term$stan_outer_levels)
  j <- max(length(term$stan_inner_levels), 1L)
  pairs <- .fb_stan_chol_banded_pairs(w, as.integer(term$rank))
  U <- diag(w)
  U[pairs] <- theta$lband
  G_outer <- U %*% diag(theta$sd^2, w) %*% t(U)
  u <- drop(t(chol(kronecker(diag(j), G_outer))) %*% theta$z)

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
  list(
    eta = drop(Z %*% u),
    log_density = .fb_stan_reference_prior(ir, sprintf("sd_%d", i), theta$sd) +
      .fb_stan_reference_prior(ir, sprintf("lband_%d", i), theta$lband) +
      sum(stats::dnorm(theta$z, log = TRUE))
  )
}


#' The manifest entry of the banded chol module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_chol_banded_module <- function() {
  list(
    id = "chol_banded",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    file = "cov_chol_banded.stan",
    term_types = "us_gxe",
    parameterisations = "param=chol",
    selects = .fb_stan_chol_banded_selects,
    factors = .fb_stan_chol_banded_factors,
    lower = .fb_stan_chol_banded_lower,
    stan_data = .fb_stan_chol_banded_data,
    prior_slots = .fb_stan_chol_banded_prior_slots,
    draw_names = .fb_stan_chol_banded_draw_names,
    reference_layout = .fb_stan_chol_banded_reference_layout,
    reference_density = .fb_stan_chol_banded_reference_density
  )
}
