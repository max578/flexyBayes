# stan_diag.R, the diagonal covariance module of the native Stan route.
#
# diag(f):g, idh(f):g, at(f):g and at(f, levels):g parse to one IR type,
# `at_simple`. The effects of g within each kept level of f are independent,
# with one standard deviation per kept level of f: the outer factor is the
# diagonal of those SDs and the inner factor the identity on the levels of
# g, composed by .fb_stan_compose(). An observation in a level of f that
# at(f, levels) does not keep receives no effect from the term.

# The IR fields of an at_simple term this module reads. A term carrying any
# other field is left to another module, or refused by name.
.FB_STAN_DIAG_FIELDS <- c(
  "type",
  "outer",
  "level",
  "inner",
  "outer_levels",
  "n_outer",
  "n_inner",
  "inner_levels"
)


#' Whether the diagonal module lowers a term
#'
#' @param term One random term of the IR.
#' @return `TRUE` when the term carries only the fields this module reads,
#'   with its levels recorded.
#' @noRd
#' @keywords internal
.fb_stan_diag_selects <- function(term) {
  all(names(term) %in% .FB_STAN_DIAG_FIELDS) &&
    length(term$outer_levels) > 0L &&
    length(term$inner_levels) > 0L
}


#' The factors of a diagonal term
#'
#' One standard deviation per kept level of f on the outer side, by the
#' identity on the levels of g.
#'
#' @param ir An `fb_terms` object.
#' @param i The position of the term among the IR's random terms.
#' @return A list of the `outer` and `inner` factors.
#' @noRd
#' @keywords internal
.fb_stan_diag_factors <- function(ir, i) {
  list(
    outer = .fb_stan_factor(
      "diagonal",
      sprintf("W_%d", i),
      sprintf("sd_%d", i)
    ),
    inner = .fb_stan_factor("identity", sprintf("J_%d", i))
  )
}


#' The program fragments of diagonal term i
#'
#' The effects are vec(U), U the W x J matrix of effects with the level of
#' f fastest. `obs_i` lists the rows in a kept level of f and `idx_i` the
#' position of each such row's effect in vec(U).
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return The fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_diag_lower <- function(ir, i) {
  factors <- .fb_stan_diag_factors(ir, i)
  list(
    data = c(
      sprintf("  int<lower=1> W_%d;", i),
      sprintf("  int<lower=1> J_%d;", i),
      sprintf("  int<lower=0, upper=N> M_%d;", i),
      sprintf("  array[M_%d] int<lower=1, upper=N> obs_%d;", i, i),
      sprintf(
        "  array[M_%d] int<lower=1, upper=W_%d * J_%d> idx_%d;",
        i,
        i,
        i,
        i
      )
    ),
    parameters = c(
      .fb_stan_sd_declaration(
        ir,
        sprintf("sd_%d", i),
        sprintf("  vector<lower=0>[W_%d] sd_%d;", i, i)
      ),
      sprintf("  vector[W_%d * J_%d] z_%d;", i, i, i)
    ),
    transformed = .fb_stan_compose(i, factors$outer, factors$inner),
    eta = sprintf("  eta[obs_%d] += u_%d[idx_%d];", i, i, i),
    priors = c(
      .fb_stan_prior_line(ir, sprintf("sd_%d", i)),
      sprintf("  target += std_normal_lpdf(z_%d);", i)
    )
  )
}


#' The shares of a diagonal term in the r2d2m2() budget
#'
#' One share per kept level of f. The scaling constant of level e is the
#' expected marginal variance of the term's contribution per unit
#' variance, averaged over the N rows: n_e / N, since only the n_e rows in
#' level e carry its standard deviation (Ferrari and Ventrucci 2025, eq. 4;
#' plan v0.2, section 2). The program counts it in transformed data from
#' `idx_i`, whose level of f is `(idx_i - 1) % W_i + 1`; the reference
#' counts it from the data frame.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return A share entry, as `.fb_stan_budget_shares()` lists it.
#' @noRd
#' @keywords internal
.fb_stan_diag_budget_share <- function(ir, i) {
  term <- ir$random_terms[[i]]
  list(
    parameter = sprintf("sd_%d", i),
    size = sprintf("W_%d", i),
    count = length(term$outer_levels),
    declaration = sprintf("  vector<lower=0>[W_%d] sd_%d;", i, i),
    scale = sprintf("C_%d", i),
    scale_data = c(
      sprintf("  vector[W_%d] C_%d = rep_vector(0, W_%d);", i, i, i),
      sprintf("  for (m in 1:M_%d) {", i),
      sprintf("    C_%d[((idx_%d[m] - 1) %% W_%d) + 1] += 1.0 / N;", i, i, i),
      "  }"
    ),
    reference = "sd",
    reference_scale = function(frame) {
      f <- as.character(frame[[term$outer]])
      tabulate(match(f, term$outer_levels), length(term$outer_levels)) /
        length(f)
    }
  )
}


#' The level of f and of g of each row, for a diagonal term
#'
#' @param term An at_simple term.
#' @param frame The analysis data.
#' @return A list: `outer`, the position of each row's level of f among the
#'   kept levels (`NA` outside them), and `inner`, the position of each
#'   row's level of g. Refuses by name a missing value of f, and a missing
#'   or unrecorded value of g in a kept level of f.
#' @noRd
#' @keywords internal
.fb_stan_diag_levels <- function(term, frame) {
  f <- as.character(frame[[term$outer]])
  g <- as.character(frame[[term$inner]])
  if (anyNA(f)) {
    .fb_stan_not_lowered(paste0("a missing value of ", term$outer))
  }
  outer <- match(f, term$outer_levels)
  inner <- match(g, term$inner_levels)
  if (anyNA(inner[!is.na(outer)])) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      term$inner,
      " that is missing or outside its recorded levels"
    ))
  }
  list(outer = outer, inner = inner)
}


#' The program data of diagonal term i
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list: `W_i`, `J_i`, `M_i`, `obs_i` and `idx_i`.
#' @noRd
#' @keywords internal
.fb_stan_diag_data <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  lv <- .fb_stan_diag_levels(term, data)
  w <- length(term$outer_levels)
  obs <- which(!is.na(lv$outer))
  # Under an r2d2m2() budget a level's scaling constant is its share of the
  # rows, n_e / N; a kept level with no rows would have C = 0.
  if (.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
    empty <- term$outer_levels[tabulate(lv$outer[obs], w) == 0L]
    if (length(empty) > 0L) {
      .fb_stan_not_lowered(
        paste0(
          "an r2d2m2() budget over the term on ",
          term$outer,
          ":",
          term$inner,
          ", whose level ",
          empty[[1L]],
          " of ",
          term$outer,
          " has no rows in the data"
        ),
        instead = paste0(
          "Drop the level from the term with at(), or fit the data the ",
          "model was specified on."
        )
      )
    }
  }
  out <- list(
    w,
    length(term$inner_levels),
    length(obs),
    array(obs, dim = length(obs)),
    array(
      (lv$inner[obs] - 1L) * w + lv$outer[obs],
      dim = length(obs)
    )
  )
  stats::setNames(out, paste0(c("W_", "J_", "M_", "obs_", "idx_"), i))
}


#' The parameters of diagonal term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_diag_reference_layout <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  w <- length(term$outer_levels)
  c(
    if (!.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
      list(sd = list(size = w, lower = 0))
    },
    list(z = list(size = w * length(term$inner_levels), lower = -Inf))
  )
}


#' The dense contribution of diagonal term i
#'
#' Written from the model: vec(U) = (I_J (x) diag(sd)) z, read by each row
#' through the row-wise Kronecker product of its indicator of g and its
#' indicator of the kept levels of f. A row outside the kept levels has an
#' indicator of zeros, so the term adds nothing to it.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param theta The term's constrained parameters (`sd`, `z`).
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A list: `eta` and `log_density`.
#' @noRd
#' @keywords internal
.fb_stan_diag_reference_density <- function(ir, i, theta, data) {
  term <- ir$random_terms[[i]]
  f <- as.character(data$frame[[term$outer]])
  g <- as.character(data$frame[[term$inner]])
  in_f <- outer(f, term$outer_levels, "==") * 1
  in_g <- outer(g, term$inner_levels, "==") * 1
  in_g[is.na(in_g)] <- 0
  design <- t(vapply(
    seq_along(f),
    function(n) kronecker(in_g[n, ], in_f[n, ]),
    numeric(ncol(in_f) * ncol(in_g))
  ))
  u <- drop(kronecker(diag(ncol(in_g)), diag(theta$sd, ncol(in_f))) %*% theta$z)
  list(
    eta = drop(design %*% u),
    log_density = .fb_stan_reference_sd_prior(
      ir,
      sprintf("sd_%d", i),
      theta$sd
    ) +
      sum(stats::dnorm(theta$z, log = TRUE))
  )
}


#' The canonical names of diagonal term i's draws
#'
#' Each standard deviation takes the name the INLA and brms routes give it,
#' `sd_<g>__<f><level>`, one per kept level of f in the order the term
#' records them. The effects are `r_<f>:<g>[<level of f>:<level of g>]`,
#' as the correlated modules name theirs, in the program's order of vec(U)
#' with the level of f fastest.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_diag_draw_names <- function(ir, i) {
  term <- ir$random_terms[[i]]
  lev <- term$outer_levels
  w <- length(lev)
  cells <- paste0(
    rep(lev, times = length(term$inner_levels)),
    ":",
    rep(term$inner_levels, each = w)
  )
  list(
    parameters = stats::setNames(
      paste0("sd_", term$inner, "__", term$outer, lev),
      sprintf("sd_%d[%d]", i, seq_len(w))
    ),
    effects = stats::setNames(
      sprintf("r_%s:%s[%s]", term$outer, term$inner, cells),
      sprintf("u_%d[%d]", i, seq_along(cells))
    )
  )
}


#' The manifest entry of the diagonal module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_diag_module <- function() {
  list(
    id = "diag",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    term_types = "at_simple",
    selects = .fb_stan_diag_selects,
    slot_key = function(term) term$inner,
    draw_names = .fb_stan_diag_draw_names,
    factors = .fb_stan_diag_factors,
    lower = .fb_stan_diag_lower,
    budget_share = .fb_stan_diag_budget_share,
    stan_data = .fb_stan_diag_data,
    reference_layout = .fb_stan_diag_reference_layout,
    reference_density = .fb_stan_diag_reference_density
  )
}
