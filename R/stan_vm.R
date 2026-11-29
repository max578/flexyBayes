# stan_vm.R, the known-matrix covariance module of the native Stan route.
#
# vm(g, K) has effects u ~ N(0, sd^2 K) over the levels of g, written
# non-centred as u = sd * L z with L the lower Cholesky factor of K: a
# scalar outer factor by a dense inner factor, composed by
# .fb_stan_compose(). K is read from `known_matrices`, aligned by name to the
# term's levels, checked, and its factor is passed as program data.
# ped(g, A), the ASReml 3 spelling of vm(g, A), is the same term and is
# lowered by the same module, as INLA and brms read it.

# The IR fields of a vm term this module reads; `stan_K` is the matrix the
# module itself records on the term. A term carrying any other field is left
# to another module, or refused by name.
.FB_STAN_VM_FIELDS <- c(
  "type",
  "var",
  "mat",
  "cov_representation",
  "var_n",
  "var_levels",
  "stan_K"
)


#' Whether the known-matrix module lowers a term
#'
#' @param term One random term of the IR.
#' @return `TRUE` when the term carries only the fields this module reads,
#'   with its levels recorded.
#' @noRd
#' @keywords internal
.fb_stan_vm_selects <- function(term) {
  all(names(term) %in% .FB_STAN_VM_FIELDS) &&
    length(term$var_levels) > 0L
}


#' Refuse a known matrix the native route cannot use
#'
#' @param term The vm term.
#' @param why The sentence that says what is wrong and what to pass.
#' @return Does not return.
#' @noRd
#' @keywords internal
.fb_stan_vm_refuse <- function(term, why) {
  stop(.fb_refusal_condition(
    reason_code = "native_stan_known_matrix_invalid",
    message = paste0(
      "vm(",
      term$var,
      ", ",
      term$cov_representation$data %||% term$mat,
      ") on the native Stan route: ",
      why
    ),
    family_class = "flexybayes_structured_cov_refusal"
  ))
}


#' The levels of a vm term: the data's, then the rest of K's
#'
#' A level K names that has no records keeps its effect, predicted through
#' K. A factor level unused in the data is not enough to carry it, since the
#' levels are read with `levels(factor(x))`. The
#' data's levels come first, in their own order, and K's other levels follow
#' in K's row order. A K without names, or one that misses a level of the
#' data, leaves the data's levels as they are, for [.fb_stan_vm_matrix()] to
#' check and refuse.
#'
#' @param node A vm term, or the inner vm() node of a composed term.
#' @param known_matrices The fit's `known_matrices`.
#' @param data_levels The levels of the term's variable in the data.
#' @return A character vector of levels.
#' @noRd
#' @keywords internal
.fb_stan_vm_levels <- function(node, known_matrices, data_levels) {
  sym <- node$cov_representation$data %||% node$mat
  k_levels <- rownames(known_matrices[[sym]])
  if (is.null(k_levels) || !all(data_levels %in% k_levels)) {
    return(data_levels)
  }
  c(data_levels, setdiff(k_levels, data_levels))
}


#' Say which levels of each known matrix have no records
#'
#' One message per vm() term, plain or the inner structure of a composed
#' term, whose levels [.fb_stan_vm_levels()] extended past the data's.
#'
#' @param fb The prepared `fb_terms` object.
#' @param data The analysis data.
#' @return `NULL`, invisibly.
#' @noRd
#' @keywords internal
.fb_stan_vm_note_unrecorded <- function(fb, data) {
  for (term in fb$random_terms) {
    sides <- .fb_stan_kron_sides(term)
    if (!is.null(sides) && identical(sides$inner$type, "vm")) {
      node <- sides$inner
      kept <- term$stan_inner_levels
    } else if (term$type %in% c("vm", "ped") && !is.null(term$stan_K)) {
      node <- term
      kept <- term$var_levels
    } else {
      next
    }
    unrecorded <- setdiff(kept, as.character(data[[node$var]]))
    if (length(unrecorded) == 0L) {
      next
    }
    sym <- node$cov_representation$data %||% node$mat
    shown <- utils::head(unrecorded, 5L)
    message(
      "vm(",
      node$var,
      ", ",
      sym,
      ") on the native Stan route: ",
      length(unrecorded),
      if (length(unrecorded) == 1L) " level" else " levels",
      " of ",
      sym,
      " without records (",
      paste(shown, collapse = ", "),
      if (length(unrecorded) > length(shown)) ", ...",
      ") keep an effect, predicted through ",
      sym,
      "."
    )
  }
  invisible(NULL)
}


#' The known matrix of a vm term, in the order of its levels
#'
#' The matrix is aligned by its row and column names to the term's levels,
#' as brms aligns it, so its own order does not matter. Without names it is
#' read in the order of the levels, and must have one row per level. It must
#' be a symmetric positive-definite covariance.
#'
#' @param term A vm term.
#' @param known_matrices The fit's `known_matrices`.
#' @return A dense matrix over `term$var_levels`, with those dimnames.
#' @noRd
#' @keywords internal
.fb_stan_vm_matrix <- function(term, known_matrices) {
  sym <- term$cov_representation$data %||% term$mat
  format <- term$cov_representation$format %||% "dense"
  if (!identical(format, "dense")) {
    .fb_stan_vm_refuse(
      term,
      paste0(
        "the matrix is given as \"",
        format,
        "\", and this route reads a dense covariance. Pass the ",
        "covariance matrix itself."
      )
    )
  }
  M <- known_matrices[[sym]]
  if (is.null(M)) {
    .fb_stan_vm_refuse(
      term,
      paste0(
        sym,
        " is not in known_matrices. Pass it as known_matrices = list(",
        sym,
        " = <matrix>)."
      )
    )
  }
  K <- as.matrix(M)
  lev <- term$var_levels
  if (is.null(rownames(K)) && is.null(colnames(K))) {
    .check_known_matrix_dim(
      K,
      name = sym,
      group_var = term$var,
      expected_n = length(lev)
    )
    dimnames(K) <- list(lev, lev)
  }
  if (
    !identical(rownames(K), colnames(K)) ||
      !all(lev %in% rownames(K))
  ) {
    .fb_stan_vm_refuse(
      term,
      paste0(
        sym,
        " must carry the same row and column names, naming every level of ",
        term$var,
        "."
      )
    )
  }
  K <- K[lev, lev, drop = FALSE]
  if (
    !is.numeric(K) ||
      anyNA(K) ||
      !isSymmetric(unname(K)) ||
      min(eigen(K, symmetric = TRUE, only.values = TRUE)$values) <= 0
  ) {
    .fb_stan_vm_refuse(
      term,
      paste0(
        sym,
        " over the levels of ",
        term$var,
        " is not a symmetric positive-definite covariance matrix."
      )
    )
  }
  K
}


#' Record the known matrix of each vm term on the term
#'
#' @param ir An `fb_terms` object.
#' @param known_matrices The fit's `known_matrices`.
#' A composed term with an inner vm() structure (R/stan_kronecker.R)
#' records the known matrices as `stan_known_matrices`; its levels are read
#' from the data later, and the matrix aligned to them, by
#' [.fb_stan_kron_fill()].
#'
#' @return `ir`, each vm term the module selects carrying `stan_K`.
#' @noRd
#' @keywords internal
.fb_stan_vm_fill <- function(ir, known_matrices = NULL) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (.fb_stan_kron_reads_known(term)) {
      term$stan_known_matrices <- known_matrices %||% list()
      ir$random_terms[[i]] <- term
      next
    }
    if (!term$type %in% c("vm", "ped") || !.fb_stan_vm_selects(term)) {
      next
    }
    term$var_levels <- .fb_stan_vm_levels(
      term,
      known_matrices,
      term$var_levels
    )
    term$var_n <- length(term$var_levels)
    term$stan_K <- .fb_stan_vm_matrix(term, known_matrices)
    ir$random_terms[[i]] <- term
  }
  ir
}


#' The known matrix of vm term i, refusing a term not filled
#'
#' @noRd
#' @keywords internal
.fb_stan_vm_K <- function(ir, i) {
  K <- ir$random_terms[[i]]$stan_K
  if (is.null(K)) {
    stop(
      "The vm term has no known matrix recorded; .fb_stan_vm_fill() ",
      "records it before the program is written.",
      call. = FALSE
    )
  }
  K
}


#' The factors of a vm term
#'
#' @param ir An `fb_terms` object.
#' @param i The position of the term among the IR's random terms.
#' @return A list of the `outer` (one SD) and `inner` (the Cholesky factor
#'   of K, as data) factors.
#' @noRd
#' @keywords internal
.fb_stan_vm_factors <- function(ir, i) {
  list(
    outer = .fb_stan_factor("scalar", "1", sprintf("sd_%d", i)),
    inner = .fb_stan_factor("dense", sprintf("J_%d", i), sprintf("LK_%d", i))
  )
}


#' The program fragments of vm term i
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return The fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_vm_lower <- function(ir, i) {
  factors <- .fb_stan_vm_factors(ir, i)
  list(
    data = c(
      sprintf("  int<lower=1> J_%d;", i),
      sprintf("  array[N] int<lower=1, upper=J_%d> idx_%d;", i, i),
      sprintf("  cholesky_factor_cov[J_%d] LK_%d;", i, i)
    ),
    parameters = c(
      .fb_stan_sd_declaration(
        ir,
        sprintf("sd_%d", i),
        sprintf("  real<lower=0> sd_%d;", i)
      ),
      sprintf("  vector[J_%d] z_%d;", i, i)
    ),
    transformed = .fb_stan_compose(i, factors$outer, factors$inner),
    eta = sprintf("  eta += u_%d[idx_%d];", i, i),
    priors = c(
      .fb_stan_prior_line(ir, sprintf("sd_%d", i)),
      sprintf("  target += std_normal_lpdf(z_%d);", i)
    )
  )
}


#' The share of a vm term in the r2d2m2() budget
#'
#' One share, for its one standard deviation. The scaling constant is the
#' expected marginal variance of the term's contribution per unit variance,
#' averaged over the N rows: the mean of `K[g_n, g_n]` over the rows n
#' (Ferrari and Ventrucci 2025, eq. 4; plan v0.2, section 2), which is 1
#' when K is the identity, as for id(g). Joining a known relationship
#' matrix to the budget through this constant is an extension of our own:
#' no source covers it. The program reads diag(K) from its factor as the
#' row sums of squares of LK_i; the reference reads it from K.
#'
#' @param ir An `fb_terms` object, its vm terms filled.
#' @param i The term's position among the random terms.
#' @return A share entry, as `.fb_stan_budget_shares()` lists it.
#' @noRd
#' @keywords internal
.fb_stan_vm_budget_share <- function(ir, i) {
  term <- ir$random_terms[[i]]
  list(
    parameter = sprintf("sd_%d", i),
    size = NULL,
    count = 1L,
    declaration = sprintf("  real<lower=0> sd_%d;", i),
    scale = sprintf("C_%d", i),
    scale_data = sprintf(
      "  real C_%d = mean(rows_dot_self(LK_%d)[idx_%d]);",
      i,
      i,
      i
    ),
    reference = "sd",
    reference_scale = function(frame) {
      k <- diag(.fb_stan_vm_K(ir, i))
      mean(k[match(as.character(frame[[term$var]]), term$var_levels)])
    }
  )
}


#' The program data of vm term i
#'
#' @param ir An `fb_terms` object, its vm terms filled.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list: `J_i`, `idx_i` and `LK_i`, the lower Cholesky
#'   factor of K in the order of the levels.
#' @noRd
#' @keywords internal
.fb_stan_vm_data <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  idx <- match(as.character(data[[term$var]]), term$var_levels)
  if (anyNA(idx)) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      term$var,
      " that is missing or outside its recorded levels"
    ))
  }
  K <- .fb_stan_vm_K(ir, i)
  out <- list(length(term$var_levels), idx, unname(t(chol(K))))
  stats::setNames(out, paste0(c("J_", "idx_", "LK_"), i))
}


#' The canonical names of vm term i's draws
#'
#' The standard deviation is `sd_vm_<g>` and the effects
#' `r_vm_<g>[<level>]` (.fb_vm_group()), the names every engine gives a
#' known-matrix term. An `ide(g)` term beside it keeps `sd_<g>`.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_vm_draw_names <- function(ir, i) {
  term <- ir$random_terms[[i]]
  group <- .fb_vm_group(term$var)
  levels <- term$var_levels
  list(
    parameters = stats::setNames(paste0("sd_", group), sprintf("sd_%d", i)),
    effects = stats::setNames(
      sprintf("r_%s[%s]", group, levels),
      sprintf("u_%d[%d]", i, seq_along(levels))
    )
  )
}


#' The parameters of vm term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_vm_reference_layout <- function(ir, i, data) {
  c(
    if (!.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
      list(sd = list(size = 1L, lower = 0))
    },
    list(
      z = list(size = length(ir$random_terms[[i]]$var_levels), lower = -Inf)
    )
  )
}


#' The dense contribution of vm term i
#'
#' Written from the model: u = sd L z with L L' = K, so that
#' u ~ N(0, sd^2 K), read by each row through its indicator of g.
#'
#' @param ir An `fb_terms` object, its vm terms filled.
#' @param i The term's position among the random terms.
#' @param theta The term's constrained parameters (`sd`, `z`).
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A list: `eta` and `log_density`.
#' @noRd
#' @keywords internal
.fb_stan_vm_reference_density <- function(ir, i, theta, data) {
  term <- ir$random_terms[[i]]
  L <- t(chol(.fb_stan_vm_K(ir, i)))
  design <- outer(as.character(data$frame[[term$var]]), term$var_levels, "==")
  u <- drop(kronecker(L, matrix(theta$sd)) %*% theta$z)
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


#' The manifest entry of the known-matrix module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_vm_module <- function() {
  list(
    id = "vm",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    term_types = c("vm", "ped"),
    selects = .fb_stan_vm_selects,
    factors = .fb_stan_vm_factors,
    lower = .fb_stan_vm_lower,
    draw_names = .fb_stan_vm_draw_names,
    budget_share = .fb_stan_vm_budget_share,
    stan_data = .fb_stan_vm_data,
    reference_layout = .fb_stan_vm_reference_layout,
    reference_density = .fb_stan_vm_reference_density
  )
}
