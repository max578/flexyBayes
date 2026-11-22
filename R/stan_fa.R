# stan_fa.R, the data of the factor-analytic modules of the native Stan
# route.
#
# Module fa_k1 (inst/stan/functions/cov_fa_k1.stan) reads the rows of each
# genotype through index sets. Module fa_k2 reads them in one of two forms:
# form A, the eigenbasis of the relationship matrix K, when every genotype
# is observed in every environment with the same summed weight per
# environment; form B, a per-environment eigenbasis of the weighted design,
# for any design. The functions below build those inputs from level numbers,
# weights and K, and decide which form applies.

# Eigenvalues of a form-B block below this fraction of the block's largest
# are dropped: their directions carry the residual variance alone.
.FB_FA_K2_TOL_EIG <- 1e-10

#' The rows of each level, as the fa modules read them
#'
#' The rows of level g are `idx[start[g]:(start[g] + len[g] - 1)]`. Within a
#' level the rows are taken in `within` order, then in row order, so two
#' levels observed in the same environments read their rows in the same
#' order. A level with no rows has `len` 0, and its `start` is never read.
#'
#' @param group The level number of each row, in any row order.
#' @param within The secondary sort key of each row.
#' @param n The number of levels of `group`.
#' @return A list of integer vectors: `idx`, `start` and `len`.
#' @noRd
#' @keywords internal
.fb_fa_index_sets <- function(group, within, n) {
  idx <- order(group, within, seq_along(group))
  len <- tabulate(group, nbins = n)
  start <- cumsum(c(1L, len[-n]))
  list(
    idx = as.integer(idx),
    start = as.integer(start),
    len = as.integer(len)
  )
}


#' Whether form A of module fa_k2 applies
#'
#' Form A needs every genotype-by-environment cell observed and the summed
#' weight of the cells of an environment equal across genotypes. It is the
#' condition `fa_k2m_eig_check()` enforces in the program, decided here so
#' that the program never meets data it would reject.
#'
#' @param gen,env The genotype and environment number of each row.
#' @param wt The weight of each row.
#' @param n,p The numbers of genotypes and environments.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_fa_k2_form_a <- function(gen, env, wt, n, p) {
  w <- matrix(0, n, p)
  for (i in seq_along(gen)) {
    w[gen[i], env[i]] <- w[gen[i], env[i]] + wt[i]
  }
  if (any(w <= 0)) {
    return(FALSE)
  }
  all(abs(sweep(w, 2L, w[1L, ])) <= 1e-12 * rep(w[1L, ], each = n))
}


#' The data of form B of module fa_k2
#'
#' For environment e, with H_e the rows' `sqrt(wt)` times their genotype's
#' row of `LK` (`LK %*% t(LK)` = K), the eigenbasis
#' `H_e %*% t(H_e)` = `V_e diag(s_e) t(V_e)` keeps the eigenvalues above
#' `.FB_FA_K2_TOL_EIG` times the largest; `Q_e` = `t(V_e) %*% H_e` and
#' `Rres_e` = `t(H_e) %*% H_e - t(Q_e) %*% Q_e`, symmetrised.
#'
#' @param gen,env The genotype and environment number of each row.
#' @param wt The weight of each row.
#' @param LK A lower Cholesky factor of K, genotypes in level order.
#' @param p The number of environments.
#' @return A list named as the arguments of `fa_k2m_wb_lpdf()`: `idx`,
#'   `start`, `len` (the rows of each environment), `m`, `V`, `s`, `H`,
#'   `Q`, `qstart` and `Rres` (an array, environment first), with `mmax`
#'   and `nq`, the sizes the program declares.
#' @noRd
#' @keywords internal
.fb_fa_k2_basis <- function(gen, env, wt, LK, p) {
  n <- ncol(LK)
  N <- length(gen)
  sets <- .fb_fa_index_sets(env, seq_len(N), p)

  # One eigenbasis per environment ----------------------------------------
  blocks <- lapply(seq_len(p), function(e) {
    if (sets$len[e] == 0L) {
      return(list(V = matrix(0, 0L, 0L), s = numeric(0), H = matrix(0, 0L, n)))
    }
    rows <- sets$idx[sets$start[e] + seq_len(sets$len[e]) - 1L]
    H <- sqrt(wt[rows]) * LK[gen[rows], , drop = FALSE]
    ed <- eigen(tcrossprod(H), symmetric = TRUE)
    keep <- ed$values > .FB_FA_K2_TOL_EIG * max(ed$values)
    list(
      V = ed$vectors[, keep, drop = FALSE],
      s = ed$values[keep],
      H = H
    )
  })
  m <- vapply(blocks, function(b) length(b$s), integer(1))
  mmax <- max(1L, m)
  nq <- max(1L, sum(m))

  # Stacked as the program declares them ------------------------------------
  V <- matrix(0, N, mmax)
  s <- matrix(0, p, mmax)
  H <- matrix(0, N, n)
  Q <- matrix(0, nq, n)
  Rres <- array(0, c(p, n, n))
  qstart <- as.integer(cumsum(c(1L, m[-p])))
  for (e in seq_len(p)) {
    if (m[e] == 0L) {
      next
    }
    pos <- sets$start[e] + seq_len(sets$len[e]) - 1L
    b <- blocks[[e]]
    q <- crossprod(b$V, b$H)
    r <- crossprod(b$H) - crossprod(q)
    V[pos, seq_len(m[e])] <- b$V
    s[e, seq_len(m[e])] <- b$s
    H[pos, ] <- b$H
    Q[qstart[e] + seq_len(m[e]) - 1L, ] <- q
    Rres[e, , ] <- 0.5 * (r + t(r))
  }
  list(
    idx = sets$idx,
    start = sets$start,
    len = sets$len,
    m = m,
    mmax = mmax,
    V = V,
    s = s,
    H = H,
    nq = nq,
    Q = Q,
    qstart = qstart,
    Rres = Rres
  )
}


# --- the term ----------------------------------------------------------- #

#' The kernel an fa term needs
#'
#' @param term An `fa_gxe` term of the IR.
#' @return `"K1"` for a plain genotype factor, `"K2"` for a relationship
#'   matrix over the genotypes.
#' @noRd
#' @keywords internal
.fb_fa_kernel <- function(term) {
  if (identical(term$inner_cov %||% "id", "vm")) "K2" else "K1"
}


#' The ranks a validation run has admitted
#'
#' None has been admitted. The internal option `flexyBayes.fa_validation`
#' opens k = 1 to 4.
#'
#' @param kernel `"K1"` or `"K2"`.
#' @param surface `"fa"` or `"rr"`.
#' @return An integer vector.
#' @noRd
#' @keywords internal
.fb_fa_ranks_open <- function(kernel, surface) {
  if (isTRUE(getOption("flexyBayes.fa_validation", FALSE))) {
    return(1:4)
  }
  integer(0)
}


#' Refuse an fa term the native route does not fit
#'
#' One fa term per model, at a rank a validation run has admitted.
#'
#' @param ir An `fb_terms` object.
#' @return `NULL`, invisibly, or a refusal.
#' @noRd
#' @keywords internal
.fb_stan_fa_check <- function(ir) {
  terms <- Filter(
    function(t) identical(t$type, "fa_gxe"),
    ir$random_terms
  )
  if (length(terms) == 0L) {
    return(invisible(NULL))
  }
  if (length(terms) > 1L) {
    stop(.fb_refusal_condition(
      reason_code = "fa_kernel_cannot_carry",
      message = paste0(
        "The model carries ",
        length(terms),
        " factor-analytic terms (",
        paste(vapply(terms, .fb_fa_spelling, character(1)), collapse = ", "),
        "), and flexyBayes fits one per model. Keep one, and write the ",
        "others as diag(f):g."
      ),
      feature = "multiple_terms"
    ))
  }
  term <- terms[[1L]]
  surface <- if (isTRUE(term$rr)) "rr" else "fa"
  admitted <- .fb_fa_ranks_open(.fb_fa_kernel(term), surface)
  if (!isTRUE(term$k %in% admitted)) {
    stop(.fb_refusal_condition(
      reason_code = "fa_rank_not_validated",
      message = paste0(
        .fb_fa_spelling(term),
        " asks for a factor-analytic covariance of rank k = ",
        term$k,
        ". ",
        if (length(admitted) > 0L) {
          paste0(
            "flexyBayes fits ",
            surface,
            "() at k = ",
            paste(admitted, collapse = ", "),
            ", the ranks that have passed its validation, "
          )
        } else {
          paste0("No rank of ", surface, "() has passed its validation, ")
        },
        "so this term is not fitted. Write diag(",
        term$outer,
        "):",
        term$inner,
        " for one variance per level of ",
        term$outer,
        "."
      ),
      k = term$k,
      admitted = admitted
    ))
  }
  invisible(NULL)
}


#' The relationship matrix of a K2 term, in the order of its levels
#'
#' @param term An `fa_gxe` term with `inner_cov` `"vm"`.
#' @param known_matrices The fit's `known_matrices`.
#' @return A dense matrix over `term$inner_levels`.
#' @noRd
#' @keywords internal
.fb_stan_fa_relationship <- function(term, known_matrices) {
  sym <- term$cov_representation$data %||% term$mat
  refuse <- function(why) {
    stop(.fb_refusal_condition(
      reason_code = "fa_kernel_cannot_carry",
      message = paste0(.fb_fa_spelling(term), ": ", why),
      feature = "relationship_matrix"
    ))
  }
  if (!identical(term$cov_representation$format %||% "dense", "dense")) {
    refuse(paste0(
      "the native route reads a relationship matrix as a dense ",
      "covariance, and ",
      sym,
      " is given as \"",
      term$cov_representation$format,
      "\". Pass the covariance matrix itself."
    ))
  }
  M <- known_matrices[[sym]]
  if (is.null(M)) {
    refuse(paste0(
      "the relationship matrix ",
      sym,
      " is not in known_matrices. Pass it as known_matrices = list(",
      sym,
      " = <matrix>)."
    ))
  }
  K <- as.matrix(M)
  lev <- term$inner_levels
  if (is.null(rownames(K)) && nrow(K) == length(lev)) {
    dimnames(K) <- list(lev, lev)
  }
  if (!all(lev %in% rownames(K)) || !all(lev %in% colnames(K))) {
    refuse(paste0(
      "the relationship matrix ",
      sym,
      " does not name every level of ",
      term$inner,
      " in its row and column names."
    ))
  }
  K[lev, lev]
}


#' Fill what the fa modules read from the data into each fa term
#'
#' Records on the term the kernel form (`"K1"`, `"A"` or `"B"`), the
#' loading prior's scale (the pooled SD of the cell means within the levels
#' of f) and, for K2, the relationship matrix in level order. The emitter,
#' the program's data and the dense reference all read these fields.
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @param known_matrices The fit's `known_matrices`.
#' @return `ir`, with its fa terms filled.
#' @noRd
#' @keywords internal
.fb_stan_fa_fill <- function(ir, data, known_matrices = NULL) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (!identical(term$type, "fa_gxe")) {
      next
    }
    term$fa_loading_scale <- .fb_fa_loading_scale(
      data,
      term,
      .fb_working_response(ir, data)
    )
    if (identical(.fb_fa_kernel(term), "K2")) {
      term$fa_K <- .fb_stan_fa_relationship(term, known_matrices)
      gen <- match(as.character(data[[term$inner]]), term$inner_levels)
      env <- match(as.character(data[[term$outer]]), term$outer_levels)
      term$fa_form <- if (
        .fb_fa_k2_form_a(
          gen,
          env,
          rep(1, length(gen)),
          length(term$inner_levels),
          length(term$outer_levels)
        )
      ) {
        "A"
      } else {
        "B"
      }
    } else {
      term$fa_form <- "K1"
    }
    ir$random_terms[[i]] <- term
  }
  ir
}


# --- the module --------------------------------------------------------- #

# The levels of f whose specific SD is sampled: all but those `zero =`
# names, and none for rr().
.fb_stan_fa_free <- function(term) {
  if (isTRUE(term$rr)) {
    return(integer(0))
  }
  which(!term$outer_levels %in% term$zero)
}

.fb_stan_fa_require_filled <- function(term) {
  if (is.null(term$fa_form) || is.null(term$fa_loading_scale)) {
    stop(
      "flexyBayes internal error: the fa term reached the native emitter ",
      "before .fb_stan_fa_fill().",
      call. = FALSE
    )
  }
  invisible(term)
}


#' The program fragments of fa term i
#'
#' @param ir An `fb_terms` object, its fa terms filled.
#' @param i The term's position among the random terms.
#' @return A list of fragments, as a module's `lower()` returns. The
#'   `likelihood` fragment replaces the family's.
#' @noRd
#' @keywords internal
.fb_stan_fa_lower <- function(ir, i) {
  term <- .fb_stan_fa_require_filled(ir$random_terms[[i]])
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  free <- .fb_stan_fa_free(term)
  rows_b <- s(c(
    "  array[N] int<lower=1, upper=N> fa_idx_%d;",
    "  array[fa_p_%d] int<lower=1> fa_start_%d;",
    "  array[fa_p_%d] int<lower=0> fa_len_%d;",
    "  array[fa_p_%d] int<lower=0> fa_m_%d;",
    "  int<lower=1> fa_mmax_%d;",
    "  matrix[N, fa_mmax_%d] fa_V_%d;",
    "  matrix[fa_p_%d, fa_mmax_%d] fa_s_%d;",
    "  matrix[N, fa_n_%d] fa_H_%d;",
    "  int<lower=1> fa_nq_%d;",
    "  matrix[fa_nq_%d, fa_n_%d] fa_Q_%d;",
    "  array[fa_p_%d] int<lower=1> fa_qstart_%d;",
    "  array[fa_p_%d] matrix[fa_n_%d, fa_n_%d] fa_Rres_%d;"
  ))
  sizes <- s(c(
    "  int<lower=1> fa_p_%d;",
    "  int<lower=1> fa_k_%d;",
    "  int<lower=1> fa_n_%d;",
    "  int<lower=0> fa_np_%d;",
    "  int<lower=0> fa_nfree_%d;",
    "  array[fa_nfree_%d] int<lower=1, upper=fa_p_%d> fa_free_%d;"
  ))
  rows <- switch(
    term$fa_form,
    K1 = s(c(
      "  array[N] int<lower=1, upper=fa_p_%d> fa_env_%d;",
      "  array[N] int<lower=1, upper=N> fa_idx_%d;",
      "  array[fa_n_%d] int<lower=1> fa_start_%d;",
      "  array[fa_n_%d] int<lower=0> fa_len_%d;"
    )),
    A = s(c(
      "  array[N] int<lower=1, upper=fa_n_%d> fa_gen_%d;",
      "  array[N] int<lower=1, upper=fa_p_%d> fa_env_%d;",
      "  matrix[fa_n_%d, fa_n_%d] fa_QK_%d;",
      "  vector[fa_n_%d] fa_dK_%d;"
    )),
    B = rows_b
  )
  shared <- "y | eta, rep_vector(sigma, N), Lambda_%d, psi_full_%d"
  likelihood <- switch(
    term$fa_form,
    K1 = paste0(
      "  target += fa_marg_lpdf(",
      shared,
      ", fa_env_%d, fa_idx_%d, fa_start_%d, fa_len_%d, rep_vector(1, N), ",
      "rep_vector(0, N));"
    ),
    A = paste0(
      "  target += fa_k2m_eig_lpdf(",
      shared,
      ", fa_gen_%d, fa_env_%d, fa_QK_%d, fa_dK_%d, rep_vector(1, N));"
    ),
    B = paste0(
      "  target += fa_k2m_wb_lpdf(",
      shared,
      ", fa_idx_%d, fa_start_%d, fa_len_%d, fa_m_%d, fa_V_%d, fa_s_%d, ",
      "rep_vector(1, N), fa_H_%d, fa_Q_%d, fa_qstart_%d, fa_Rres_%d);"
    )
  )
  # The effects given the data, for the program that draws them on demand.
  # K2 reads them through the form-B data, whichever form the fit used.
  blup_args <- switch(
    term$fa_form,
    K1 = paste0(
      "fa_marg_cond_%s(y, eta, rep_vector(sigma, N), Lambda_%d, ",
      "psi_full_%d, fa_env_%d, fa_idx_%d, fa_start_%d, fa_len_%d, ",
      "rep_vector(1, N), rep_vector(0, N));"
    ),
    paste0(
      "fa_k2m_cond_%s(y, eta, rep_vector(sigma, N), Lambda_%d, ",
      "psi_full_%d, fa_idx_%d, fa_start_%d, fa_len_%d, fa_m_%d, fa_V_%d, ",
      "fa_s_%d, rep_vector(1, N), fa_H_%d, fa_Q_%d, fa_qstart_%d, ",
      "fa_Rres_%d, fa_LK_%d);"
    )
  )
  blup_call <- function(what) {
    s(sub("%s", what, blup_args, fixed = TRUE))
  }
  list(
    data = c(sizes, rows),
    blup_data = switch(
      term$fa_form,
      K1 = character(0),
      A = c(rows_b, s("  matrix[fa_n_%d, fa_n_%d] fa_LK_%d;")),
      B = s("  matrix[fa_n_%d, fa_n_%d] fa_LK_%d;")
    ),
    blup_declare = s(c(
      "  matrix[fa_n_%d, fa_k_%d + fa_p_%d] fa_mean_%d;",
      "  matrix[fa_n_%d, fa_k_%d + fa_p_%d] fa_draw_%d;"
    )),
    blup = c(
      paste0(s("    fa_mean_%d = "), blup_call("mean")),
      paste0(s("    fa_draw_%d = "), blup_call("rng"))
    ),
    parameters = s(c(
      "  vector[fa_p_%d * fa_k_%d] lambda_%d;",
      "  vector<lower=0>[fa_nfree_%d] psi_%d;"
    )),
    transformed = s(c(
      paste0(
        "  matrix[fa_p_%d, fa_k_%d] Lambda_%d = ",
        "to_matrix(lambda_%d, fa_p_%d, fa_k_%d);"
      ),
      paste0(
        "  vector[fa_np_%d] psi_full_%d = ",
        "fa_psi_full(psi_%d, fa_free_%d, fa_np_%d);"
      )
    )),
    priors = c(
      .fb_stan_prior_line(ir, s("lambda_%d")),
      if (length(free) > 0L) .fb_stan_prior_line(ir, s("psi_%d"))
    ),
    likelihood = s(likelihood)
  )
}


#' The program data of fa term i
#'
#' @param ir An `fb_terms` object, its fa terms filled.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list, the names suffixed `_i`.
#' @noRd
#' @keywords internal
.fb_stan_fa_data <- function(ir, i, data) {
  term <- .fb_stan_fa_require_filled(ir$random_terms[[i]])
  p <- length(term$outer_levels)
  n <- length(term$inner_levels)
  env <- match(as.character(data[[term$outer]]), term$outer_levels)
  gen <- match(as.character(data[[term$inner]]), term$inner_levels)
  if (anyNA(env) || anyNA(gen)) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      term$outer,
      " or ",
      term$inner,
      " that is missing or outside its recorded levels"
    ))
  }
  free <- .fb_stan_fa_free(term)
  out <- list(
    fa_p = p,
    fa_k = as.integer(term$k),
    fa_n = n,
    fa_np = if (isTRUE(term$rr)) 0L else p,
    fa_nfree = length(free),
    fa_free = as.array(as.integer(free))
  )
  rows <- switch(
    term$fa_form,
    K1 = {
      sets <- .fb_fa_index_sets(gen, env, n)
      list(
        fa_env = env,
        fa_idx = sets$idx,
        fa_start = sets$start,
        fa_len = sets$len
      )
    },
    A = {
      ek <- eigen(term$fa_K, symmetric = TRUE)
      list(fa_gen = gen, fa_env = env, fa_QK = ek$vectors, fa_dK = ek$values)
    },
    B = .fb_stan_fa_basis_data(term, gen, env)
  )
  out <- c(out, rows)
  stats::setNames(out, paste0(names(out), "_", i))
}


#' The form-B data of a K2 term, unsuffixed
#'
#' @param term An `fa_gxe` term with its relationship matrix filled.
#' @param gen,env The genotype and environment number of each row.
#' @return A named list, the names of the program's form-B data without
#'   the `_i` suffix.
#' @noRd
#' @keywords internal
.fb_stan_fa_basis_data <- function(term, gen, env) {
  b <- .fb_fa_k2_basis(
    gen,
    env,
    rep(1, length(gen)),
    t(chol(term$fa_K)),
    length(term$outer_levels)
  )
  list(
    fa_idx = b$idx,
    fa_start = b$start,
    fa_len = b$len,
    fa_m = b$m,
    fa_mmax = b$mmax,
    fa_V = b$V,
    fa_s = b$s,
    fa_H = b$H,
    fa_nq = b$nq,
    fa_Q = b$Q,
    fa_qstart = b$qstart,
    fa_Rres = b$Rres
  )
}


#' The further data of fa term i in the program that draws its effects
#'
#' K1 needs none. K2 reads its effects through the form-B data and the
#' Cholesky factor of K, so a form-A fit adds the form-B data and both forms
#' add `fa_LK_i`.
#'
#' @param ir An `fb_terms` object, its fa terms filled.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list, the names suffixed `_i`.
#' @noRd
#' @keywords internal
.fb_stan_fa_blup_data <- function(ir, i, data) {
  term <- .fb_stan_fa_require_filled(ir$random_terms[[i]])
  if (identical(term$fa_form, "K1")) {
    return(list())
  }
  out <- list(fa_LK = t(chol(term$fa_K)))
  if (identical(term$fa_form, "A")) {
    gen <- match(as.character(data[[term$inner]]), term$inner_levels)
    env <- match(as.character(data[[term$outer]]), term$outer_levels)
    out <- c(.fb_stan_fa_basis_data(term, gen, env), out)
  }
  stats::setNames(out, paste0(names(out), "_", i))
}


#' The prior slots of fa term i
#'
#' The loadings take normal(0, s) and the sampled specific SDs
#' half_normal(s), s the term's `fa_loading_scale`, as on brms. No user
#' prior reaches these slots yet: a stated loading() prior is refused on
#' the native route by the slot table.
#'
#' @param ir An `fb_terms` object, its fa terms filled.
#' @param i The term's position among the random terms.
#' @return Slot rows in the columns of [.fb_stan_ir_prior_slots()].
#' @noRd
#' @keywords internal
.fb_stan_fa_prior_slots <- function(ir, i) {
  term <- .fb_stan_fa_require_filled(ir$random_terms[[i]])
  free <- length(.fb_stan_fa_free(term)) > 0L
  out <- data.frame(
    parameter = sprintf(c("lambda_%d", "psi_%d"), i),
    section = "random",
    target_key = term$inner,
    structure = c("fa_loading", "fa_specific"),
    input_id = paste0(c("loading:", "specific:"), term$inner),
    distribution = c("normal", "fb_half_normal"),
    location = c(0, NA_real_),
    scale = term$fa_loading_scale,
    stringsAsFactors = FALSE
  )
  if (free) out else out[1L, ]
}


#' The parameters of fa term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_fa_reference_layout <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  list(
    lambda = list(
      size = length(term$outer_levels) * as.integer(term$k),
      lower = -Inf
    ),
    psi = list(size = length(.fb_stan_fa_free(term)), lower = 0)
  )
}


#' The dense log density of the response under fa term i
#'
#' Written from the model: Var(y) = Z (G %x% K) Z' + sigma^2 I, with Z
#' the incidence of each row's environment-by-genotype cell, and
#' G = Lambda Lambda' + diag(psi^2), K the identity for K1, one Cholesky
#' factor of the full N x N matrix, plus the term's priors.
#'
#' @param ir An `fb_terms` object, its fa terms filled.
#' @param i The term's position among the random terms.
#' @param theta The term's constrained parameters (`lambda`, `psi`).
#' @param data The reference data: `y`, `X` and `frame`.
#' @param eta The linear predictor of every other term.
#' @param sigma The residual SD.
#' @return The log density.
#' @noRd
#' @keywords internal
.fb_stan_fa_reference_density <- function(ir, i, theta, data, eta, sigma) {
  term <- ir$random_terms[[i]]
  p <- length(term$outer_levels)
  Lambda <- matrix(theta$lambda, p, as.integer(term$k))
  G <- tcrossprod(Lambda)
  free <- .fb_stan_fa_free(term)
  if (!isTRUE(term$rr)) {
    psi <- numeric(p)
    psi[free] <- theta$psi
    G <- G + diag(psi^2, p)
  }
  env <- match(as.character(data$frame[[term$outer]]), term$outer_levels)
  gen <- match(as.character(data$frame[[term$inner]]), term$inner_levels)
  K <- term$fa_K %||% diag(length(term$inner_levels))
  V <- G[env, env] * K[gen, gen] + diag(sigma^2, length(env))
  R <- chol(V)
  z <- backsolve(R, data$y - eta, transpose = TRUE)
  log_lik <- -0.5 *
    (length(z) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(z^2))
  log_lik +
    .fb_stan_reference_prior(ir, sprintf("lambda_%d", i), theta$lambda) +
    if (length(free) > 0L) {
      .fb_stan_reference_prior(ir, sprintf("psi_%d", i), theta$psi)
    } else {
      0
    }
}


#' The manifest entry of an fa module
#'
#' @param id The module id.
#' @param file The module file under `inst/stan/functions/`.
#' @param kernel `"K1"` or `"K2"`, the terms it selects.
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_fa_module <- function(id, file, kernel) {
  list(
    id = id,
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    file = file,
    term_types = "fa_gxe",
    selects = function(term) identical(.fb_fa_kernel(term), kernel),
    requires = "fa_core",
    marginal = TRUE,
    lower = .fb_stan_fa_lower,
    stan_data = .fb_stan_fa_data,
    blup_stan_data = .fb_stan_fa_blup_data,
    prior_slots = .fb_stan_fa_prior_slots,
    reference_layout = .fb_stan_fa_reference_layout,
    reference_density = .fb_stan_fa_reference_density
  )
}


# --- the fit surface ---------------------------------------------------- #

#' The position of the fa term among the random terms
#'
#' @param ir An `fb_terms` object.
#' @return An integer, or `NA` when the model has no fa term.
#' @noRd
#' @keywords internal
.fb_stan_fa_position <- function(ir) {
  hit <- which(vapply(
    ir$random_terms,
    function(t) identical(t$type, "fa_gxe"),
    logical(1)
  ))
  if (length(hit) == 0L) NA_integer_ else hit[[1L]]
}


#' The derived draws of the fa term, under canonical names
#'
#' The loadings and specific SDs are sampled with no constraint, so a
#' sampled loading has no meaning across draws. Each draw is read through
#' what it identifies: G = Lambda Lambda' + diag(psi^2), its correlations,
#' the specific SDs, and the loadings turned onto the principal axes of the
#' posterior mean of Lambda Lambda' ([.fb_fa_rotate()]). Names, with `g`
#' the inner factor and `<f><a>` the outer factor's name and level:
#'
#'   var_<g>__<f><a>              G at level a
#'   cov_<g>__<f><a>__<f><b>      G between levels a and b, a before b
#'   cor_<g>__<f><a>__<f><b>      the correlation between them
#'   specific_<g>__<f><a>         the specific SD (none for rr() or a
#'                                level of `zero =`)
#'   loading_<g>__fa<j>_<f><a>    the aligned loading of factor j
#'
#' @param ir An `fb_terms` object, its fa term filled.
#' @param raw The program's draws, a `draws_array`.
#' @return A `draws_array` with the chains of `raw`, or `NULL` when the
#'   model has no fa term.
#' @noRd
#' @keywords internal
.fb_stan_fa_derived_draws <- function(ir, raw) {
  i <- .fb_stan_fa_position(ir)
  if (is.na(i)) {
    return(NULL)
  }
  term <- ir$random_terms[[i]]
  p <- length(term$outer_levels)
  k <- as.integer(term$k)
  free <- .fb_stan_fa_free(term)
  n_iter <- posterior::niterations(raw)
  n_chain <- posterior::nchains(raw)
  S <- n_iter * n_chain
  dm <- posterior::as_draws_matrix(raw)

  lam_cols <- sprintf("lambda_%d[%d]", i, seq_len(p * k))
  arr_l <- array(
    as.numeric(unclass(dm[, lam_cols])),
    c(S, p, k),
    list(NULL, term$outer_levels, paste0("fa", seq_len(k)))
  )
  mat_psi <- matrix(0, S, p)
  if (length(free) > 0L) {
    psi_cols <- sprintf("psi_%d[%d]", i, seq_along(free))
    mat_psi[, free] <- as.numeric(unclass(dm[, psi_cols]))
  }
  arr_g <- .fb_fa_g(arr_l, mat_psi)
  rot <- .fb_fa_rotate(arr_l)$L

  lev <- paste0(term$outer, term$outer_levels)
  stem <- paste0(term$inner, "__")
  cols <- list()
  for (a in seq_len(p)) {
    cols[[paste0("var_", stem, lev[[a]])]] <- arr_g[, a, a]
  }
  upper <- which(upper.tri(diag(p)), arr.ind = TRUE)
  upper <- upper[order(upper[, 2L], upper[, 1L]), , drop = FALSE]
  for (i1 in seq_len(nrow(upper))) {
    a <- upper[i1, 1L]
    b <- upper[i1, 2L]
    pair <- paste0(stem, lev[[a]], "__", lev[[b]])
    cols[[paste0("cov_", pair)]] <- arr_g[, a, b]
    cols[[paste0("cor_", pair)]] <- arr_g[, a, b] /
      sqrt(arr_g[, a, a] * arr_g[, b, b])
  }
  for (a in free) {
    cols[[paste0("specific_", stem, lev[[a]])]] <- mat_psi[, a]
  }
  for (j in seq_len(k)) {
    for (a in seq_len(p)) {
      cols[[paste0("loading_", stem, "fa", j, "_", lev[[a]])]] <- rot[, a, j]
    }
  }

  # Rows of the draws matrix run chain by chain, so they fill the array's
  # iterations first.
  arr <- array(
    unlist(cols, use.names = FALSE),
    c(n_iter, n_chain, length(cols)),
    list(NULL, NULL, names(cols))
  )
  posterior::as_draws_array(arr)
}


# --- the effects, drawn on demand ------------------------------------------ #

#' The seed the effects of an fa fit are drawn under
#'
#' @param object A `flexybayes_stan` fit.
#' @return The fit's own seed, or 1.
#' @noRd
#' @keywords internal
.fb_stan_fa_draw_seed <- function(object) {
  seed <- object$extras$call_info$seed
  ok <- is.numeric(seed) &&
    length(seed) == 1L &&
    is.finite(seed) &&
    abs(seed) <= .Machine$integer.max
  if (ok) as.integer(seed) else 1L
}


#' The effects and scores of the fa term at every posterior draw
#'
#' The fa term's effects are integrated out of the sampling program. They
#' are drawn here, on request, by a second program: the sampling program
#' with a generated quantities block ([.fb_emit_stan()] with
#' `blups = TRUE`), compiled once and cached by its text, and run over the
#' fit's draws with cmdstanr's `$generate_quantities()`. At each draw it
#' gives the conditional mean of the scores F and the effects U given the
#' data, and one draw from their conditional distribution, under the fit's
#' seed. The scores are turned with the loadings the fit reports
#' (`loading_` rows, [.fb_fa_rotate()]): with L = Lambda R at a draw, the
#' scores are F R, so F R (Lambda R)' = F Lambda'.
#'
#' The result is kept for the session, keyed by the fit's output files, so
#' `summary()` and `coef()` on one fit run the program once.
#'
#' @param object A `flexybayes_stan` fit with an fa term.
#' @return A list of draws x genotypes x levels arrays `u_mean` and
#'   `u_draw`, and draws x genotypes x factors arrays `f_mean` and `f_draw`,
#'   draws chain by chain.
#' @noRd
#' @keywords internal
.fb_stan_fa_effects <- function(object) {
  key <- paste(
    c(object$stan$output_files(), .fb_stan_fa_draw_seed(object)),
    collapse = "|"
  )
  hit <- .fb_stan_fa_effects_cache[[key]]
  if (!is.null(hit)) {
    return(hit)
  }
  out <- .fb_stan_fa_effects_run(object)
  assign(key, out, envir = .fb_stan_fa_effects_cache)
  out
}

# The session's drawn effects, by fit.
.fb_stan_fa_effects_cache <- new.env(parent = emptyenv())

#' The IR a native fa fit was emitted from
#'
#' The fit's `fb` slot holds the IR the engine filled
#' ([.fb_stan_fa_fill()]); the dispatcher records the unfilled one in
#' `extras$fb_terms`. An unfilled fa term is filled again from the fit's
#' data and known matrices, which gives the same fields.
#'
#' @param object A `flexybayes_stan` fit.
#' @return An `fb_terms` object, its fa term filled.
#' @noRd
#' @keywords internal
.fb_stan_fa_fit_ir <- function(object) {
  ir <- object$fb %||% .fb_fit_ir(object)
  i <- .fb_stan_fa_position(ir)
  if (!is.na(i) && is.null(ir$random_terms[[i]]$fa_form)) {
    ir <- .fb_stan_fa_fill(
      ir,
      object$data,
      object$extras$call_info$known_matrices
    )
  }
  ir
}


#' Run the program that draws the fa term's effects
#'
#' @param object A `flexybayes_stan` fit with an fa term.
#' @return As [.fb_stan_fa_effects()].
#' @noRd
#' @keywords internal
.fb_stan_fa_effects_run <- function(object) {
  ir <- .fb_stan_fa_fit_ir(object)
  i <- .fb_stan_fa_position(ir)
  term <- .fb_stan_fa_require_filled(ir$random_terms[[i]])
  n <- length(term$inner_levels)
  p <- length(term$outer_levels)
  k <- as.integer(term$k)

  # The program and its data ----------------------------------------------
  program <- .fb_emit_stan(ir, blups = TRUE)
  stan_data <- c(
    .fb_stan_data(ir, object$data, .fb_to_fixed_only_formula(ir)),
    .fb_stan_fa_blup_data(ir, i, object$data)
  )
  model <- .fb_stan_compile(program, stan_floor = attr(program, "stan_floor"))
  # cmdstanr prints a progress line per chain and has no switch for it.
  gq <- NULL
  utils::capture.output(
    gq <- .fb_stan_keep_user_seed(model$generate_quantities(
      fitted_params = object$stan,
      data = stan_data,
      seed = .fb_stan_fa_draw_seed(object),
      output_dir = .fb_stan_output_dir(),
      sig_figs = 12L,
      parallel_chains = .fb_stan_parallel_chains(object$stan$num_chains())
    ))
  )

  # Draws x genotypes x columns ---------------------------------------------
  read <- function(name) {
    cols <- sprintf(
      "%s_%d[%d,%d]",
      name,
      i,
      rep(seq_len(n), k + p),
      rep(seq_len(k + p), each = n)
    )
    dm <- posterior::as_draws_matrix(gq$draws(variables = paste0(name, "_", i)))
    S <- nrow(dm)
    array(as.numeric(unclass(dm[, cols])), c(S, n, k + p))
  }
  cond_mean <- read("fa_mean")
  cond_draw <- read("fa_draw")

  # Scores turned with the reported loadings --------------------------------
  lam <- posterior::as_draws_matrix(
    object$stan$draws(variables = sprintf("lambda_%d", i))
  )
  S <- nrow(lam)
  if (dim(cond_mean)[[1L]] != S) {
    stop(
      "flexyBayes internal error: the drawn effects of ",
      .fb_fa_spelling(term),
      " do not line up with the fit's draws.",
      call. = FALSE
    )
  }
  arr_l <- array(
    as.numeric(unclass(lam[, sprintf("lambda_%d[%d]", i, seq_len(p * k))])),
    c(S, p, k)
  )
  rot <- .fb_fa_rotate(arr_l)$R
  turn <- function(arr) {
    # nolint start: commas_linter. Air writes the empty indices as [,,
    out <- arr[,, seq_len(k), drop = FALSE]
    # nolint end
    for (i1 in seq_len(S)) {
      out[i1, , ] <- matrix(arr[i1, , seq_len(k)], n, k) %*%
        matrix(rot[i1, , ], k, k)
    }
    out
  }
  list(
    # nolint start: commas_linter. Air writes the empty indices as [,,
    u_mean = cond_mean[,, k + seq_len(p), drop = FALSE],
    u_draw = cond_draw[,, k + seq_len(p), drop = FALSE],
    # nolint end
    f_mean = turn(cond_mean),
    f_draw = turn(cond_draw)
  )
}


#' ASReml's coefficient names of an fa term's effects and scores
#'
#' `<fa>_<level>:<g>_<genotype>`, or the other way round when the term was
#' written `g:fa(f, k)`, with `<g>` spelled `vm(g, K)` for a relationship
#' matrix.
#'
#' @param term An `fa_gxe` term.
#' @param lev_f The level of f, or `Comp<j>`, of each row.
#' @param lev_g The genotype of each row.
#' @return A character vector.
#' @noRd
#' @keywords internal
.fb_stan_fa_coef_names <- function(term, lev_f, lev_g) {
  spelled <- .fb_fa_spelling(term)
  head_fa <- paste0(
    if (isTRUE(term$rr)) "rr" else "fa",
    "(",
    term$outer,
    ", ",
    term$k,
    ")"
  )
  inner <- if (isFALSE(term$fa_left)) {
    sub(paste0(":", head_fa), "", spelled, fixed = TRUE)
  } else {
    sub(paste0(head_fa, ":"), "", spelled, fixed = TRUE)
  }
  part_fa <- paste0(head_fa, "_", lev_f)
  part_g <- paste0(inner, "_", lev_g)
  if (isFALSE(term$fa_left)) {
    paste0(part_g, ":", part_fa)
  } else {
    paste0(part_fa, ":", part_g)
  }
}


#' The random-effect rows of the fa term
#'
#' Each genotype's effect in each level of f (`level` `"<level>:<g>"`,
#' levels outer and genotypes inner), then its score on each factor
#' (`level` `"Comp<j>:<g>"`), in the orientation of the fit's `loading_`
#' rows. The estimate averages the conditional mean over the draws; the SD
#' and the 95% interval come from one conditional draw per posterior draw.
#' Row names are ASReml's coefficient names.
#'
#' @param object A `flexybayes_stan` fit with an fa term.
#' @return A data frame in the columns every engine's table has.
#' @noRd
#' @keywords internal
.fb_stan_fa_random <- function(object) {
  ir <- .fb_stan_fa_fit_ir(object)
  term <- ir$random_terms[[.fb_stan_fa_position(ir)]]
  eff <- .fb_stan_fa_effects(object)
  S <- dim(eff$u_mean)[[1L]]
  n <- length(term$inner_levels)
  p <- length(term$outer_levels)
  k <- as.integer(term$k)
  mat_mean <- cbind(matrix(eff$u_mean, S), matrix(eff$f_mean, S))
  mat_draw <- cbind(matrix(eff$u_draw, S), matrix(eff$f_draw, S))
  lev_f <- c(
    rep(term$outer_levels, each = n),
    paste0("Comp", rep(seq_len(k), each = n))
  )
  lev_g <- rep(term$inner_levels, p + k)
  tab <- .fb_random_rows(
    group = .fb_fa_spelling(term),
    level = paste0(lev_f, ":", lev_g),
    estimate = colMeans(mat_mean),
    std_error = apply(mat_draw, 2L, stats::sd),
    conf_low = apply(
      mat_draw,
      2L,
      stats::quantile,
      probs = 0.025,
      names = FALSE
    ),
    conf_high = apply(
      mat_draw,
      2L,
      stats::quantile,
      probs = 0.975,
      names = FALSE
    )
  )
  rownames(tab) <- .fb_stan_fa_coef_names(term, lev_f, lev_g)
  tab
}
