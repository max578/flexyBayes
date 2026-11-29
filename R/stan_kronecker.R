# stan_kronecker.R, the composition module of the native Stan route.
#
# A term outer(f):inner(g) whose pair no single module lowers is composed
# from two structures: an outer covariance among the
# levels of f, which carries the term's scale, and an inner correlation (or
# known matrix) among the levels of g. Its effects are vec(U), U the w x J
# matrix L_outer Z L_inner' with Z standard normal, so that
# vec(U) ~ N(0, G_inner (x) G_outer) with the level of f fastest.
#
# The outer structure is lowered by the module that lowers it on its own,
# outer(f):id(g) (R/stan_diag.R, R/stan_correlated.R) or id(f) (the id
# module): this module builds that term (the "pseudo term"), takes the
# module's parameters, transformed parameters and factor, and drops what
# belongs to the identity inner factor it replaces. The inner structures are
# this module's own:
#
# - id(g): the identity;
# - vm(g, K): the Cholesky factor of K, aligned to the levels of g, as data;
# - ar1(g): the AR1 correlation's exact Cholesky factor, with its correlation
#   uniform on (-1, 1), as every AR1 correlation on this route.
#
# The pairs lowered here are outer diag/idh/at (class B), us/cor/corh and
# their parameterisations (class C) or ar1 (class E), by inner id (A), vm (D)
# or ar1 (E), less the pairs another module already lowers, and the
# one-variance term id(f):vm(g, K), written in either order. vm(g, K):id(f)
# reads as id(f):vm(g, K): both orders are one covariance, sigma^2 (K (x) I),
# and the vm() factor is the inner one.
#
# str(~ g + g:x, ~ us(2):id(g)) is the same composition over a design with
# one column per formula term (ASReml's per-column design): the outer
# covariance runs over the columns, the inner over the levels of g, and a
# row's linear predictor sums, over the columns, the column's covariate (1
# for a bare factor) times the effect of the row's level in that column.
# Its outer structure is us() or diag()/idh(), the forms ASReml's str() is
# written with.

# The data column a str() term's columns are read from by the outer module.
.FB_STAN_STR_VAR <- ".fb_str_column"

# The fields each structure node may carry to be composed.
.FB_STAN_KRON_NODE_FIELDS <- list(
  at = c("type", "var", "level"),
  us = c("type", "var", "param", "rank"),
  cor = c("type", "var"),
  corh = c("type", "var"),
  ar1 = c("type", "var"),
  ide = c("type", "var", "var_n", "var_levels"),
  id = c("type", "var", "var_n", "var_levels"),
  simple = c("type", "var", "var_n", "var_levels"),
  vm = c("type", "var", "mat", "cov_representation", "var_n", "var_levels")
)


#' The sharing class of a structure node
#'
#' @param node One structure node of the IR.
#' @return `"A"` (identity), `"B"` (diagonal), `"C"` (outer covariance),
#'   `"D"` (known matrix), `"E"` (AR1), or `NA` when the node carries a type
#'   or a field the composer does not read.
#' @noRd
#' @keywords internal
.fb_stan_kron_class <- function(node) {
  type <- node$type %||% ""
  allowed <- .FB_STAN_KRON_NODE_FIELDS[[type]]
  if (is.null(allowed) || !all(names(node) %in% allowed)) {
    return(NA_character_)
  }
  # vm(g) without its matrix names none the composer can read.
  if (identical(type, "vm") && is.na(node$mat %||% NA_character_)) {
    return(NA_character_)
  }
  switch(
    type,
    at = "B",
    us = ,
    cor = ,
    corh = "C",
    ar1 = "E",
    vm = "D",
    "A"
  )
}


#' The columns of a str() term's formula
#'
#' @param formula The term's first argument, a one-sided formula.
#' @param inner The name of the inner structure's factor.
#' @return A list with one entry per formula term, in the order written:
#'   `factor`, the factor whose level selects the effect, `covariate`, the
#'   numeric column multiplying it or `NULL`, and `label`, the column's name
#'   (`"Intercept"` for the inner factor alone, the covariate's name for the
#'   inner factor by a covariate, the factor's name for another factor).
#'   `NULL` when a term is of another shape.
#' @noRd
#' @keywords internal
.fb_stan_str_columns <- function(formula, inner) {
  if (!inherits(formula, "formula") && !is.call(formula)) {
    return(NULL)
  }
  rhs <- formula[[length(formula)]]
  split <- function(e) {
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      return(c(split(e[[2L]]), split(e[[3L]])))
    }
    list(e)
  }
  columns <- lapply(split(rhs), function(e) {
    if (is.name(e)) {
      v <- as.character(e)
      return(list(
        factor = v,
        covariate = NULL,
        label = if (identical(v, inner)) "Intercept" else v
      ))
    }
    if (
      is.call(e) &&
        identical(e[[1L]], as.name(":")) &&
        length(e) == 3L &&
        is.name(e[[2L]]) &&
        is.name(e[[3L]])
    ) {
      v <- c(as.character(e[[2L]]), as.character(e[[3L]]))
      if (sum(v == inner) == 1L) {
        x <- v[v != inner]
        return(list(factor = inner, covariate = x, label = x))
      }
    }
    NULL
  })
  if (any(vapply(columns, is.null, logical(1L)))) {
    return(NULL)
  }
  labels <- vapply(columns, `[[`, character(1L), "label")
  if (anyDuplicated(labels) > 0L) {
    return(NULL)
  }
  columns
}


#' The two structures of a composed term
#'
#' Data-free: it reads the term as written.
#'
#' @param term One random term of the IR.
#' @return `NULL` when the composer does not lower the term, otherwise a
#'   list: `outer` and `inner`, the structure nodes, `written`, the two
#'   factors in the order the term was written, and `columns`, a str()
#'   term's columns ([.fb_stan_str_columns()]) or `NULL`.
#' @noRd
#' @keywords internal
.fb_stan_kron_sides <- function(term) {
  type <- term$type %||% ""
  # The fields the native route records on the term are not the term's own.
  term <- term[!startsWith(names(term), "stan_")]
  sides <- switch(
    type,
    interaction_generic = {
      if (!all(names(term) %in% c("type", "left", "right"))) {
        return(NULL)
      }
      list(
        outer = term$left,
        inner = term$right,
        written = c(term$left$var, term$right$var)
      )
    },
    vm_gxe = {
      if (!all(names(term) %in% c("type", "inner", "mat", "outer"))) {
        return(NULL)
      }
      list(
        outer = list(type = "ide", var = term$outer),
        inner = list(
          type = "vm",
          var = term$inner,
          mat = term$mat,
          cov_representation = list(format = "dense", data = term$mat)
        ),
        written = c(term$inner, term$outer)
      )
    },
    at_ar1_partial = {
      if (!all(names(term) %in% c("type", "at_var", "level", "row_var"))) {
        return(NULL)
      }
      list(
        outer = list(type = "at", var = term$at_var, level = term$level),
        inner = list(type = "ar1", var = term$row_var),
        written = c(term$at_var, term$row_var)
      )
    },
    str = .fb_stan_str_sides(term),
    NULL
  )
  if (is.null(sides)) {
    return(NULL)
  }
  outer <- .fb_stan_kron_class(sides$outer)
  inner <- .fb_stan_kron_class(sides$inner)
  if (is.na(outer) || is.na(inner)) {
    return(NULL)
  }
  pair_ok <- if (identical(type, "str")) {
    outer %in% c("B", "C") && inner %in% c("A", "D", "E")
  } else {
    (outer %in% c("B", "C", "E") && inner %in% c("A", "D", "E")) ||
      (outer == "A" && inner == "D")
  }
  # cor(f):g is lowered by the equicorrelation module, and the other pairs
  # with an identity inner factor never reach this node type.
  if (!pair_ok || (type != "str" && inner == "A" && outer != "A")) {
    return(NULL)
  }
  # A str() outer structure is us() or diag()/idh(), over as many columns as
  # the formula has terms.
  if (identical(type, "str")) {
    if (!sides$outer$type %in% c("us", "at") || !is.null(sides$outer$level)) {
      return(NULL)
    }
    if (!identical(sides$outer$var, as.character(length(sides$columns)))) {
      return(NULL)
    }
  }
  sides
}


#' The two structures of a str() term
#'
#' @param term A str term, with `formula` and `structure` as written.
#' @return The sides, as [.fb_stan_kron_sides()] returns them before its
#'   class checks, or `NULL`.
#' @noRd
#' @keywords internal
.fb_stan_str_sides <- function(term) {
  if (!all(names(term) %in% c("type", "formula", "structure"))) {
    return(NULL)
  }
  struct <- term$structure
  if (
    !is.call(struct) ||
      !inherits(struct, "formula") && !identical(struct[[1L]], as.name("~"))
  ) {
    return(NULL)
  }
  e <- struct[[length(struct)]]
  if (!is.call(e) || !identical(e[[1L]], as.name(":")) || length(e) != 3L) {
    return(NULL)
  }
  outer <- .walk(e[[2L]])
  inner <- .walk(e[[3L]])
  if (length(outer) != 1L || length(inner) != 1L) {
    return(NULL)
  }
  columns <- .fb_stan_str_columns(term$formula, inner[[1L]]$var %||% "")
  if (is.null(columns)) {
    return(NULL)
  }
  list(
    outer = outer[[1L]],
    inner = inner[[1L]],
    written = inner[[1L]]$var,
    columns = columns
  )
}


#' The term as the user wrote it
#'
#' @param term A random term the composer reads.
#' @return A string.
#' @noRd
#' @keywords internal
.fb_stan_kron_spelling <- function(term) {
  node <- function(n) {
    if (is.null(n)) {
      return("?")
    }
    if (identical(n$type, "simple")) {
      return(n$var %||% "?")
    }
    if (identical(n$type, "interaction_generic")) {
      return(paste0(node(n$left), ":", node(n$right)))
    }
    # at(f) with no levels is diag(f), the spelling a reader knows it by.
    fn <- switch(
      n$type,
      ide = "id",
      at = if (is.null(n$level)) "diag" else "at",
      n$param %||% n$type
    )
    args <- c(
      n$var,
      if (identical(n$type, "vm")) n$mat,
      if (!is.null(n$level)) n$level,
      if (!is.null(n$rank)) n$rank
    )
    paste0(fn, "(", paste(args, collapse = ", "), ")")
  }
  switch(
    term$type %||% "",
    interaction_generic = paste0(node(term$left), ":", node(term$right)),
    vm_gxe = paste0(
      "vm(",
      term$inner,
      ", ",
      term$mat,
      "):id(",
      term$outer,
      ")"
    ),
    at_ar1_partial = paste0(
      node(list(type = "at", var = term$at_var, level = term$level)),
      ":ar1(",
      term$row_var,
      ")"
    ),
    str = paste0(
      "str(",
      paste(deparse(term$formula), collapse = ""),
      ", ",
      paste(deparse(term$structure), collapse = ""),
      ")"
    ),
    term$type %||% "?"
  )
}


#' The prior key of a composed term's standard deviations
#'
#' The `sd(group = )` key the default prior walker gives the term
#' ([.fb_default_prior_targets()]): the key of the outer structure's own
#' module (the inner factor for diag, us, cor and corh, `spatial` for ar1),
#' and the two factors joined by a colon, as written, for the one-variance
#' id(f):vm(g, K).
#'
#' @param term One random term of the IR.
#' @return A string, or `NULL` when the composer does not lower the term.
#' @noRd
#' @keywords internal
.fb_stan_kron_key <- function(term) {
  sides <- .fb_stan_kron_sides(term)
  if (is.null(sides)) {
    return(NULL)
  }
  switch(
    EXPR = .fb_stan_kron_class(sides$outer),
    A = paste(sides$written, collapse = ":"),
    E = "spatial",
    sides$inner$var
  )
}


#' The term the outer structure's module lowers
#'
#' @param sides The term's sides, from [.fb_stan_kron_sides()].
#' @return An IR term of the outer structure by the identity on the inner
#'   factor (an id() term for the identity outer structure), not yet filled.
#' @noRd
#' @keywords internal
.fb_stan_kron_pseudo <- function(sides) {
  o <- sides$outer
  ov <- if (is.null(sides$columns)) o$var else .FB_STAN_STR_VAR
  iv <- sides$inner$var
  switch(
    o$type,
    at = list(type = "at_simple", outer = ov, level = o$level, inner = iv),
    us = c(
      list(type = "us_gxe", outer = ov, inner = iv),
      Filter(Negate(is.null), o[c("param", "rank")])
    ),
    cor = list(
      type = "interaction_generic",
      left = list(type = "cor", var = ov),
      right = list(type = "ide", var = iv)
    ),
    corh = list(type = "corh_gxe", outer = ov, inner = iv),
    ar1 = list(
      type = "ar1_spatial",
      row_var = ov,
      col_var = iv,
      col_ar1 = FALSE
    ),
    list(type = "ide", var = ov)
  )
}


#' The data a composed term's outer module reads
#'
#' For a str() term, the analysis data with one more column naming each
#' formula term's column. The outer module reads that column as the levels
#' of a factor.
#'
#' @param term A composed term, filled or not.
#' @param data The analysis data.
#' @return A data frame.
#' @noRd
#' @keywords internal
.fb_stan_kron_frame <- function(term, data) {
  sides <- .fb_stan_kron_sides(term)
  if (is.null(sides$columns)) {
    return(data)
  }
  labels <- vapply(sides$columns, `[[`, character(1L), "label")
  if (nrow(data) < length(labels)) {
    .fb_stan_not_lowered(paste0(
      .fb_stan_kron_spelling(term),
      " on fewer rows than it has columns"
    ))
  }
  data[[.FB_STAN_STR_VAR]] <- factor(
    rep_len(labels, nrow(data)),
    levels = labels
  )
  data
}


#' Record the levels, the outer module's term and the known matrix of each
#' composed term
#'
#' Each composed term gains `stan_outer_levels` (the kept levels of f, or a
#' str() term's column labels), `stan_inner_levels`, `stan_pseudo` (the
#' outer structure's term, filled for its module) and, for an inner vm()
#' structure whose known matrices were recorded ([.fb_stan_vm_fill()]),
#' `stan_K`, the matrix over the inner levels. Levels follow
#' `levels(factor(x))`, as on the other native modules, and an inner vm()
#' structure adds the levels of K without records ([.fb_stan_vm_levels()]).
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @return The IR, its composed terms filled.
#' @noRd
#' @keywords internal
.fb_stan_kron_fill <- function(ir, data) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    sides <- .fb_stan_kron_sides(term)
    if (is.null(sides)) {
      next
    }
    spelling <- .fb_stan_kron_spelling(term)
    frame <- .fb_stan_kron_frame(term, data)
    used <- c(
      if (is.null(sides$columns)) sides$outer$var,
      sides$inner$var,
      unlist(lapply(sides$columns, function(k) c(k$factor, k$covariate)))
    )
    absent <- setdiff(used, names(data))
    if (length(absent) > 0L) {
      .fb_stan_not_lowered(paste0(
        spelling,
        ", whose ",
        if (length(absent) == 1L) "column " else "columns ",
        paste(absent, collapse = ", "),
        if (length(absent) == 1L) " is" else " are",
        " not in the data"
      ))
    }
    ov <- if (is.null(sides$columns)) sides$outer$var else .FB_STAN_STR_VAR
    outer_levels <- levels(factor(frame[[ov]]))
    if (identical(sides$outer$type, "at")) {
      outer_levels <- .fb_at_selected_levels(
        sides$outer$var,
        sides$outer$level,
        outer_levels,
        paste0(":", sides$inner$var)
      )
    }
    inner_levels <- levels(factor(data[[sides$inner$var]]))
    if (
      identical(sides$inner$type, "vm") &&
        !is.null(term$stan_known_matrices)
    ) {
      inner_levels <- .fb_stan_vm_levels(
        sides$inner,
        term$stan_known_matrices,
        inner_levels
      )
    }
    term$stan_outer_levels <- outer_levels
    term$stan_inner_levels <- inner_levels

    # The outer structure's term, filled as its own module fills it.
    pseudo <- .fb_stan_kron_pseudo(sides)
    if (identical(pseudo$type, "at_simple")) {
      pseudo$outer_levels <- outer_levels
      pseudo$n_outer <- length(outer_levels)
      pseudo$inner_levels <- inner_levels
      pseudo$n_inner <- length(inner_levels)
    }
    # The us module tells full-order chol() from chol(f, k) by the number
    # of outer levels; chol(f) written with no order is full order, as the
    # parser records it for a chol(f):g term.
    if (identical(pseudo$type, "us_gxe")) {
      pseudo$outer_levels <- outer_levels
      pseudo$n_outer <- length(outer_levels)
      if (identical(pseudo$param, "chol") && is.null(pseudo$rank)) {
        pseudo$rank <- length(outer_levels)
      }
    }
    if (identical(pseudo$type, "ide")) {
      pseudo$var_n <- length(outer_levels)
      pseudo$var_levels <- outer_levels
    }
    pi <- ir
    pi$random_terms[[i]] <- pseudo
    term$stan_pseudo <- .fb_stan_cov_fill(pi, frame)$random_terms[[i]]

    if (
      identical(sides$inner$type, "vm") &&
        !is.null(term$stan_known_matrices)
    ) {
      node <- sides$inner
      node$var_levels <- inner_levels
      term$stan_K <- .fb_stan_vm_matrix(node, term$stan_known_matrices)
    }
    ir$random_terms[[i]] <- term
  }
  ir
}


#' A composed term with its levels recorded
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return The term. Stops when it was not filled.
#' @noRd
#' @keywords internal
.fb_stan_kron_term <- function(ir, i) {
  term <- ir$random_terms[[i]]
  if (is.null(term$stan_pseudo)) {
    stop(
      "flexyBayes internal error: the levels of ",
      .fb_stan_kron_spelling(term),
      " were not read from the data before the program was written.",
      call. = FALSE
    )
  }
  term
}


#' The module that lowers a composed term's outer structure
#'
#' @param term A filled composed term.
#' @return The module's manifest entry. Refuses by name an outer structure
#'   no module lowers (a parameterisation not yet on this route).
#' @noRd
#' @keywords internal
.fb_stan_kron_delegate <- function(term) {
  id <- .fb_stan_match_module(term$stan_pseudo)
  if (is.null(id)) {
    .fb_stan_not_lowered(
      paste0("the random term ", .fb_stan_kron_spelling(term)),
      "flexyBayes has no INLA or brms lowering for it either."
    )
  }
  .fb_stan_modules()[[id]]
}


#' The IR the outer structure's module reads
#'
#' The model's IR with the composed term replaced by its outer structure's
#' term, with the scalar pair as its priors: the outer module writes its
#' lines with no check of the model's prior, and this module states the
#' term's prior lines from the model's own prior slots.
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return An `fb_terms` object.
#' @noRd
#' @keywords internal
.fb_stan_kron_pseudo_ir <- function(ir, i) {
  pi <- ir
  pi$random_terms[[i]] <- .fb_stan_kron_term(ir, i)$stan_pseudo
  pi$priors <- list(legacy = TRUE, fixed_sd = 1, vc_sd = 1)
  pi
}


#' The name a Stan declaration declares
#'
#' @param lines Program lines, each one declaration.
#' @return The declared names.
#' @noRd
#' @keywords internal
.fb_stan_declared_name <- function(lines) {
  x <- sub("\\s=\\s.*$", "", sub(";\\s*$", "", lines))
  sub("^.*[^A-Za-z0-9_]([A-Za-z][A-Za-z0-9_]*)$", "\\1", x)
}


#' The outer module's lowering, with its inner identity factor dropped
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return A list: `module`, the outer structure's manifest entry; `pi`, the
#'   IR it reads; `outer`, the term's outer factor ([.fb_stan_factor()]);
#'   `drop`, the names the module declares for the identity inner factor and
#'   its row indices, which this module replaces.
#' @noRd
#' @keywords internal
.fb_stan_kron_outer <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  module <- .fb_stan_kron_delegate(term)
  pi <- .fb_stan_kron_pseudo_ir(ir, i)
  f <- module$factors(pi, i)
  drop <- sprintf(c("idx_%d", "obs_%d", "M_%d", "z_%d", "u_%d"), i)
  if (identical(f$outer$form, "scalar")) {
    # One standard deviation over the outer factor's levels: the module's
    # inner factor runs over them, and the SD scales it.
    outer <- switch(
      f$inner$form,
      identity = .fb_stan_factor(
        "diagonal",
        f$inner$size,
        sprintf("rep_vector(%s, %s)", f$outer$expr, f$inner$size)
      ),
      diagonal = .fb_stan_factor(
        "diagonal",
        f$inner$size,
        sprintf("(%s * %s)", f$outer$expr, f$inner$expr)
      ),
      dense = .fb_stan_factor(
        "dense",
        f$inner$size,
        sprintf("(%s * %s)", f$outer$expr, f$inner$expr)
      )
    )
  } else {
    if (!identical(f$inner$form, "identity")) {
      stop(
        "flexyBayes internal error: the outer structure of ",
        .fb_stan_kron_spelling(term),
        " has an inner factor of its own.",
        call. = FALSE
      )
    }
    outer <- f$outer
    drop <- c(drop, f$inner$size)
  }
  list(module = module, pi = pi, outer = outer, drop = drop)
}


#' The inner factor of a composed term
#'
#' @param term A filled composed term.
#' @param i The term's position among the random terms.
#' @return The factor ([.fb_stan_factor()]).
#' @noRd
#' @keywords internal
.fb_stan_kron_inner <- function(term, i) {
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  switch(
    EXPR = .fb_stan_kron_class(.fb_stan_kron_sides(term)$inner),
    A = .fb_stan_factor("identity", s("Q_%d")),
    D = .fb_stan_factor("dense", s("Q_%d"), s("LKin_%d")),
    E = .fb_stan_factor("dense", s("Q_%d"), s("fb_ar1_factor(rhoin_%d, Q_%d)"))
  )
}


#' The factors of composed term i
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_factors <- function(ir, i) {
  list(
    outer = .fb_stan_kron_outer(ir, i)$outer,
    inner = .fb_stan_kron_inner(.fb_stan_kron_term(ir, i), i)
  )
}


#' The modules whose functions a composed term's program calls
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_requires <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  c(
    .fb_stan_kron_delegate(term)$id,
    if (identical(.fb_stan_kron_sides(term)$inner$type, "ar1")) "ar1"
  )
}


#' The program fragments of composed term i
#'
#' The outer module's data, parameters and transformed parameters, less its
#' identity inner factor and row indices; the inner factor's size `Q_i` and
#' its data or correlation; the standardised effects; the composer's line;
#' and the rows' reading of the effects. A str() term reads, for each column
#' k, the effect at `pos_i[n, k]` times the covariate `Xs_i[n, k]`. Every
#' prior line is written from the model's slots. Under an r2d2m2() budget
#' the outer module's standard deviation is dropped from its parameters:
#' the fixed part declares and sets it from its share
#' (`.fb_stan_kron_budget_share()`).
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return A list of fragments, as a module's `lower()` returns.
#' @noRd
#' @keywords internal
.fb_stan_kron_lower <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  sides <- .fb_stan_kron_sides(term)
  o <- .fb_stan_kron_outer(ir, i)
  frag <- o$module$lower(o$pi, i)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  drop <- c(o$drop, if (.fb_stan_budget_sets(ir, s("sd_%d"))) s("sd_%d"))
  keep <- function(lines) {
    lines[!.fb_stan_declared_name(lines) %in% drop]
  }
  ws <- o$outer$size
  inner <- .fb_stan_kron_inner(term, i)
  str <- !is.null(sides$columns)
  rows <- if (str) {
    c(
      sprintf(
        "  array[N, %s] int<lower=1, upper=%s * Q_%d> pos_%d;",
        ws,
        ws,
        i,
        i
      ),
      sprintf("  matrix[N, %s] Xs_%d;", ws, i)
    )
  } else {
    c(
      s("  int<lower=0, upper=N> M_%d;"),
      s("  array[M_%d] int<lower=1, upper=N> obs_%d;"),
      sprintf(
        "  array[M_%d] int<lower=1, upper=%s * Q_%d> idx_%d;",
        i,
        ws,
        i,
        i
      )
    )
  }
  # The loop over the columns is one statement, so it needs no braces.
  eta <- if (str) {
    sprintf(
      "  for (k in 1:%s) eta += col(Xs_%d, k) .* u_%d[pos_%d[:, k]];",
      ws,
      i,
      i,
      i
    )
  } else {
    s("  eta[obs_%d] += u_%d[idx_%d];")
  }
  slots <- .fb_stan_kron_prior_slots(ir, i)
  list(
    data = c(
      keep(frag$data),
      s("  int<lower=1> Q_%d;"),
      if (identical(inner$expr, s("LKin_%d"))) {
        s("  cholesky_factor_cov[Q_%d] LKin_%d;")
      },
      rows
    ),
    parameters = c(
      keep(frag$parameters),
      if (identical(sides$inner$type, "ar1")) {
        s("  real<lower=-1, upper=1> rhoin_%d;")
      },
      sprintf("  vector[%s * Q_%d] z_%d;", ws, i, i)
    ),
    transformed = c(
      keep(frag$transformed),
      .fb_stan_compose(i, o$outer, inner)
    ),
    eta = eta,
    priors = c(
      unlist(
        lapply(slots$parameter, function(p) .fb_stan_prior_line(ir, p)),
        use.names = FALSE
      ),
      s("  target += std_normal_lpdf(z_%d);")
    )
  )
}


#' The program data of composed term i
#'
#' Each row's effect in a column is at position a + (b - 1) w of vec(U),
#' with a the column (a str() term's formula term, or the row's level of
#' f) among w, and b the row's level of the inner factor. A row in a level
#' of f that at(f, levels) does not keep takes no effect.
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list of the program's data for the term. Refuses by name
#'   a value that is missing or outside its recorded levels, and a
#'   covariate that is missing or not numeric.
#' @noRd
#' @keywords internal
.fb_stan_kron_data <- function(ir, i, data) {
  ir <- .fb_stan_cov_fill(ir, data)
  term <- .fb_stan_kron_term(ir, i)
  sides <- .fb_stan_kron_sides(term)
  spelling <- .fb_stan_kron_spelling(term)
  o <- .fb_stan_kron_outer(ir, i)
  frame <- .fb_stan_kron_frame(term, data)
  outer_data <- if (is.null(o$module$stan_data)) {
    pseudo <- o$pi$random_terms[[i]]
    stats::setNames(list(length(pseudo$var_levels)), sprintf("J_%d", i))
  } else {
    o$module$stan_data(o$pi, i, frame)
  }
  outer_data <- outer_data[!names(outer_data) %in% o$drop]

  w <- length(term$stan_outer_levels)
  lev <- term$stan_inner_levels
  refuse <- function(what) {
    .fb_stan_not_lowered(paste0(
      spelling,
      " with ",
      what,
      " that is missing or outside its recorded levels"
    ))
  }
  out <- list(length(lev))
  names(out) <- sprintf("Q_%d", i)
  if (!is.null(term$stan_K)) {
    out[[sprintf("LKin_%d", i)]] <- unname(t(chol(term$stan_K)))
  } else if (identical(sides$inner$type, "vm")) {
    stop(
      "flexyBayes internal error: the known matrix of ",
      spelling,
      " was not recorded before its data were written.",
      call. = FALSE
    )
  }

  if (!is.null(sides$columns)) {
    pos <- vapply(
      seq_along(sides$columns),
      function(k) {
        b <- match(as.character(data[[sides$columns[[k]]$factor]]), lev)
        if (anyNA(b)) {
          refuse(paste0("a value of ", sides$columns[[k]]$factor))
        }
        k + (b - 1L) * w
      },
      integer(nrow(data))
    )
    xs <- vapply(
      sides$columns,
      function(k) {
        if (is.null(k$covariate)) {
          return(rep(1, nrow(data)))
        }
        x <- data[[k$covariate]]
        if (!is.numeric(x) || anyNA(x)) {
          .fb_stan_not_lowered(paste0(
            spelling,
            " with the covariate ",
            k$covariate,
            " missing or not numeric"
          ))
        }
        as.numeric(x)
      },
      numeric(nrow(data))
    )
    out[[sprintf("pos_%d", i)]] <- matrix(pos, nrow = nrow(data))
    out[[sprintf("Xs_%d", i)]] <- matrix(xs, nrow = nrow(data))
    .fb_stan_kron_scale_check(ir, i, term, data)
    return(c(outer_data, out))
  }

  f <- as.character(data[[sides$outer$var]])
  if (anyNA(f)) {
    refuse(paste0("a value of ", sides$outer$var))
  }
  a <- match(f, term$stan_outer_levels)
  if (!identical(sides$outer$type, "at") && anyNA(a)) {
    refuse(paste0("a value of ", sides$outer$var))
  }
  obs <- which(!is.na(a))
  b <- match(as.character(data[[sides$inner$var]]), lev)[obs]
  if (anyNA(b)) {
    refuse(paste0("a value of ", sides$inner$var))
  }
  out[[sprintf("M_%d", i)]] <- length(obs)
  out[[sprintf("obs_%d", i)]] <- array(obs, dim = length(obs))
  out[[sprintf("idx_%d", i)]] <- array(a[obs] + (b - 1L) * w, dim = length(obs))
  .fb_stan_kron_scale_check(ir, i, term, data)
  c(outer_data, out)
}


#' The scaling constants of composed term i, from the data
#'
#' Row n of the term has variance `G_outer[a, a] G_inner[b, b]` x_n^2 per
#' unit variance of its standard deviation, with a its outer level (or a
#' str() term's column), b its inner level and x_n the column's covariate
#' (1 elsewhere). Every outer correlation has a unit diagonal, and G_inner
#' `[b, b]` is `K[b, b]` for an inner vm(g, K) and 1 for id and ar1. So, with
#' Ferrari and Ventrucci (2025, eq. 4) averaged over the N rows, the
#' constant of outer position a is C_a = (1/N) sum over the rows in a of
#' x_n^2 k_b, and a term with one standard deviation has the sum of them.
#' Rows outside the levels at(f, levels) keeps add nothing but count in N.
#' Joining K into C is our own extension, as for a lone vm() term
#' (R/stan_vm.R). Computed from the data frame's columns and the recorded
#' levels, not from the program's indices.
#'
#' @param term A filled composed term.
#' @param frame The analysis data.
#' @return One constant per outer position: per outer level, or per str()
#'   column.
#' @noRd
#' @keywords internal
.fb_stan_kron_scale <- function(term, frame) {
  sides <- .fb_stan_kron_sides(term)
  n <- nrow(frame)
  vm <- identical(sides$inner$type, "vm")
  if (vm && is.null(term$stan_K)) {
    stop(
      "flexyBayes internal error: the known matrix of ",
      .fb_stan_kron_spelling(term),
      " was not recorded before its scaling constants were computed.",
      call. = FALSE
    )
  }
  k_of <- function(v) {
    b <- match(as.character(frame[[v]]), term$stan_inner_levels)
    if (vm) diag(term$stan_K)[b] else rep(1, n)
  }
  if (!is.null(sides$columns)) {
    return(vapply(
      sides$columns,
      function(col) {
        x <- if (is.null(col$covariate)) 1 else frame[[col$covariate]]
        sum(x^2 * k_of(col$factor)) / n
      },
      numeric(1L)
    ))
  }
  a <- match(as.character(frame[[sides$outer$var]]), term$stan_outer_levels)
  k <- k_of(sides$inner$var)
  vapply(
    seq_along(term$stan_outer_levels),
    function(e) sum(k[which(a == e)]) / n,
    numeric(1L)
  )
}


#' Refuse a share of composed term i that the data give no variance
#'
#' Under an r2d2m2() budget an outer position whose scaling constant is 0
#' would take an infinite standard deviation. A str() column whose
#' covariate is 0 on every row is one. An outer level with no rows is
#' another, as ruled for diag() and us(); here the outer levels are read
#' from the data, so none is empty, and the one check covers both.
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_scale_check <- function(ir, i, term, data) {
  if (!.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
    return(invisible(NULL))
  }
  zero <- which(.fb_stan_kron_scale(term, data) == 0)
  if (length(zero) > 0L) {
    sides <- .fb_stan_kron_sides(term)
    position <- term$stan_outer_levels[[zero[[1L]]]]
    .fb_stan_not_lowered(
      paste0(
        "an r2d2m2() budget over ",
        .fb_stan_kron_spelling(term),
        ", whose ",
        if (is.null(sides$columns)) {
          paste0("level ", position, " of ", sides$outer$var)
        } else {
          paste0("column ", position)
        },
        " adds no variance in these data (its scaling constant is 0)"
      ),
      instead = "Drop that column or level from the term, or drop r2d2m2()."
    )
  }
  invisible(NULL)
}


#' The prior slots of composed term i
#'
#' The outer module's own slots, or one standard deviation for a module
#' that states none, keyed by [.fb_stan_kron_key()], and the inner AR1
#' correlation's uniform prior on (-1, 1).
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return Slot rows in the columns of [.fb_stan_ir_prior_slots()].
#' @noRd
#' @keywords internal
.fb_stan_kron_prior_slots <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  key <- .fb_stan_kron_key(term)
  module <- .fb_stan_kron_delegate(term)
  rows <- if (is.null(module$prior_slots)) {
    data.frame(
      parameter = sprintf("sd_%d", i),
      section = "random",
      target_key = key,
      structure = term$type,
      input_id = NA_character_,
      distribution = NA_character_,
      location = NA_real_,
      scale = NA_real_,
      stringsAsFactors = FALSE
    )
  } else {
    module$prior_slots(.fb_stan_kron_pseudo_ir(ir, i), i)
  }
  rows$target_key <- key
  if (identical(.fb_stan_kron_sides(term)$inner$type, "ar1")) {
    rows <- rbind(
      rows,
      data.frame(
        parameter = sprintf("rhoin_%d", i),
        section = "random",
        target_key = key,
        structure = "ar1_correlation",
        input_id = NA_character_,
        distribution = "fb_uniform",
        location = -1,
        scale = 1,
        stringsAsFactors = FALSE
      )
    )
  }
  rows
}


#' The share of composed term i in the r2d2m2() budget
#'
#' The outer structure's module states the standard deviation it shares,
#' its size, count and declaration (`.fb_stan_budget_shares()`); this
#' module states the scaling constants (`.fb_stan_kron_scale()`), counted
#' in transformed data from the term's own rows. A row's outer position
#' is `(idx_i - 1) % w + 1` and its inner level `(idx_i - 1) %/% w + 1`,
#' with w the outer size; a str() term reads column k's inner level from
#' `pos_i[n, k]` and its covariate from `Xs_i[n, k]`. For an inner
#' vm(g, K), `K[b, b]` is `rows_dot_self(LKin_i)`, since LKin_i is the
#' Cholesky factor of K. `.fb_stan_budget_check()` has refused an outer
#' module with no share, and the banded chol(f, k).
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return A share entry, as `.fb_stan_budget_shares()` lists it.
#' @noRd
#' @keywords internal
.fb_stan_kron_budget_share <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  sides <- .fb_stan_kron_sides(term)
  o <- .fb_stan_kron_outer(ir, i)
  share <- o$module$budget_share(o$pi, i)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  ws <- o$outer$size
  vm <- identical(sides$inner$type, "vm")
  per_position <- !is.null(share$size)
  # K[b, b] of a row's inner level b, or 1 for an inner id or ar1.
  k <- function(b) if (vm) sprintf("kin_%d[%s]", i, b) else "1.0"
  inner_of <- function(cell) sprintf("((%s - 1) %%/%% %s) + 1", cell, ws)
  body <- if (!is.null(sides$columns)) {
    c(
      "    for (n in 1:N) {",
      sprintf("      for (k in 1:%s) {", ws),
      sprintf(
        "        C_%d[k] += square(Xs_%d[n, k]) * %s / N;",
        i,
        i,
        k(inner_of(s("pos_%d[n, k]")))
      ),
      "      }",
      "    }"
    )
  } else {
    c(
      s("    for (m in 1:M_%d) {"),
      sprintf(
        "      C_%d%s += %s / N;",
        i,
        if (per_position) {
          sprintf("[((idx_%d[m] - 1) %% %s) + 1]", i, ws)
        } else {
          ""
        },
        k(inner_of(s("idx_%d[m]")))
      ),
      "    }"
    )
  }
  share$scale <- s("C_%d")
  share$scale_data <- c(
    if (per_position) {
      sprintf("  vector[%s] C_%d = rep_vector(0, %s);", ws, i, ws)
    } else {
      s("  real C_%d = 0;")
    },
    "  {",
    if (vm) s("    vector[Q_%d] kin_%d = rows_dot_self(LKin_%d);"),
    body,
    "  }"
  )
  # The term is read again from the frame, which records its known matrix
  # as the data and the reference do.
  share$reference_scale <- function(frame) {
    filled <- .fb_stan_kron_term(.fb_stan_cov_fill(ir, frame), i)
    C <- .fb_stan_kron_scale(filled, frame)
    if (per_position) C else sum(C)
  }
  share
}


#' The canonical names of composed term i's draws
#'
#' The outer structure's parameters take the names its own module gives
#' them on outer(f):g (`sd_<g>__<f><level>`, `cor_<g>__<f><a>__<f><b>`,
#' `sd_spatial`, `rho_<f>`), and the SD of id(f):vm(g, K) is
#' `sd_<f>:<g>`, as written. An inner AR1 correlation is `rho_<g>`. The
#' effects are `r_<f>:<g>[<a>:<b>]`, the factors in the order written.
#'
#' A str() term's parameters are those of the correlated slope (x | g)
#' that the term is: `sd_<g>` for the column of the factor alone,
#' `sd_<x>_<g>` for the column of g by x, and `cor_<g>__<a>__<b>` for the
#' correlation of columns a and b, as the INLA and brms routes name them.
#' Its effects are `r_<g>[<level>,<column>]`. Over an inner vm(g, K) the
#' group in each of these names is `vm_<g>` (.fb_vm_group()), as for a lone
#' vm(g, K) term: `sd_vm_<g>` is the column of the factor alone.
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_kron_draw_names <- function(ir, i) {
  term <- .fb_stan_kron_term(ir, i)
  sides <- .fb_stan_kron_sides(term)
  module <- .fb_stan_kron_delegate(term)
  group <- paste(sides$written, collapse = ":")
  # A one-variance term (the id module's) is named by its written group,
  # gen:env, not by the outer factor the id module would name alone.
  parameters <- if (is.null(module$draw_names) || identical(module$id, "id")) {
    stats::setNames(paste0("sd_", group), sprintf("sd_%d", i))
  } else {
    module$draw_names(.fb_stan_kron_pseudo_ir(ir, i), i)$parameters
  }
  if (identical(sides$inner$type, "ar1")) {
    parameters <- c(
      parameters,
      stats::setNames(paste0("rho_", sides$inner$var), sprintf("rhoin_%d", i))
    )
  }
  a <- term$stan_outer_levels
  b <- term$stan_inner_levels
  outer_index <- rep(a, times = length(b))
  inner_index <- rep(b, each = length(a))

  if (!is.null(sides$columns)) {
    g <- sides$inner$var
    named <- if (identical(sides$inner$type, "vm")) .fb_vm_group(g) else g
    p <- gsub(.FB_STAN_STR_VAR, "", parameters, fixed = TRUE)
    intercept <- p == paste0("sd_", g, "__Intercept")
    p[intercept] <- paste0("sd_", named)
    slope <- startsWith(p, paste0("sd_", g, "__")) & !intercept
    p[slope] <- paste0(
      "sd_",
      substring(p[slope], nchar(paste0("sd_", g, "__")) + 1L),
      "_",
      named
    )
    correlation <- startsWith(p, paste0("cor_", g, "__"))
    p[correlation] <- paste0(
      "cor_",
      named,
      substring(p[correlation], nchar(paste0("cor_", g)) + 1L)
    )
    parameters[] <- p
    effects <- sprintf("r_%s[%s,%s]", named, inner_index, outer_index)
  } else {
    cells <- if (identical(sides$written[[1L]], sides$outer$var)) {
      paste0(outer_index, ":", inner_index)
    } else {
      paste0(inner_index, ":", outer_index)
    }
    effects <- sprintf("r_%s[%s]", group, cells)
  }
  list(
    parameters = parameters,
    effects = stats::setNames(
      effects,
      sprintf("u_%d[%d]", i, seq_along(effects))
    )
  )
}


#' The parameters of composed term i, for the dense reference
#'
#' The outer module's parameters less its standardised effects, the inner
#' AR1 correlation, and the standardised effects of the whole term, in the
#' program's declaration order. Under an r2d2m2() budget the standard
#' deviation is not a parameter of the term: the fixed part sets it from
#' its share.
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_reference_layout <- function(ir, i, data) {
  ir <- .fb_stan_cov_fill(ir, data$frame)
  term <- .fb_stan_kron_term(ir, i)
  o <- .fb_stan_kron_outer(ir, i)
  ref <- data
  ref$frame <- .fb_stan_kron_frame(term, data$frame)
  layout <- o$module$reference_layout(o$pi, i, ref)
  layout$z <- NULL
  if (.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
    layout$sd <- NULL
  }
  if (identical(.fb_stan_kron_sides(term)$inner$type, "ar1")) {
    layout$rhoin <- list(size = 1L, lower = -1, upper = 1)
  }
  layout$z <- list(
    size = length(term$stan_outer_levels) * length(term$stan_inner_levels),
    lower = -Inf
  )
  layout
}


#' The outer factor of composed term i as a dense matrix
#'
#' Read column by column from the outer module's own dense reference: the
#' outer structure's term over one level of the inner factor, observed once
#' at each outer level in order, has effects L_outer z, so its effects at
#' the k-th unit vector are the factor's k-th column.
#'
#' @param ir An `fb_terms` object, its composed terms filled.
#' @param i The term's position among the random terms.
#' @param theta The outer structure's constrained parameters.
#' @return The w x w factor.
#' @noRd
#' @keywords internal
.fb_stan_kron_reference_outer <- function(ir, i, theta) {
  term <- .fb_stan_kron_term(ir, i)
  module <- .fb_stan_kron_delegate(term)
  pseudo <- term$stan_pseudo
  lev <- term$stan_outer_levels
  w <- length(lev)
  frame <- data.frame(row.names = seq_len(w))
  if (identical(pseudo$type, "ide")) {
    frame[[pseudo$var]] <- factor(lev, levels = lev)
  } else {
    v <- .fb_stan_kron_pseudo_vars(pseudo)
    frame[[v$outer]] <- factor(lev, levels = lev)
    frame[[v$inner]] <- factor(rep("1", w))
    if (identical(pseudo$type, "at_simple")) {
      pseudo$inner_levels <- "1"
      pseudo$n_inner <- 1L
    }
  }
  probe <- ir
  probe$random_terms <- list(pseudo)
  probe$residual_terms <- list(list(type = "units"))
  probe$priors <- list(legacy = TRUE, fixed_sd = 1, vc_sd = 1)
  probe <- .fb_stan_cov_fill(probe, frame)
  vapply(
    seq_len(w),
    function(k) {
      e <- numeric(w)
      e[[k]] <- 1
      module$reference_density(
        probe,
        1L,
        c(theta, list(z = e)),
        list(frame = frame)
      )$eta
    },
    numeric(w)
  )
}


#' The factor variables of an outer structure's term
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_pseudo_vars <- function(pseudo) {
  switch(
    pseudo$type,
    at_simple = ,
    us_gxe = ,
    corh_gxe = list(outer = pseudo$outer, inner = pseudo$inner),
    interaction_generic = list(
      outer = pseudo$left$var,
      inner = pseudo$right$var
    ),
    ar1_spatial = list(outer = pseudo$row_var, inner = pseudo$col_var)
  )
}


#' The dense log density and effects of composed term i
#'
#' Written from the model: vec(U) = (L_inner (x) L_outer) z, with L_outer
#' read from the outer module's dense reference
#' ([.fb_stan_kron_reference_outer()]) and L_inner the identity, chol(K)
#' or the Cholesky factor of rho^|a - b| from chol(), read by each row
#' through a dense design over the cells, the outer level fastest: the
#' row's indicator of its cell, or for a str() term the sum over the
#' columns of the covariate times the indicator of the row's level in that
#' column. The prior of each slot is read from the model's slots; a
#' standard deviation the r2d2m2() budget sets adds no density of its own
#' (`.fb_stan_reference_sd_prior()`).
#'
#' @noRd
#' @keywords internal
.fb_stan_kron_reference_density <- function(ir, i, theta, data) {
  ir <- .fb_stan_cov_fill(ir, data$frame)
  term <- .fb_stan_kron_term(ir, i)
  sides <- .fb_stan_kron_sides(term)
  w <- length(term$stan_outer_levels)
  q <- length(term$stan_inner_levels)
  outer_theta <- theta[setdiff(names(theta), c("rhoin", "z"))]
  L_outer <- .fb_stan_kron_reference_outer(ir, i, outer_theta)
  L_inner <- switch(
    sides$inner$type,
    vm = t(chol(term$stan_K)),
    ar1 = t(chol(theta$rhoin^abs(outer(seq_len(q), seq_len(q), "-")))),
    diag(q)
  )
  u <- drop(kronecker(L_inner, L_outer) %*% theta$z)

  frame <- data$frame
  n <- nrow(frame)
  design <- matrix(0, n, w * q)
  inner_of <- function(v) {
    match(as.character(frame[[v]]), term$stan_inner_levels)
  }
  if (!is.null(sides$columns)) {
    for (k in seq_along(sides$columns)) {
      col <- sides$columns[[k]]
      x <- if (is.null(col$covariate)) rep(1, n) else frame[[col$covariate]]
      cell <- k + (inner_of(col$factor) - 1L) * w
      design[cbind(seq_len(n), cell)] <- design[cbind(seq_len(n), cell)] + x
    }
  } else {
    a <- match(as.character(frame[[sides$outer$var]]), term$stan_outer_levels)
    kept <- which(!is.na(a))
    cell <- a[kept] + (inner_of(sides$inner$var)[kept] - 1L) * w
    design[cbind(kept, cell)] <- 1
  }

  slots <- .fb_stan_kron_prior_slots(ir, i)
  prior <- sum(vapply(
    slots$parameter,
    function(p) {
      value <- theta[[sub("_[0-9]+$", "", p)]]
      if (identical(p, sprintf("sd_%d", i))) {
        .fb_stan_reference_sd_prior(ir, p, value)
      } else {
        .fb_stan_reference_prior(ir, p, value)
      }
    },
    numeric(1L)
  ))
  list(
    eta = drop(design %*% u),
    log_density = prior + sum(stats::dnorm(theta$z, log = TRUE))
  )
}


#' The manifest entry of the composition module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_kron_module <- function() {
  list(
    id = "kronecker",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    term_types = c("interaction_generic", "vm_gxe", "at_ar1_partial", "str"),
    selects = function(term) !is.null(.fb_stan_kron_sides(term)),
    requires = .fb_stan_kron_requires,
    factors = .fb_stan_kron_factors,
    lower = .fb_stan_kron_lower,
    stan_data = .fb_stan_kron_data,
    prior_slots = .fb_stan_kron_prior_slots,
    budget_share = .fb_stan_kron_budget_share,
    draw_names = .fb_stan_kron_draw_names,
    reference_layout = .fb_stan_kron_reference_layout,
    reference_density = .fb_stan_kron_reference_density
  )
}


#' Whether a composed term reads a known matrix
#'
#' @param term One random term of the IR.
#' @return `TRUE` when the composer lowers the term and its inner structure
#'   is vm().
#' @noRd
#' @keywords internal
.fb_stan_kron_reads_known <- function(term) {
  identical(.fb_stan_kron_sides(term)$inner$type, "vm")
}
