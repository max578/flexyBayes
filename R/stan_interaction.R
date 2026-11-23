# stan_interaction.R, the interaction module of the native Stan route.
#
# A plain interaction random term A:B, also written id(A):id(B), parses to
# IR type `nested`. It is id() on the interaction factor: one effect for
# each combination of the levels of A and B that occurs in the data, the
# effects independent with one standard deviation. The combinations are the
# levels of interaction(A, B, drop = TRUE) with A slowest, the index the
# INLA route builds for the term, and each is labelled
# <level of A>:<level of B>. The module lowers the term with the id
# module's program lines and the functions of cov_id.stan.
#
# A term of three factors or more (IR type `combo`) is not taken by this
# module and is refused by name.

#' The group name of an interaction term
#'
#' @param term A `nested` term.
#' @return The factors joined by `:`, as the term is written.
#' @noRd
#' @keywords internal
.fb_stan_interaction_group <- function(term) {
  paste(.fb_nested_vars(term), collapse = ":")
}


#' The interaction factor of a term over a data frame
#'
#' @param term A `nested` term.
#' @param frame A data frame holding the term's factors.
#' @return A factor with one level per combination of the factors' levels
#'   that occurs in `frame`, the first factor slowest, each labelled with
#'   the levels joined by `:`. A row with a missing value is `NA`.
#' @noRd
#' @keywords internal
.fb_stan_interaction_factor <- function(term, frame) {
  interaction(
    lapply(.fb_nested_vars(term), function(v) factor(frame[[v]])),
    drop = TRUE,
    lex.order = TRUE,
    sep = ":"
  )
}


#' Record the levels of each interaction term from the data
#'
#' Each `nested` term gains `stan_levels`, the levels of its interaction
#' factor. A factor of the term that is not in the data is refused by name.
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @return The IR, its interaction terms filled.
#' @noRd
#' @keywords internal
.fb_stan_interaction_fill <- function(ir, data) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (!identical(term$type, "nested")) {
      next
    }
    absent <- setdiff(.fb_nested_vars(term), names(data))
    if (length(absent) > 0L) {
      .fb_stan_not_lowered(paste0(
        "the random term ",
        .fb_stan_interaction_group(term),
        ", whose factor ",
        absent[[1L]],
        " is not in the data"
      ))
    }
    term$stan_levels <- levels(.fb_stan_interaction_factor(term, data))
    ir$random_terms[[i]] <- term
  }
  ir
}


#' The level of the interaction factor each row is in
#'
#' @param term A `nested` term, its levels recorded.
#' @param frame The analysis data.
#' @return An integer vector, one position in `term$stan_levels` per row,
#'   `NA` for a row with a missing value or a combination not recorded.
#' @noRd
#' @keywords internal
.fb_stan_interaction_index <- function(term, frame) {
  match(
    as.character(.fb_stan_interaction_factor(term, frame)),
    term$stan_levels
  )
}


#' The program data of interaction term i
#'
#' @param ir An `fb_terms` object, its interaction terms filled.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list: `J_i`, the number of levels of the interaction
#'   factor, and `idx_i`, each row's level. Refuses by name a row with a
#'   missing value of one of the term's factors.
#' @noRd
#' @keywords internal
.fb_stan_interaction_data <- function(ir, i, data) {
  term <- ir$random_terms[[i]]
  idx <- .fb_stan_interaction_index(term, data)
  if (anyNA(idx)) {
    .fb_stan_not_lowered(paste0(
      "a value of ",
      paste(.fb_nested_vars(term), collapse = " or "),
      " that is missing or outside the recorded levels of ",
      .fb_stan_interaction_group(term)
    ))
  }
  stats::setNames(
    list(length(term$stan_levels), idx),
    paste0(c("J_", "idx_"), i)
  )
}


#' The canonical names of interaction term i's draws
#'
#' The standard deviation takes the name the INLA and brms routes give it,
#' `sd_<A>:<B>`, which is also ASReml's component `A:B` in flexyBayes's
#' spelling. The effects are `r_<A>:<B>[<level of A>:<level of B>]`, one
#' per level of the interaction factor in its recorded order.
#'
#' @param ir An `fb_terms` object, its interaction terms filled.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects`.
#' @noRd
#' @keywords internal
.fb_stan_interaction_draw_names <- function(ir, i) {
  term <- ir$random_terms[[i]]
  group <- .fb_stan_interaction_group(term)
  levels <- term$stan_levels
  list(
    parameters = stats::setNames(paste0("sd_", group), sprintf("sd_%d", i)),
    effects = stats::setNames(
      sprintf("r_%s[%s]", group, levels),
      sprintf("u_%d[%d]", i, seq_along(levels))
    )
  )
}


#' The cells of an interaction term, for the dense reference
#'
#' Written from the model, not from the module's interaction factor: each
#' row's codes are the positions of its levels among the levels of each
#' factor, and the cells are the distinct rows of codes, ordered by the
#' first factor, then the second.
#'
#' @param term A `nested` term.
#' @param frame The reference data frame.
#' @return A list: `codes`, a matrix with one row per data row and one
#'   column per factor, and `cells`, the distinct rows of `codes` in order.
#' @noRd
#' @keywords internal
.fb_stan_interaction_reference_cells <- function(term, frame) {
  codes <- do.call(
    cbind,
    lapply(.fb_nested_vars(term), function(v) as.integer(factor(frame[[v]])))
  )
  cells <- unique(codes)
  cells <- cells[do.call(order, as.data.frame(cells)), , drop = FALSE]
  list(codes = codes, cells = cells)
}


#' The parameters of interaction term i, for the dense reference
#'
#' @noRd
#' @keywords internal
.fb_stan_interaction_reference_layout <- function(ir, i, data) {
  cells <- .fb_stan_interaction_reference_cells(
    ir$random_terms[[i]],
    data$frame
  )$cells
  c(
    if (!.fb_stan_budget_sets(ir, sprintf("sd_%d", i))) {
      list(sd = list(size = 1L, lower = 0))
    },
    list(z = list(size = nrow(cells), lower = -Inf))
  )
}


#' The dense contribution of interaction term i
#'
#' The effects are the Kronecker product of a 1 x 1 factor (the SD) and the
#' identity on the cells, and reach the observations through a dense
#' indicator design: a row receives the effect of the cell whose codes are
#' its own.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param theta The term's constrained parameters (`sd`, `z`).
#' @param data The reference data: `y`, `X` and `frame`.
#' @return A list: `eta` and `log_density`.
#' @noRd
#' @keywords internal
.fb_stan_interaction_reference_density <- function(ir, i, theta, data) {
  rc <- .fb_stan_interaction_reference_cells(ir$random_terms[[i]], data$frame)
  k <- ncol(rc$codes)
  Z <- vapply(
    seq_len(nrow(rc$cells)),
    function(j) as.numeric(colSums(t(rc$codes) == rc$cells[j, ]) == k),
    numeric(nrow(rc$codes))
  )
  u <- .fb_stan_reference_effects(
    matrix(theta$sd),
    diag(nrow(rc$cells)),
    theta$z
  )
  list(
    eta = drop(Z %*% u),
    log_density = .fb_stan_reference_sd_prior(
      ir,
      sprintf("sd_%d", i),
      theta$sd
    ) +
      sum(stats::dnorm(theta$z, log = TRUE))
  )
}


#' The manifest entry of the interaction module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_interaction_module <- function() {
  list(
    id = "id_interaction",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    term_types = "nested",
    requires = "id",
    slot_key = .fb_stan_interaction_group,
    draw_names = .fb_stan_interaction_draw_names,
    factors = .fb_stan_id_factors,
    lower = .fb_stan_id_lower,
    budget_share = .fb_stan_id_budget_share,
    stan_data = .fb_stan_interaction_data,
    reference_layout = .fb_stan_interaction_reference_layout,
    reference_density = .fb_stan_interaction_reference_density
  )
}
