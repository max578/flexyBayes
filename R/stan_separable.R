# stan_separable.R, the native Stan module of the separable AR1 x AR1
# residual with no nugget: ar1(r):ar1(c) written as the residual of a
# Gaussian model, and dsum(~ ar1(r):ar1(c) | s), one such field per level of
# s.
#
# The residual of every plot of a section is e = y - eta, and the residuals
# of a section's complete grid of n1 x n2 plots have covariance
# V = D (A1 (x) A2) D, with A_n(rho) the AR1 correlation among n positions
# and D = diag(d1) (x) diag(d2) diagonal. The plain spelling has one SD per
# section: d1 = sd, d2 = 1.
#
# ar1v() and ar1h() on one factor of the unsectioned field read as ASReml
# fits them: ASReml fixes the residual scale R at 1 (bound F in the
# varcomp table) and the factor's variance carries the scale. ar1v() has
# one variance, so it is the plain field with the same likelihood; ar1h()
# has one variance per level of its factor, D = diag(sd) on that factor.
#
# The module owns the likelihood (`marginal = TRUE`), and its density is
# exact on the complete grid. A plot of the grid with no observation is a
# parameter, its residual, with no prior beyond the likelihood, so the grid
# is complete and the density is the closed form in
# inst/stan/functions/cov_ar1_separable.stan. Sampling the missing plots
# with the rest gives the observed data's marginal density. The grid of a
# section is the levels of r and of c present in the section, in each
# factor's level order, as on INLA (R/emit_inla.R), and the second factor
# runs fastest within the first. A plot observed twice is refused: the
# field has one value per plot and no nugget to tell two observations
# apart.
#
# The family module declares no residual SD under this residual: the field
# is the whole residual, as ASReml's nugget-free residual is.

#' Whether a term is a separable AR1 x AR1 residual field
#'
#' The sectioned form takes the plain ar1() spelling only: one SD per
#' section.
#'
#' @param term One IR term.
#' @return `TRUE` or `FALSE`.
#' @noRd
#' @keywords internal
.fb_stan_sep_selects <- function(term) {
  (term$type %||% "") %in%
    c("ar1_spatial", "ar1_spatial_at") &&
    isTRUE(term$residual) &&
    isTRUE(term$col_ar1) &&
    is.null(term$at_var) &&
    is.null(term$level) &&
    !(identical(term$type, "ar1_spatial_at") && .fb_term_native_only(term))
}


#' Whether a model's residual is the nugget-free field
#'
#' @param ir An `fb_terms` object.
#' @return `TRUE` when the model's one residual is the `units` term R/fb.R
#'   leaves after moving a nugget-free field to the random side.
#' @noRd
#' @keywords internal
.fb_stan_nugget_free <- function(ir) {
  res <- ir$residual_terms
  length(res) == 1L &&
    identical(res[[1L]]$type, "units") &&
    isTRUE(res[[1L]]$nugget_free)
}


#' Record the sections and grids of each separable residual from the data
#'
#' Each such term gains `stan_sections`: one entry per section (one for the
#' plain spelling, one per level of s for dsum()), each a list of `by`, the
#' section's level of s or `NULL`, `first` and `second`, the levels of the
#' first and second factor in the section.
#'
#' @param ir An `fb_terms` object.
#' @param data The analysis data.
#' @return The IR, its separable residual filled.
#' @noRd
#' @keywords internal
.fb_stan_sep_fill <- function(ir, data) {
  for (i in seq_along(ir$random_terms)) {
    term <- ir$random_terms[[i]]
    if (!.fb_stan_sep_selects(term)) {
      next
    }
    first <- factor(data[[term$row_var]])
    second <- factor(data[[term$col_var]])
    term$stan_sections <- if (identical(term$type, "ar1_spatial")) {
      list(list(by = NULL, first = levels(first), second = levels(second)))
    } else {
      by <- as.character(data[[term$by_var]])
      lapply(levels(factor(data[[term$by_var]])), function(lev) {
        at <- !is.na(by) & by == lev
        list(
          by = lev,
          first = levels(droplevels(first[at])),
          second = levels(droplevels(second[at]))
        )
      })
    }
    ir$random_terms[[i]] <- term
  }
  ir
}


#' A separable residual with its sections recorded
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return The term. Stops when its sections were not recorded.
#' @noRd
#' @keywords internal
.fb_stan_sep_term <- function(ir, i) {
  term <- ir$random_terms[[i]]
  if (is.null(term$stan_sections)) {
    stop(
      "flexyBayes internal error: the grid of the residual field was not ",
      "read from the data before the program was written.",
      call. = FALSE
    )
  }
  term
}


#' The SD structure of a separable residual
#'
#' @param term A separable residual term.
#' @return `"section"`, one SD per section; `"first"` or `"second"`, one SD
#'   per level of that factor.
#' @noRd
#' @keywords internal
.fb_stan_sep_scale <- function(term) {
  if (identical(term$row_variance, "per_level")) {
    return("first")
  }
  if (identical(term$col_variance, "per_level")) {
    return("second")
  }
  "section"
}


#' The number of SDs of a separable residual
#'
#' @noRd
#' @keywords internal
.fb_stan_sep_n_sd <- function(term) {
  switch(
    .fb_stan_sep_scale(term),
    section = length(term$stan_sections),
    first = length(term$stan_sections[[1L]]$first),
    second = length(term$stan_sections[[1L]]$second)
  )
}


#' The program fragments of separable residual i
#'
#' @param ir An `fb_terms` object, its separable residual filled.
#' @param i The term's position among the random terms.
#' @return A list of fragments, as a module's `lower()` returns. The
#'   `likelihood` fragment replaces the family's.
#' @noRd
#' @keywords internal
.fb_stan_sep_lower <- function(ir, i) {
  term <- .fb_stan_sep_term(ir, i)
  s <- function(fmt) gsub("%d", i, fmt, fixed = TRUE)
  d <- switch(
    .fb_stan_sep_scale(term),
    section = "rep_vector(sd_%d[s], R1_%d[s]), rep_vector(1, R2_%d[s])",
    first = "sd_%d, rep_vector(1, R2_%d[s])",
    second = "rep_vector(1, R1_%d[s]), sd_%d"
  )
  list(
    data = s(c(
      "  int<lower=1> G_%d;",
      "  array[G_%d] int<lower=1> R1_%d;",
      "  array[G_%d] int<lower=1> R2_%d;",
      "  array[G_%d] int<lower=0> off_%d;",
      "  int<lower=1> T_%d;",
      "  array[N] int<lower=1, upper=T_%d> cell_%d;",
      "  int<lower=0> M_%d;",
      "  array[M_%d] int<lower=1, upper=T_%d> miss_cell_%d;",
      "  int<lower=1> S_%d;"
    )),
    parameters = s(c(
      "  vector<lower=0>[S_%d] sd_%d;",
      "  vector<lower=-1, upper=1>[G_%d] rho_%d;",
      "  vector<lower=-1, upper=1>[G_%d] rho2_%d;",
      "  vector[M_%d] miss_%d;"
    )),
    priors = c(
      .fb_stan_prior_line(ir, s("sd_%d")),
      .fb_stan_prior_line(ir, s("rho_%d")),
      .fb_stan_prior_line(ir, s("rho2_%d"))
    ),
    likelihood = s(c(
      "  {",
      "    vector[T_%d] e_%d;",
      "    e_%d[cell_%d] = y - eta;",
      "    e_%d[miss_cell_%d] = miss_%d;",
      "    for (s in 1:G_%d) {",
      paste0(
        "      target += fb_ar1_separable_lpdf(to_matrix(segment(e_%d, ",
        "off_%d[s] + 1, R1_%d[s] * R2_%d[s]), R2_%d[s], R1_%d[s]) | ",
        d,
        ", rho_%d[s], rho2_%d[s]);"
      ),
      "    }",
      "  }"
    ))
  )
}


#' The rows of each section of a separable residual
#'
#' @param term A filled separable residual term.
#' @param frame The analysis data.
#' @return A list of logical vectors, one per section.
#' @noRd
#' @keywords internal
.fb_stan_sep_rows <- function(term, frame) {
  if (identical(term$type, "ar1_spatial")) {
    return(list(rep(TRUE, nrow(frame))))
  }
  by <- as.character(frame[[term$by_var]])
  lapply(term$stan_sections, function(sec) !is.na(by) & by == sec$by)
}


#' The program data of separable residual i
#'
#' Each row's plot is at position off + (a - 1) n2 + b of the stacked
#' grids, with a its level of the first factor and b of the second in its
#' section, and off the plots of the sections before it. The plots with no
#' row are listed in increasing position.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param data The analysis data.
#' @return A named list, the names suffixed `_i`. Refuses by name a row
#'   with a missing factor value or in no section, and a plot observed
#'   twice.
#' @noRd
#' @keywords internal
.fb_stan_sep_data <- function(ir, i, data) {
  term <- .fb_stan_sep_term(.fb_stan_cov_fill(ir, data), i)
  secs <- term$stan_sections
  n1 <- vapply(secs, function(x) length(x$first), integer(1))
  n2 <- vapply(secs, function(x) length(x$second), integer(1))
  off <- c(0L, cumsum(n1 * n2))[seq_along(secs)]
  cell <- rep(NA_integer_, nrow(data))
  rows <- .fb_stan_sep_rows(term, data)
  for (k in seq_along(secs)) {
    at <- rows[[k]]
    a <- match(as.character(data[[term$row_var]][at]), secs[[k]]$first)
    b <- match(as.character(data[[term$col_var]][at]), secs[[k]]$second)
    cell[at] <- off[[k]] + (a - 1L) * n2[[k]] + b
  }
  spelled <- .fb_stan_sep_spelling(term)
  if (anyNA(cell)) {
    .fb_stan_not_lowered(paste0(
      "a row with a missing value of ",
      paste(c(term$row_var, term$col_var, term$by_var), collapse = ", "),
      " in the residual ",
      spelled
    ))
  }
  if (anyDuplicated(cell) > 0L) {
    .fb_stan_not_lowered(
      paste0(
        "two observations on one plot of the residual ",
        spelled,
        ", whose field has one value per plot and no nugget"
      ),
      instead = paste0(
        "Give each plot one row, or fit the field on the random side with ",
        "a units residual as the nugget."
      )
    )
  }
  total <- sum(n1 * n2)
  miss <- setdiff(seq_len(total), cell)
  out <- list(
    G = length(secs),
    R1 = as.array(n1),
    R2 = as.array(n2),
    off = as.array(as.integer(off)),
    T = as.integer(total),
    cell = as.integer(cell),
    M = length(miss),
    miss_cell = as.array(as.integer(miss)),
    S = .fb_stan_sep_n_sd(term)
  )
  stats::setNames(out, paste0(names(out), "_", i))
}


#' The residual as the user wrote it
#'
#' @param term A separable residual term.
#' @return A string.
#' @noRd
#' @keywords internal
.fb_stan_sep_spelling <- function(term) {
  # The field inside dsum() is spelled without the section factor, which
  # dsum() names after the bar.
  inner <- term
  inner$type <- "ar1_spatial"
  inner$at_var <- NULL
  field <- if (.fb_term_native_only(inner)) {
    .fb_native_only_spelling(inner)
  } else {
    paste0("ar1(", term$row_var, "):ar1(", term$col_var, ")")
  }
  if (identical(term$type, "ar1_spatial_at")) {
    return(paste0("dsum(~ ", field, " | ", term$by_var, ")"))
  }
  field
}


#' The prior slots of separable residual i
#'
#' The SDs' row has no distribution: the model's variance prior fills it,
#' keyed `spatial` as the default prior walker keys an AR1 field. The two
#' correlation rows carry the uniform prior on (-1, 1).
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @return Slot rows in the columns of [.fb_stan_ir_prior_slots()].
#' @noRd
#' @keywords internal
.fb_stan_sep_prior_slots <- function(ir, i) {
  data.frame(
    parameter = sprintf(c("sd_%d", "rho_%d", "rho2_%d"), i),
    section = "random",
    target_key = "spatial",
    structure = c("ar1_residual", rep("ar1_residual_correlation", 2L)),
    input_id = NA_character_,
    distribution = c(NA_character_, "fb_uniform", "fb_uniform"),
    location = c(NA_real_, -1, -1),
    scale = c(NA_real_, 1, 1),
    stringsAsFactors = FALSE
  )
}


#' The parameters of separable residual i, for the dense reference
#'
#' The number of missing plots is counted here from a dense indicator of
#' the rows on each section's plots, not from the program data.
#'
#' @noRd
#' @keywords internal
.fb_stan_sep_reference_layout <- function(ir, i, data) {
  term <- .fb_stan_sep_term(.fb_stan_cov_fill(ir, data$frame), i)
  grids <- .fb_stan_sep_reference_grids(term, data$frame)
  n_sections <- length(term$stan_sections)
  rho <- list(size = n_sections, lower = -1, upper = 1)
  list(
    sd = list(size = .fb_stan_sep_n_sd(term), lower = 0),
    rho = rho,
    rho2 = rho,
    miss = list(
      size = sum(vapply(grids, function(g) sum(colSums(g$Z) == 0), numeric(1))),
      lower = -Inf
    )
  )
}


#' Each section's plots and the dense indicator of its rows on them
#'
#' @param term A filled separable residual term.
#' @param frame The analysis data.
#' @return A list, one per section: `rows` (logical), `Z` (rows by plots,
#'   the plots with the first factor slowest), `n1` and `n2`.
#' @noRd
#' @keywords internal
.fb_stan_sep_reference_grids <- function(term, frame) {
  by <- if (is.null(term$by_var)) NULL else as.character(frame[[term$by_var]])
  lapply(term$stan_sections, function(sec) {
    rows <- if (is.null(sec$by)) {
      rep(TRUE, nrow(frame))
    } else {
      !is.na(by) & by == sec$by
    }
    n1 <- length(sec$first)
    n2 <- length(sec$second)
    plots <- paste(
      rep(sec$first, each = n2),
      rep(sec$second, times = n1),
      sep = "\r"
    )
    labels <- paste(
      as.character(frame[[term$row_var]][rows]),
      as.character(frame[[term$col_var]][rows]),
      sep = "\r"
    )
    list(rows = rows, Z = outer(labels, plots, "=="), n1 = n1, n2 = n2)
  })
}


#' The dense log density of the response under separable residual i
#'
#' Written from the model: each section's plot residuals are the observed
#' rows' y - eta placed on the grid by a dense indicator, and the missing
#' plots' values in increasing plot order; their covariance is
#' kronecker(D1 A1 D1, D2 A2 D2), with A_n(rho) = rho^|i - j| built as a
#' matrix, and the density is evaluated through chol(). The term's priors
#' are added.
#'
#' @param ir An `fb_terms` object.
#' @param i The term's position among the random terms.
#' @param theta The term's constrained parameters.
#' @param data The reference data: `y`, `X` and `frame`.
#' @param eta The linear predictor of every other term.
#' @param sigma Unused: the model has no residual SD beside the field.
#' @return The log density.
#' @noRd
#' @keywords internal
.fb_stan_sep_reference_density <- function(
  ir,
  i,
  theta,
  data,
  eta,
  sigma = NULL
) {
  term <- .fb_stan_sep_term(.fb_stan_cov_fill(ir, data$frame), i)
  grids <- .fb_stan_sep_reference_grids(term, data$frame)
  scale <- .fb_stan_sep_scale(term)
  r <- data$y - eta
  used <- 0L
  log_lik <- 0
  for (k in seq_along(grids)) {
    g <- grids[[k]]
    e <- drop(crossprod(g$Z, r[g$rows]))
    missing <- which(colSums(g$Z) == 0)
    e[missing] <- theta$miss[used + seq_along(missing)]
    used <- used + length(missing)
    d1 <- switch(
      scale,
      section = rep(theta$sd[[k]], g$n1),
      first = theta$sd,
      second = rep(1, g$n1)
    )
    d2 <- if (identical(scale, "second")) theta$sd else rep(1, g$n2)
    B1 <- diag(d1, g$n1) %*%
      .fb_stan_reference_ar1(theta$rho[[k]], g$n1) %*%
      diag(d1, g$n1)
    B2 <- diag(d2, g$n2) %*%
      .fb_stan_reference_ar1(theta$rho2[[k]], g$n2) %*%
      diag(d2, g$n2)
    R <- chol(kronecker(B1, B2))
    z <- backsolve(R, e, transpose = TRUE)
    log_lik <- log_lik -
      0.5 * (length(e) * log(2 * pi) + 2 * sum(log(diag(R))) + sum(z^2))
  }
  log_lik +
    .fb_stan_reference_prior(ir, sprintf("sd_%d", i), theta$sd) +
    .fb_stan_reference_prior(ir, sprintf("rho_%d", i), theta$rho) +
    .fb_stan_reference_prior(ir, sprintf("rho2_%d", i), theta$rho2)
}


#' The canonical names of separable residual i's draws
#'
#' The names the INLA route gives the same field: `sd_spatial` for its SD
#' and `rho_<factor>` for the correlation along each factor, each with the
#' suffix `__<s><level>` in a section of dsum(). ar1v() has the one
#' `sd_spatial`. ar1h() on factor f, beside factor g, has one SD per level
#' of f, `sd_<g>__<f><level>`, the name ASReml's `f:g!f_<level>` takes in
#' the other routes' convention. The missing plots' values have no
#' canonical name, and the field has no effects.
#'
#' @param ir An `fb_terms` object, its separable residual filled.
#' @param i The term's position among the random terms.
#' @return A list of named character vectors, canonical names keyed by the
#'   program's names: `parameters` and `effects` (empty).
#' @noRd
#' @keywords internal
.fb_stan_sep_draw_names <- function(ir, i) {
  term <- .fb_stan_sep_term(ir, i)
  rho <- .fb_ar1_rho_names(term)
  n_sections <- length(term$stan_sections)
  sfx <- if (identical(term$type, "ar1_spatial_at")) {
    paste0(
      "__",
      term$by_var,
      vapply(term$stan_sections, `[[`, character(1), "by")
    )
  } else {
    ""
  }
  k <- seq_len(n_sections)
  scale <- .fb_stan_sep_scale(term)
  if (!identical(scale, "section")) {
    sec <- term$stan_sections[[1L]]
    lev <- if (identical(scale, "first")) sec$first else sec$second
    vars <- if (identical(scale, "first")) {
      c(term$row_var, term$col_var)
    } else {
      c(term$col_var, term$row_var)
    }
    parameters <- c(
      stats::setNames(
        paste0("sd_", vars[[2L]], "__", vars[[1L]], lev),
        sprintf("sd_%d[%d]", i, seq_along(lev))
      ),
      stats::setNames(
        unname(rho[c("row", "col")]),
        sprintf(c("rho_%d[1]", "rho2_%d[1]"), i)
      )
    )
    return(list(
      parameters = parameters,
      effects = stats::setNames(character(0), character(0))
    ))
  }
  per_section <- rbind(
    sprintf("sd_%d[%d]", i, k),
    sprintf("rho_%d[%d]", i, k),
    sprintf("rho2_%d[%d]", i, k)
  )
  canonical <- rbind(
    paste0("sd_spatial", sfx),
    paste0(rho[["row"]], sfx),
    paste0(rho[["col"]], sfx)
  )
  list(
    parameters = stats::setNames(
      as.vector(canonical),
      as.vector(per_section)
    ),
    effects = stats::setNames(character(0), character(0))
  )
}


#' The manifest entry of the separable residual module
#'
#' @return A manifest entry (R/emit_stan.R).
#' @noRd
#' @keywords internal
.fb_stan_sep_module <- function() {
  list(
    id = "ar1_separable",
    kind = "covariance",
    version = "1",
    stan_floor = "2.40.0",
    file = "cov_ar1_separable.stan",
    term_types = c("ar1_spatial", "ar1_spatial_at"),
    parameterisations = c(
      "",
      "row_variance=single",
      "row_variance=per_level",
      "col_variance=single",
      "col_variance=per_level"
    ),
    selects = .fb_stan_sep_selects,
    marginal = TRUE,
    lower = .fb_stan_sep_lower,
    stan_data = .fb_stan_sep_data,
    prior_slots = .fb_stan_sep_prior_slots,
    draw_names = .fb_stan_sep_draw_names,
    reference_layout = .fb_stan_sep_reference_layout,
    reference_density = .fb_stan_sep_reference_density
  )
}
