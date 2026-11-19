# stan_compose.R, the composer of a random term's effects on the native Stan
# route.
#
# A term outer(f):inner(g) has effects U, a w x J matrix, written as
# U = L_outer Z L_inner' with Z standard normal, so that
# vec(U) ~ N(0, G_inner (x) G_outer) with G = L L'. Each covariance module
# states its two Cholesky factors; the composer writes the one program line
# that forms vec(U) from the standardised effects. A term with one structure
# has an outer factor of size 1.
#
# A factor is a list with `form`, `size` and `expr`:
#
# - `"scalar"`: a standard deviation times the identity; `expr` is the SD.
#   As an outer factor its size is 1.
# - `"diagonal"`: one standard deviation per level; `expr` is their vector.
# - `"dense"`: a lower-triangular factor; `expr` is the matrix.
# - `"identity"`: no parameters; `expr` is `NULL`.
#
# `size` is the factor's dimension as a Stan expression. The composer writes
# the cheapest product the two forms allow; a scalar outer factor by an
# identity inner factor is `fb_id_effects()`, defined in `cov_id.stan`.

# The factor forms the composer reads.
.FB_STAN_FACTOR_FORMS <- c("scalar", "diagonal", "dense", "identity")


#' A factor of a random term's covariance
#'
#' @param form One of `"scalar"`, `"diagonal"`, `"dense"` and `"identity"`.
#' @param size The factor's dimension, as a Stan expression.
#' @param expr The factor's Stan expression; `NULL` for the identity.
#' @return A list with `form`, `size` and `expr`.
#' @noRd
#' @keywords internal
.fb_stan_factor <- function(form, size, expr = NULL) {
  form <- match.arg(form, .FB_STAN_FACTOR_FORMS)
  if (identical(form, "identity") && !is.null(expr)) {
    stop("An identity factor takes no expression.", call. = FALSE)
  }
  if (!identical(form, "identity") && is.null(expr)) {
    stop("A ", form, " factor needs an expression.", call. = FALSE)
  }
  list(form = form, size = size, expr = expr)
}


#' The program line that forms a term's effects
#'
#' @param i The position of the random term among the IR's random terms.
#' @param outer,inner The term's factors, from [.fb_stan_factor()].
#' @param z The name of the standardised effects, a vector of length
#'   `outer$size * inner$size` read column by column (outer level fastest).
#' @return One line of Stan, declaring `u_<i>` as vec(U).
#' @noRd
#' @keywords internal
.fb_stan_compose <- function(i, outer, inner, z = sprintf("z_%d", i)) {
  if (identical(outer$form, "scalar") && !identical(outer$size, "1")) {
    stop("A scalar outer factor has size 1.", call. = FALSE)
  }
  u <- sprintf("u_%d", i)
  w <- outer$size

  # A scalar outer factor: effects of length J --------------------------------
  if (identical(outer$form, "scalar")) {
    rhs <- switch(
      inner$form,
      identity = sprintf("fb_id_effects(%s, %s)", z, outer$expr),
      scalar = sprintf("(%s * %s) * %s", outer$expr, inner$expr, z),
      diagonal = sprintf("%s * (%s .* %s)", outer$expr, inner$expr, z),
      dense = sprintf("%s * (%s * %s)", outer$expr, inner$expr, z)
    )
    return(sprintf("  vector[%s] %s = %s;", inner$size, u, rhs))
  }

  # A matrix of effects, outer level by inner level ---------------------------
  m <- sprintf("to_matrix(%s, %s, %s)", z, w, inner$size)
  left <- switch(
    outer$form,
    identity = m,
    diagonal = sprintf("diag_pre_multiply(%s, %s)", outer$expr, m),
    dense = sprintf("%s * %s", outer$expr, m)
  )
  both <- switch(
    inner$form,
    identity = left,
    scalar = sprintf("%s * %s", inner$expr, left),
    diagonal = sprintf("diag_post_multiply(%s, %s)", left, inner$expr),
    dense = sprintf("%s * %s'", left, inner$expr)
  )
  sprintf(
    "  vector[%s * %s] %s = to_vector(%s);",
    w,
    inner$size,
    u,
    both
  )
}


#' The effects of a term in dense R, for the point-value gate
#'
#' Written from the Kronecker form vec(L_outer Z L_inner') =
#' (L_inner (x) L_outer) vec(Z), not from the composer's Stan text.
#'
#' @param outer,inner The factors as numeric matrices.
#' @param z The standardised effects, outer level fastest.
#' @return The vector vec(U).
#' @noRd
#' @keywords internal
.fb_stan_reference_effects <- function(outer, inner, z) {
  drop(kronecker(inner, outer) %*% z)
}
