# The reporting rotation of loadings sampled with no constraint.
#
# The posterior of unconstrained loadings is unchanged when the factors are
# rotated or reflected, so draws sit in different orientations. Aligned to
# one target, the principal axes of the posterior mean of Lambda Lambda',
# their loadings can be summarised. G is unchanged by the alignment, and
# ASReml's raw loadings, zero above the diagonal, follow from each draw.

# A random orthogonal k x k matrix, reflections included.
.fr_orthogonal <- function(k) {
  q <- qr.Q(qr(matrix(stats::rnorm(k * k), k)))
  q %*% diag(sample(c(-1, 1), k, replace = TRUE), k)
}

# Draws of loadings that are the truth `mat_t` turned by a random orthogonal
# matrix, plus noise of SD `noise`: draws x levels x factors.
.fr_draws <- function(mat_t, n = 40L, noise = 0, seed = 5L) {
  set.seed(seed)
  p <- nrow(mat_t)
  k <- ncol(mat_t)
  arr_l <- array(
    NA_real_,
    c(n, p, k),
    list(NULL, paste0("E", seq_len(p)), paste0("fa", seq_len(k)))
  )
  for (i1 in seq_len(n)) {
    mat_e <- matrix(stats::rnorm(p * k, 0, noise), p, k)
    arr_l[i1, , ] <- (mat_t + mat_e) %*% .fr_orthogonal(k)
  }
  arr_l
}

# Loadings on the principal axes: orthogonal columns, the first the longest,
# each summing to a positive number.
.fr_truth <- function(p = 6L, k = 2L, seed = 3L, norms = NULL) {
  set.seed(seed)
  q <- qr.Q(qr(matrix(stats::rnorm(p * k), p, k)))
  norms <- norms %||% seq(1.6, 0.8, length.out = k)
  mat_t <- q %*% diag(norms, k)
  mat_t %*% diag(ifelse(colSums(mat_t) < 0, -1, 1), k)
}

# TRUE when `fun` is a reporting rotation of `arr_l`: every draw turned by an
# orthogonal matrix (so G is unchanged) and every aligned draw within `tol`
# of the target. A planted defect in `fun` must turn it FALSE.
.fr_rotation_ok <- function(fun, arr_l, tol) {
  rot <- fun(arr_l)
  s1 <- dim(arr_l)[[1L]]
  p <- dim(arr_l)[[2L]]
  k <- dim(arr_l)[[3L]]
  psi <- matrix(0.3, s1, p)
  same_g <- isTRUE(all.equal(
    unname(.fb_fa_g(rot$L, psi)),
    unname(.fb_fa_g(arr_l, psi))
  ))
  orthogonal <- all(vapply(
    seq_len(s1),
    function(i1) {
      mat_r <- matrix(rot$R[i1, , ], k, k)
      isTRUE(all.equal(crossprod(mat_r), diag(k)))
    },
    logical(1L)
  ))
  gap <- vapply(
    seq_len(s1),
    function(i1) max(abs(matrix(rot$L[i1, , ], p, k) - rot$target)),
    numeric(1L)
  )
  same_g && orthogonal && max(gap) < tol
}

# --- the alignment ------------------------------------------------------ #

test_that("draws that are rotations of one truth all align onto it", {
  for (k in 1:3) {
    mat_t <- .fr_truth(k = k, seed = 20L + k)
    arr_l <- .fr_draws(mat_t, seed = 30L + k)
    rot <- .fb_fa_rotate(arr_l)
    expect_equal(unname(rot$target), mat_t, label = paste("k =", k))
    expect_true(.fr_rotation_ok(.fb_fa_rotate, arr_l, tol = 1e-8))
    # Each draw is its loadings times its own orthogonal matrix.
    i1 <- 7L
    expect_equal(
      matrix(rot$L[i1, , ], ncol = k),
      matrix(arr_l[i1, , ], ncol = k) %*% matrix(rot$R[i1, , ], k, k)
    )
  }
})

test_that("for k = 1 the alignment is a sign flip toward the target", {
  mat_t <- .fr_truth(k = 1L)
  arr_l <- .fr_draws(mat_t, noise = 0.05)
  rot <- .fb_fa_rotate(arr_l)
  expect_true(all(abs(rot$R) == 1))
  expect_true(all(rot$L[, , 1L] %*% rot$target > 0))
  # Without the flip, half the draws point the other way.
  no_flip <- function(arr_l) {
    out <- .fb_fa_rotate(arr_l)
    out$L <- arr_l
    out$R[] <- 1
    out
  }
  expect_false(.fr_rotation_ok(no_flip, arr_l, tol = 0.5))
})

test_that("the alignment holds two near-equal factors apart, draw by draw", {
  # Two factors whose loadings have squared lengths 1.00 and 0.96 swap
  # order under noise, so draws turned each onto its own principal axes
  # trade columns.
  # The Procrustes alignment turns every draw onto one common target.
  mat_t <- .fr_truth(p = 6L, k = 2L, norms = c(1, 0.98), seed = 8L)
  arr_l <- .fr_draws(mat_t, n = 60L, noise = 0.03, seed = 9L)
  expect_true(.fr_rotation_ok(.fb_fa_rotate, arr_l, tol = 0.25))
})

test_that("the rotation check catches a wrong rotation", {
  mat_t <- .fr_truth(p = 6L, k = 2L, norms = c(1, 0.98), seed = 8L)
  arr_l <- .fr_draws(mat_t, n = 60L, noise = 0.03, seed = 9L)
  # The transpose of each draw's rotation.
  transposed <- function(arr_l) {
    out <- .fb_fa_rotate(arr_l)
    for (i1 in seq_len(dim(arr_l)[[1L]])) {
      out$R[i1, , ] <- t(out$R[i1, , ])
      out$L[i1, , ] <- arr_l[i1, , ] %*% out$R[i1, , ]
    }
    out
  }
  # Each draw turned onto its own principal axes, the rotation applied
  # before the loadings were sampled free.
  own_axes <- function(arr_l) {
    out <- .fb_fa_rotate(arr_l)
    for (i1 in seq_len(dim(arr_l)[[1L]])) {
      sv <- svd(arr_l[i1, , ])
      v <- sv$v %*% diag(ifelse(colSums(arr_l[i1, , ] %*% sv$v) < 0, -1, 1))
      out$R[i1, , ] <- v
      out$L[i1, , ] <- arr_l[i1, , ] %*% v
    }
    out
  }
  # A least-squares map onto the target, which is not orthogonal.
  least_squares <- function(arr_l) {
    out <- .fb_fa_rotate(arr_l)
    for (i1 in seq_len(dim(arr_l)[[1L]])) {
      mat_m <- qr.solve(arr_l[i1, , ], out$target)
      out$R[i1, , ] <- mat_m
      out$L[i1, , ] <- arr_l[i1, , ] %*% mat_m
    }
    out
  }
  expect_false(.fr_rotation_ok(transposed, arr_l, tol = 0.25))
  expect_false(.fr_rotation_ok(own_axes, arr_l, tol = 0.25))
  expect_false(.fr_rotation_ok(least_squares, arr_l, tol = 0.25))
})

test_that("G from the aligned draws equals G from the raw draws", {
  mat_t <- .fr_truth(p = 7L, k = 3L, seed = 12L)
  arr_l <- .fr_draws(mat_t, n = 25L, noise = 0.2, seed = 13L)
  set.seed(14L)
  psi <- matrix(stats::runif(25L * 7L, 0.1, 0.5), 25L, 7L)
  rot <- .fb_fa_rotate(arr_l)
  expect_equal(.fb_fa_g(rot$L, psi), .fb_fa_g(arr_l, psi))
  expect_equal(.fb_fa_g(rot$plt, psi), .fb_fa_g(arr_l, psi))
})

test_that("the target is ASReml's principal-axes rotation of its own loadings", {
  # One draw holding ASReml 4.2's raw loadings. The principal axes are found
  # here from the singular value decomposition of the loadings, a different
  # route from the eigenvectors of Lambda Lambda' the rotation uses.
  for (nm in c("20_fa_besag_met", "22_fa_dasilva_maize")) {
    mat_a <- unname(.fa_asreml_record(nm)$fits$fa2$loadings)
    sv <- svd(mat_a)
    want <- mat_a %*% sv$v
    want <- want %*% diag(ifelse(colSums(want) < 0, -1, 1))
    rot <- .fb_fa_rotate(array(mat_a, c(1L, dim(mat_a))))
    expect_equal(unname(rot$target), want, label = nm)
    expect_equal(unname(rot$L[1L, , ]), want, label = nm)
    # The rotated factors are uncorrelated, the first explaining the most.
    mat_c <- crossprod(want)
    expect_lt(abs(mat_c[1L, 2L]), 1e-10)
    expect_gt(mat_c[1L, 1L], mat_c[2L, 2L])
  }
})

# --- ASReml's zero-upper-triangle form ----------------------------------- #

test_that(".fb_fa_plt() recovers ASReml's raw loadings from any rotation of them", {
  # ASReml 4.2 reports its loadings with zero above the diagonal and leaves
  # each column's sign to its optimiser (dasilva.maize's own-level loading
  # of factor 2 is negative), so they are compared up to that sign.
  set.seed(41L)
  for (nm in c("20_fa_besag_met", "22_fa_dasilva_maize")) {
    mat_a <- unname(.fa_asreml_record(nm)$fits$fa2$loadings)
    arr_l <- array(NA_real_, c(5L, dim(mat_a)))
    for (i1 in seq_len(5L)) {
      arr_l[i1, , ] <- mat_a %*% .fr_orthogonal(2L)
    }
    plt <- .fb_fa_plt(arr_l)
    want <- mat_a %*% diag(sign(diag(mat_a)))
    for (i1 in seq_len(5L)) {
      expect_equal(plt[i1, , ], want, label = paste(nm, i1))
    }
  }
})

test_that("the zero-upper-triangle form has zeros above the diagonal and the same G", {
  mat_t <- .fr_truth(p = 6L, k = 3L, seed = 50L)
  arr_l <- .fr_draws(mat_t, n = 10L, noise = 0.3, seed = 51L)
  plt <- .fb_fa_plt(arr_l)
  psi <- matrix(0.2, 10L, 6L)
  expect_equal(.fb_fa_g(plt, psi), .fb_fa_g(arr_l, psi))
  zero <- upper.tri(matrix(0, 6L, 3L))
  for (i1 in seq_len(10L)) {
    expect_true(all(plt[i1, , ][zero] == 0))
    expect_true(all(diag(plt[i1, 1:3, ]) > 0))
  }
  # The leading block taken from the last levels breaks the zero pattern on
  # the first ones, which the check above reads.
  last_rows <- .fb_fa_plt(arr_l[, 6:1, , drop = FALSE])[, 6:1, , drop = FALSE]
  expect_false(all(last_rows[1L, , ][zero] == 0))
})

test_that("the zero-upper-triangle draws in a rotation point the way the target's do", {
  # The second level's loadings parallel to the first's, so factor 2's
  # own-level loading in the zero-upper-triangle form is near zero and its
  # sign alone would flip the whole column between draws.
  mat_t <- .fr_truth(p = 6L, k = 2L, seed = 60L)
  mat_t[2L, ] <- 0.8 * mat_t[1L, ]
  arr_l <- .fr_draws(mat_t, n = 40L, noise = 0.05, seed = 61L)
  rot <- .fb_fa_rotate(arr_l)
  ref <- .fb_fa_plt(array(rot$target, c(1L, dim(rot$target))))[1L, , ]
  for (i1 in seq_len(40L)) {
    expect_true(all(colSums(rot$plt[i1, , ] * ref) > 0))
  }
  # Signed by the own-level loading alone, some columns point the other way.
  own_sign <- .fb_fa_plt(arr_l)
  flipped <- vapply(
    seq_len(40L),
    function(i1) any(colSums(own_sign[i1, , ] * ref) < 0),
    logical(1L)
  )
  expect_true(any(flipped))
})

test_that("the rotation refuses what is not an array of draws", {
  arr_l <- .fr_draws(.fr_truth(), n = 3L)
  expect_error(.fb_fa_rotate(arr_l[1L, , ]), "array")
  expect_error(.fb_fa_plt(arr_l[1L, , ]), "array")
  arr_l[2L, 3L, 1L] <- NA
  expect_error(.fb_fa_rotate(arr_l), "not finite")
})
