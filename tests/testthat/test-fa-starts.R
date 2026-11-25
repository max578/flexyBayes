# What the data say about a fa(env, k):gen term before any fit: the
# genotype-by-environment cell moments, the scale of the default loading
# prior, and moment starting values for the loadings and specific SDs.

.fs_term <- function(k = 1L, levs = c("A", "B"), rr = FALSE, zero = NULL) {
  list(
    type = "fa_gxe",
    outer = "env",
    inner = "gen",
    k = k,
    rr = rr,
    zero = zero %||% character(0),
    outer_levels = levs
  )
}

# Environment A: genotype means 1, 3, 5 with within-cell variance 0.5 and two
# records per cell, so var(means) = 4 and the moment estimate is
# 4 - 0.25 = 3.75. Environment B: means 0, 0.2, 0.4 with variance 2, so the
# estimate is 0.04 - 1 < 0, genetically uninformative.
.fs_table <- function() {
  data.frame(
    env = rep(c("A", "B"), each = 6L),
    gen = rep(rep(c("g1", "g2", "g3"), each = 2L), 2L),
    y = c(0.5, 1.5, 2.5, 3.5, 4.5, 5.5, -1, 1, -0.8, 1.2, -0.6, 1.4)
  )
}

# A trial simulated from G = Lambda Lambda' + diag(psi^2), `n_rep` records
# per cell with residual SD `sd_e`.
.fs_trial <- function(n_gen, n_rep, sd_e, seed = 7L) {
  set.seed(seed)
  mat_l <- cbind(c(1.0, 0.8, 0.6, -0.4, 0.9), c(0.0, 0.5, -0.6, 0.7, 0.3))
  vec_psi <- c(0.3, 0.4, 0.3, 0.5, 0.35)
  p <- nrow(mat_l)
  mat_u <- matrix(stats::rnorm(n_gen * 2L), n_gen) %*%
    t(mat_l) +
    matrix(stats::rnorm(n_gen * p), n_gen) %*% diag(vec_psi)
  tab <- expand.grid(
    rep = seq_len(n_rep),
    gen = factor(sprintf("G%04d", seq_len(n_gen))),
    env = factor(paste0("E", seq_len(p)))
  )
  tab$y <- 3 +
    mat_u[cbind(as.integer(tab$gen), as.integer(tab$env))] +
    stats::rnorm(nrow(tab), 0, sd_e)
  list(
    tab = tab,
    G = mat_l %*% t(mat_l) + diag(vec_psi^2),
    term = .fs_term(k = 2L, levs = levels(tab$env))
  )
}

# --- cell moments and the loading prior scale ----------------------------- #

test_that(".fb_fa_cell_moments() gives the cell-mean SD and the moment estimate", {
  tab <- .fs_table()
  got <- .fb_fa_cell_moments(tab, "env", "gen", tab$y)
  expect_identical(got$level, c("A", "B"))
  expect_identical(got$n_inner, c(3L, 3L))
  expect_equal(got$cell_mean_sd, c(2, 0.2))
  expect_equal(got$moment_var, c(3.75, 0.04 - 1))
  expect_identical(got$uninformative, c(FALSE, TRUE))
})

test_that("the loading prior scale is the pooled SD of the cell means", {
  tab <- .fs_table()
  expect_equal(
    .fb_fa_loading_scale(tab, .fs_term(), tab$y),
    sqrt((2^2 + 0.2^2) / 2)
  )
  # One genotype per environment has no spread to take a scale from.
  one <- tab[tab$gen == "g1", ]
  expect_error(
    .fb_fa_loading_scale(one, .fs_term(), one$y),
    "SD of the cell means"
  )
})

# --- moment starting values ---------------------------------------------- #

test_that("the moment start is the leading principal axes of the cell-mean covariance", {
  # One record per cell, so the cell means are the data and carry no
  # sampling-variance correction. The oracle takes the principal axes from
  # the singular value decomposition of the centred cell means, a different
  # route from the eigenvectors of their covariance.
  set.seed(71L)
  mat_m <- matrix(stats::rnorm(30L * 3L), 30L) %*%
    matrix(c(1, 0.6, 0.4, -0.3, 0, 0.7, -0.5, 0.6, 0.2, 0.1, 0.3, 0.2), 3L, 4L)
  tab <- data.frame(
    gen = factor(rep(seq_len(30L), 4L)),
    env = factor(rep(c("A", "B", "C", "D"), each = 30L)),
    y = as.vector(mat_m)
  )
  term <- .fs_term(k = 2L, levs = c("A", "B", "C", "D"))
  ms <- .fb_fa_moment_start(term, tab, tab$y)

  sv <- svd(scale(mat_m, scale = FALSE) / sqrt(29))
  want <- sv$v[, 1:2] %*% diag(sv$d[1:2])
  want <- want %*% diag(ifelse(colSums(want) < 0, -1, 1))
  expect_equal(unname(ms$L), want)
  expect_identical(rownames(ms$L), c("A", "B", "C", "D"))
  vec_s <- apply(mat_m, 2L, stats::var)
  expect_equal(
    unname(ms$psi^2),
    pmax(vec_s - rowSums(want^2), 0.1 * vec_s)
  )
})

test_that("the moment start subtracts the sampling variance of a cell mean", {
  # Residual variance 4 over two records adds 2 to every cell mean's
  # variance against a genetic variance near 1. The start recovers G's
  # diagonal; read without the correction it would sit near 3.
  sim <- .fs_trial(n_gen = 2000L, n_rep = 2L, sd_e = 2)
  ms <- .fb_fa_moment_start(sim$term, sim$tab, sim$tab$y)
  g_start <- ms$L %*% t(ms$L) + diag(ms$psi^2)
  rel <- abs(diag(g_start) - diag(sim$G)) / diag(sim$G)
  expect_lt(mean(rel), 0.3)
  # Handed the cell means alone, one record per cell, there is no
  # within-cell variance to subtract, and the start misses by more.
  cell <- stats::aggregate(y ~ gen + env, data = sim$tab, FUN = mean)
  uncorrected <- .fb_fa_moment_start(sim$term, cell, cell$y)
  g_bad <- uncorrected$L %*% t(uncorrected$L) + diag(uncorrected$psi^2)
  expect_gt(mean(abs(diag(g_bad) - diag(sim$G)) / diag(sim$G)), 0.3)
})

test_that("the moment start has no specific SD for rr() or the levels in zero =", {
  sim <- .fs_trial(n_gen = 60L, n_rep = 2L, sd_e = 0.3)
  term_rr <- sim$term
  term_rr$rr <- TRUE
  expect_true(all(.fb_fa_moment_start(term_rr, sim$tab, sim$tab$y)$psi == 0))
  term_zero <- sim$term
  term_zero$zero <- c("E2", "E4")
  psi <- .fb_fa_moment_start(term_zero, sim$tab, sim$tab$y)$psi
  expect_identical(names(psi), paste0("E", 1:5))
  expect_true(all(psi[c("E2", "E4")] == 0))
  expect_true(all(psi[c("E1", "E3", "E5")] > 0))
})

test_that("the moment start is NULL when two levels share fewer than two genotypes", {
  tab <- data.frame(
    gen = factor(c("g1", "g2", "g3", "g4", "g5", "g6")),
    env = factor(rep(c("A", "B"), each = 3L)),
    y = c(1, 2, 3, 2, 4, 1)
  )
  expect_null(.fb_fa_moment_start(.fs_term(), tab, tab$y))
})
