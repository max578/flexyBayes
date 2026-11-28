# The r2d2m2() scaling constants C against an independent oracle (E1 step
# 6, plan section 3): lme4 builds Z, the oracle builds G, and C is the mean
# of diag(Z G Z') with one unit variance switched on (sbc_scale_oracle() in
# helper-sbc.R, the 5e F2 pattern). Each sharing module's
# reference_scale() must match it. us(f):vm(g, K) is covered by the 5e F2
# test in test-prior-block-emit.R and is not repeated here. Engine-free.

.so_data <- function() {
  set.seed(20261127L)
  data.frame(
    y = stats::rnorm(48),
    x1 = stats::rnorm(48),
    x2 = stats::rnorm(48, sd = 3),
    f = factor(rep(1:4, c(6, 10, 14, 18))),
    g = factor(rep(paste0("u", 1:8), c(2, 3, 4, 5, 6, 8, 9, 11)))
  )
}

# A relationship matrix on the levels of g with an uneven diagonal.
.so_K <- function() {
  set.seed(5L)
  A <- matrix(stats::rnorm(64), 8)
  K <- crossprod(A) / 8 + diag(0.3, 8)
  s <- sqrt(seq(0.5, 3, length.out = 8) / diag(K))
  K <- K * outer(s, s)
  dimnames(K) <- list(paste0("u", 1:8), paste0("u", 1:8))
  K
}

.so_ir <- function(random) {
  d <- .so_data()
  ir <- fb_from_asreml(fixed = y ~ x1 + x2, random = random, data = d)
  ir$priors <- fb_prior(sigma ~ half_normal(2), b(c("x1", "x2")) ~ r2d2m2())
  ir <- .fb_stan_fa_fill(.fb_stan_cov_fill(ir, d), d)
  if (grepl("vm(", paste(deparse(random), collapse = ""), fixed = TRUE)) {
    ir <- .fb_stan_vm_fill(ir, list(K = .so_K()))
  }
  ir
}

.so_cases <- list(
  list(random = ~g, id = "id"),
  list(random = ~ diag(f):g, id = "diag"),
  list(random = ~ vm(g, K), id = "vm"),
  list(random = ~ us(f):g, id = "us")
)

test_that("each module's scaling constant is the rows' mean variance from lme4's Z", {
  skip_if_not_installed("lme4")
  d <- .so_data()
  for (case in .so_cases) {
    ir <- .so_ir(case$random)
    expect_identical(.fb_stan_term_module_ids(ir), case$id)
    module <- .fb_stan_budget_shares(ir)[[1L]]$reference_scale(d)
    oracle <- sbc_scale_oracle(ir, 1L, d, K = .so_K())
    expect_equal(module, oracle, tolerance = 1e-12, label = case$id)
  }
  # The oracle is not trivially 1 or n_e / N everywhere on this design.
  vm <- sbc_scale_oracle(.so_ir(~ vm(g, K)), 1L, d, K = .so_K())
  expect_false(isTRUE(all.equal(vm, 1)))
  expect_false(isTRUE(all.equal(vm, mean(diag(.so_K())))))
  expect_equal(
    sbc_scale_oracle(.so_ir(~ diag(f):g), 1L, d, K = NULL),
    c(6, 10, 14, 18) / 48,
    tolerance = 1e-12
  )
})

test_that("a planted scale that counts rows without dividing by N fails the oracle", {
  skip_if_not_installed("lme4")
  d <- .so_data()
  for (case in .so_cases[c(2L, 4L)]) {
    ir <- .so_ir(case$random)
    module <- .fb_stan_budget_shares(ir)[[1L]]$reference_scale(d)
    stub <- module * nrow(d)
    oracle <- sbc_scale_oracle(ir, 1L, d, K = NULL)
    expect_false(
      isTRUE(all.equal(stub, oracle, tolerance = 1e-12)),
      label = case$id
    )
  }
})
