# The point-value gate of the native Stan route on fa terms: the emitted
# program's log density against the dense reference (the fa module's
# reference_density(), R/stan_fa.R) at 20 random points on the
# unconstrained scale, within 1e-8 relative, for K1, rr() on K1, and K2 in
# forms A and B; and the same gate failing on a planted defect. The short
# tier runs K1 and K2 form B at k = 2 (each case compiles a program with its
# model methods, about 30 s); the long tier runs all four cases at k = 1
# to 4. test-stan-fa-kernels.R covers every form at k = 1 to 4 in the short
# tier, at the level of the kernel functions.

fapv_long <- function() {
  identical(Sys.getenv("FLEXYBAYES_RUN_LONG"), "true")
}

# Eight environments and ten genotypes, two replicates; `complete = FALSE`
# drops about a fifth of the rows, so form A no longer applies.
fapv_data <- function(complete, seed) {
  withr::with_seed(seed, {
    d <- expand.grid(
      rep = 1:2,
      g = factor(sprintf("g%02d", 1:10)),
      e = factor(sprintf("e%d", 1:8))
    )
    if (!complete) {
      d <- d[stats::runif(nrow(d)) > 0.2, ]
    }
    d <- d[sample.int(nrow(d)), ]
    d$y <- stats::rnorm(nrow(d), 3, 1) + stats::rnorm(8)[as.integer(d$e)]
    M <- matrix(stats::rnorm(100), 10, 10)
    K <- crossprod(M) / 10 + diag(0.2, 10)
    dimnames(K) <- list(levels(d$g), levels(d$g))
  })
  list(d = d, K = K)
}

fapv_ir <- function(dat, k, kernel, rr = FALSE) {
  fa <- if (rr) "rr" else "fa"
  random <- if (identical(kernel, "K2")) {
    stats::as.formula(sprintf("~ %s(e, %d):vm(g, K)", fa, k))
  } else {
    stats::as.formula(sprintf("~ %s(e, %d):g", fa, k))
  }
  ir <- fb_from_asreml(fixed = y ~ e, random = random, data = dat$d)
  ir$priors$fixed_sd <- 7.5
  ir$priors$vc_sd <- 0.6
  .fb_stan_fa_fill(ir, dat$d, list(K = dat$K))
}

fapv_gate <- function(program, ir, d, n = 20L) {
  model <- .fb_stan_compile(program, model_methods = TRUE)
  fit <- .fb_stan_sample(
    model,
    .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir)),
    seed = 5L,
    chains = 1L,
    iter_warmup = 20L,
    iter_sampling = 20L
  )
  ref <- list(
    X = fb_fixed_design(.fb_to_fixed_only_formula(ir), d)$X,
    frame = d
  )
  size <- sum(unlist(lapply(.fb_stan_reference_parts(ir, ref), function(p) {
    vapply(p$layout, `[[`, integer(1), "size")
  })))
  points <- .fb_with_seed(20261119L, {
    matrix(stats::rnorm(n * size), nrow = n)
  })
  native <- .fb_stan_log_density(fit, points, jacobian = TRUE)
  reference <- .lookup_backend("stan")$point_value(ir, points, d)
  list(
    native = native,
    reference = reference,
    max_relative = max(abs(native - reference) / abs(reference))
  )
}


# Engine-free -----------------------------------------------------------------

test_that("an fa rank no validation has admitted is refused by name", {
  dat <- fapv_data(complete = TRUE, seed = 1L)
  ir <- fb_from_asreml(fixed = y ~ e, random = ~ fa(e, 2):g, data = dat$d)
  withr::local_options(flexyBayes.fa_validation = FALSE)
  expect_error(
    .fb_emit_stan(.fb_stan_fa_fill(ir, dat$d)),
    class = "flexybayes_refusal_fa_rank_not_validated"
  )
})

test_that("two fa terms are refused by name", {
  withr::local_options(flexyBayes.fa_validation = TRUE)
  dat <- fapv_data(complete = TRUE, seed = 1L)
  dat$d$h <- dat$d$g
  ir <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ fa(e, 1):g + fa(e, 1):h,
    data = dat$d
  )
  err <- expect_error(
    .fb_emit_stan(ir),
    class = "flexybayes_refusal_fa_kernel_cannot_carry"
  )
  expect_identical(err$feature, "multiple_terms")
})

test_that("the emitter picks the kernel and form the term and data call for", {
  withr::local_options(flexyBayes.fa_validation = TRUE)
  complete <- fapv_data(complete = TRUE, seed = 2L)
  partial <- fapv_data(complete = FALSE, seed = 2L)
  form <- function(ir) ir$random_terms[[1L]]$fa_form
  expect_identical(form(fapv_ir(complete, 2L, "K1")), "K1")
  expect_identical(form(fapv_ir(complete, 2L, "K2")), "A")
  expect_identical(form(fapv_ir(partial, 2L, "K2")), "B")
  program <- .fb_emit_stan(fapv_ir(partial, 2L, "K2"))
  expect_identical(
    attr(program, "modules"),
    c("gaussian", "fa_core", "fa_k2", "half_normal")
  )
  expect_true(any(grepl("fa_k2m_wb_lpdf(y | eta", program, fixed = TRUE)))
  expect_false(any(
    grepl("fb_gaussian_lpdf", program, fixed = TRUE) &
      grepl("target", program, fixed = TRUE)
  ))
})

test_that("rr() samples no specific SD and states no prior on one", {
  withr::local_options(flexyBayes.fa_validation = TRUE)
  ir <- fapv_ir(fapv_data(complete = TRUE, seed = 3L), 2L, "K1", rr = TRUE)
  slots <- .fb_stan_ir_prior_slots(ir)
  expect_identical(slots$parameter[slots$section == "random"], "lambda_1")
  expect_false(any(grepl("psi_1 |", .fb_emit_stan(ir), fixed = TRUE)))
})

test_that("a relationship matrix missing from known_matrices is refused", {
  withr::local_options(flexyBayes.fa_validation = TRUE)
  dat <- fapv_data(complete = TRUE, seed = 4L)
  ir <- fb_from_asreml(
    fixed = y ~ e,
    random = ~ fa(e, 2):vm(g, K),
    data = dat$d
  )
  err <- expect_error(
    .fb_stan_fa_fill(ir, dat$d, list()),
    class = "flexybayes_refusal_fa_kernel_cannot_carry"
  )
  expect_identical(err$feature, "relationship_matrix")
})


# The gate --------------------------------------------------------------------

test_that("the native fa log density matches the dense reference at 20 points", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.fa_validation = TRUE
  )
  cases <- list(
    list(kernel = "K1", rr = FALSE, complete = FALSE),
    list(kernel = "K1", rr = TRUE, complete = FALSE),
    list(kernel = "K2", rr = FALSE, complete = TRUE),
    list(kernel = "K2", rr = FALSE, complete = FALSE)
  )
  if (!fapv_long()) {
    cases <- cases[c(1L, 4L)]
  }
  for (k in if (fapv_long()) 1:4 else 2L) {
    for (case in cases) {
      dat <- fapv_data(case$complete, seed = 20261118L + k)
      ir <- fapv_ir(dat, k, case$kernel, case$rr)
      gate <- fapv_gate(.fb_emit_stan(ir), ir, dat$d)
      expect_length(gate$native, 20L)
      expect_true(all(is.finite(gate$reference)))
      expect_lt(gate$max_relative, 1e-8)
    }
  }
})

test_that("the gate fails on a planted defect: G built with psi for psi^2", {
  skip_on_cran()
  skip_if_no_native_stan()
  withr::local_options(
    flexyBayes.stan_cache_dir = withr::local_tempdir(),
    flexyBayes.fa_validation = TRUE
  )
  dat <- fapv_data(complete = FALSE, seed = 20261120L)
  ir <- fapv_ir(dat, 2L, "K1")
  program <- .fb_emit_stan(ir)
  planted <- sub(
    "return add_diag(tcrossprod(Lambda), square(psi));",
    "return add_diag(tcrossprod(Lambda), psi);",
    program,
    fixed = TRUE
  )
  expect_false(identical(planted, as.vector(program)))
  gate <- fapv_gate(planted, ir, dat$d)
  expect_gt(gate$max_relative, 1e-8)
})
