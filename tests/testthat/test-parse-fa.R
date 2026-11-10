# The factor-analytic genotype-by-environment spellings and the one IR node
# they parse into, fa_gxe.
#
# ASReml writes the term as fa(env, k):gen or gen:fa(env, k), the reduced
# rank form as rr(env, k):gen, fixes chosen specific variances at zero, and
# crosses the factors with a relationship matrix as fa(env, k):vm(gen, K).
# Every spelling parses into fa_gxe, so a lowering reads one node, and every
# one is still refused at dispatch on both engines.

.pf_data <- function(n_env = 5L, n_gen = 6L) {
  set.seed(31L)
  d <- expand.grid(
    gen = factor(seq_len(n_gen)),
    env = factor(paste0("E", seq_len(n_env))),
    rep = seq_len(2L)
  )
  d$y <- stats::rnorm(nrow(d), 10, 2)
  d
}

.pf_term <- function(random, data = .pf_data()) {
  terms <- .parse_formula(random, data)
  expect_length(terms, 1L)
  terms[[1L]]
}

.pf_condition <- function(random, data = .pf_data()) {
  tryCatch(.parse_formula(random, data), error = function(e) e)
}

# --- one node for every spelling --------------------------------------- #

test_that("fa(env, k):gen and gen:fa(env, k) parse into one fa_gxe node", {
  left <- .pf_term(~ fa(env, 2):gen)
  right <- .pf_term(~ gen:fa(env, 2))
  expect_identical(left$type, "fa_gxe")
  expect_identical(left$outer, "env")
  expect_identical(left$inner, "gen")
  expect_identical(left$k, 2L)
  expect_false(left$rr)
  expect_identical(left$zero, character(0))
  expect_identical(left$inner_cov, "id")
  expect_identical(left$n_outer, 5L)
  expect_identical(left$outer_levels, paste0("E", 1:5))
  expect_identical(left$n_inner, 6L)
  # The written order is the only difference.
  expect_true(left$fa_left)
  expect_false(right$fa_left)
  right$fa_left <- TRUE
  expect_identical(right, left)
  # id(gen) and ide(gen) are the plain genotype factor.
  expect_identical(.pf_term(~ fa(env, 2):id(gen)), left)
  expect_identical(.pf_term(~ ide(gen):fa(env, 2))$outer, "env")
})

test_that("rr(env, k):gen is the fa_gxe node with no specific variances", {
  t_rr <- .pf_term(~ rr(env, 3):gen)
  expect_identical(t_rr$type, "fa_gxe")
  expect_true(t_rr$rr)
  expect_identical(t_rr$k, 3L)
  expect_true(.pf_term(~ gen:rr(env, 1))$rr)
  # The bare spelling keeps the bare node, marked as rr.
  bare <- .pf_term(~ rr(env, 1))
  expect_identical(bare$type, "fa")
  expect_true(bare$rr)
})

test_that("fa(env, k, zero = ) carries the levels whose specific variance is zero", {
  expect_identical(
    .pf_term(~ fa(env, 1, zero = c("E1", "E3")):gen)$zero,
    c("E1", "E3")
  )
  expect_identical(.pf_term(~ gen:fa(env, 1, zero = "E2"))$zero, "E2")
})

test_that("fa(env, k):vm(gen, K) carries the relationship matrix on the fa node", {
  t_vm <- .pf_term(~ fa(env, 2):vm(gen, K))
  t_id <- .pf_term(~ fa(env, 2):gen)
  expect_identical(t_vm$type, "fa_gxe")
  expect_identical(t_vm$inner, "gen")
  expect_identical(t_vm$inner_cov, "vm")
  expect_identical(t_vm$mat, "K")
  # The matrix is described exactly as vm(gen, K) on its own describes it.
  alone <- .pf_term(~ vm(gen, K))
  expect_identical(t_vm$cov_representation, alone$cov_representation)
  expect_identical(t_vm$n_inner, t_id$n_inner)
  # The plain genotype factor carries no matrix.
  expect_null(t_id$mat)
  expect_null(t_id$cov_representation)
})

# --- refusals at parse ------------------------------------------------- #

test_that("zero = refuses what is not a set of levels written as strings", {
  for (random in list(
    ~ fa(env, 1, zero = "E9"):gen,
    ~ fa(env, 1, zero = 3):gen,
    ~ fa(env, 1, zero = c("E1", "E1")):gen,
    ~ fa(env, 1, zero = lev):gen,
    ~ fa(env, 1, zero = character(0)):gen,
    ~ rr(env, 1, zero = "E1"):gen
  )) {
    err <- .pf_condition(random)
    expect_s3_class(err, "flexybayes_refusal_fa_zero_invalid")
  }
  err <- .pf_condition(~ fa(env, 1, zero = c("E1", "E9", "E8")):gen)
  expect_match(conditionMessage(err), "\"E9\", \"E8\"", fixed = TRUE)
  expect_match(conditionMessage(err), "are not levels of env", fixed = TRUE)
  err <- .pf_condition(~ rr(env, 1, zero = "E1"):gen)
  expect_match(conditionMessage(err), "rr() has no specific", fixed = TRUE)
})

test_that("rr() takes the grammar contract fa() takes", {
  expect_s3_class(
    .pf_condition(~ rr(env):gen),
    "flexybayes_refusal_fa_rank_missing"
  )
  err <- .pf_condition(~ rr(env, 0):gen)
  expect_s3_class(err, "flexybayes_refusal_fa_rank_invalid")
  expect_match(conditionMessage(err), "rr() requires k >= 1", fixed = TRUE)
  expect_s3_class(
    .pf_condition(~ rr(env, 1, scale = 2):gen),
    "flexybayes_refusal_grammar_named_argument_unknown"
  )
  expect_s3_class(
    .pf_condition(~ fa(env, 1, zero = "E1", zero = "E2"):gen),
    "flexybayes_refusal_grammar_argument_duplicated"
  )
  expect_s3_class(
    .pf_condition(~ rr(env, 1, 2):gen),
    "flexybayes_refusal_grammar_arity_too_many"
  )
})

# --- still refused at dispatch ------------------------------------------ #

test_that("every fa spelling is refused at dispatch on both engines", {
  d <- .pf_data()
  mat_k <- diag(6L)
  dimnames(mat_k) <- list(levels(d$gen), levels(d$gen))
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_auto_fallback_note = TRUE
  )
  refusal_of <- function(random, backend) {
    tryCatch(
      suppressMessages(flexybayes(
        y ~ env,
        random = random,
        data = d,
        known_matrices = list(K = mat_k),
        backend = backend,
        return_code = TRUE,
        verbose = FALSE
      )),
      error = function(e) e
    )
  }
  spellings <- list(
    ~ fa(env, 1):gen,
    ~ gen:fa(env, 1),
    ~ rr(env, 2):gen,
    ~ fa(env, 1, zero = "E2"):gen,
    ~ fa(env, 1):vm(gen, K)
  )
  for (random in spellings) {
    for (be in c("inla", "brms")) {
      err <- refusal_of(random, be)
      expect_s3_class(err, "flexybayes_refusal_factor_analytic_not_repeatable")
    }
  }
  expect_s3_class(
    refusal_of(~ rr(env, 1), "inla"),
    "flexybayes_refusal_fa_not_representable"
  )
})
