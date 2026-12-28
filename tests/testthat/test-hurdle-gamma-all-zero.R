# =============================================================================
# A hurdle gamma treatment whose every response is 0 (R/event_counts.R).
#
# The fixed effects set the mean of the non-zero values, so such a treatment
# has no estimate under a flat prior. It is refused on brms
# unless the call states a prior that determines its mean, and so is a
# response with no non-zero value.
# =============================================================================

.haz_data <- function() {
  set.seed(20261221)
  d <- expand.grid(rep = 1:8, trt = factor(c("a", "b", "c")))
  d$block <- factor(d$rep)
  d$x <- d$rep + 2000
  d$y <- stats::rgamma(24, 3, 1) + 0.1
  d$y[c(2, 11)] <- 0
  d$y[d$trt == "c"] <- 0
  d
}

# plan = TRUE stops before the engine, after the check.
.haz_plan <- function(d, fixed = y ~ trt, backend = "brms", ...) {
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.silence_high_missingness_warning = TRUE
  )
  suppressMessages(flexybayes(
    fixed = fixed,
    random = ~block,
    data = d,
    family = "hurdle_gamma",
    backend = backend,
    plan = TRUE,
    ...
  ))
}

.haz_level <- "flexybayes_refusal_level_has_no_nonzero_values"
.haz_response <- "flexybayes_refusal_response_has_no_nonzero_values"

test_that("a treatment with no non-zero response is refused by name", {
  d <- .haz_data()
  for (backend in c("brms", "auto")) {
    err <- expect_error(.haz_plan(d, backend = backend), class = .haz_level)
    expect_match(
      conditionMessage(err),
      "`trt` level \"c\" (8 rows)",
      fixed = TRUE
    )
    expect_identical(err$coefficients, "trtc")
  }

  # With no intercept the coefficient is the level's own mean.
  expect_error(.haz_plan(d, y ~ 0 + trt), class = .haz_level)

  # One non-zero response is enough to determine it.
  d$y[d$trt == "c"][1L] <- 0.5
  expect_no_error(.haz_plan(d))
})

test_that("a stated prior on the coefficient lifts the refusal", {
  d <- .haz_data()
  own <- fb_prior(b("trtc") ~ normal(0, 2))
  expect_no_error(.haz_plan(d, prior = own))
  expect_no_error(.haz_plan(d, backend = "brms", prior = own))
  expect_no_error(.haz_plan(d, prior_fixed_sd = 5))

  # A prior on another coefficient, or on a standard deviation, does not.
  expect_error(
    .haz_plan(d, prior = fb_prior(b("trtb") ~ normal(0, 2))),
    class = .haz_level
  )
  expect_error(
    .haz_plan(d, prior = fb_prior(sd(block) ~ half_normal(1))),
    class = .haz_level
  )
})

test_that("an all-zero reference level needs one contrast with it stated", {
  d <- .haz_data()
  d$trt <- stats::relevel(d$trt, ref = "c")
  err <- expect_error(.haz_plan(d), class = .haz_level)
  # That level alone: the rows with a non-zero response are determined.
  only_c <- "Every response is 0 for `trt` level \"c\" (8 rows). In a"
  expect_match(conditionMessage(err), only_c, fixed = TRUE)
  expect_length(err$coefficients, 1L)
  expect_true(err$coefficients %in% c("trta", "trtb"))
  expect_no_error(.haz_plan(d, prior = fb_prior(b("trta") ~ normal(0, 2))))
  err <- expect_error(.haz_plan(d, y ~ trt + x), class = .haz_level)
  expect_match(conditionMessage(err), only_c, fixed = TRUE)

  # Two all-zero levels need two.
  d$y[d$trt == "b"] <- 0
  err <- expect_error(
    .haz_plan(d, prior = fb_prior(b("trta") ~ normal(0, 2))),
    class = .haz_level
  )
  expect_identical(err$coefficients, "trtb")
})

test_that("an all-zero cell is refused only where the model has its own term", {
  d <- expand.grid(
    rep = 1:4,
    trt = factor(c("a", "N 2"), levels = c("a", "N 2")),
    site = factor(c("s1", "s2"))
  )
  d$block <- factor(d$rep)
  set.seed(4)
  d$y <- stats::rgamma(16, 3, 1) + 0.1
  d$y[d$trt == "N 2" & d$site == "s2"] <- 0
  err <- expect_error(
    .haz_plan(d, y ~ trt * site, backend = "brms"),
    class = .haz_level
  )
  expect_match(
    conditionMessage(err),
    "`trt` level \"N 2\" with `site` level \"s2\" (4 rows)",
    fixed = TRUE
  )

  # The name the message gives is the one brms takes.
  expect_identical(err$coefficients, "trtN2:sites2")
  expect_no_error(.haz_plan(
    d,
    y ~ trt * site,
    backend = "brms",
    prior = fb_prior(b("trtN2:sites2") ~ normal(0, 2))
  ))
  expect_no_error(.haz_plan(d, y ~ trt + site))
})

test_that("a response with no non-zero value is refused unless every fixed effect has a prior", {
  d <- .haz_data()
  d$y <- 0
  expect_error(.haz_plan(d), class = .haz_response)
  expect_error(.haz_plan(d, y ~ 1, backend = "brms"), class = .haz_response)
  expect_error(
    .haz_plan(d, prior = fb_prior(b("trtc") ~ normal(0, 2))),
    class = .haz_response
  )
  expect_no_error(.haz_plan(d, prior_fixed_sd = 5))
  expect_no_error(.haz_plan(
    d,
    backend = "brms",
    prior = fb_prior(
      b("Intercept") ~ normal(0, 2),
      b("trtb") ~ normal(0, 2),
      b("trtc") ~ normal(0, 2)
    )
  ))
})

test_that("missing responses and covariates far from zero are read correctly", {
  d <- .haz_data()
  d <- d[d$trt != "c", ]
  d$trt <- droplevels(d$trt)
  expect_no_error(.haz_plan(d, y ~ trt + x))

  # Every observed response of b is 0; its other rows are missing.
  d$y[d$trt == "b"] <- c(0, 0, 0, rep(NA, 5))
  err <- expect_error(.haz_plan(d), class = .haz_level)
  expect_match(
    conditionMessage(err),
    "`trt` level \"b\" (3 rows)",
    fixed = TRUE
  )

  # Other families do not carry the check.
  d$y <- c(rep(0, 8), stats::rnorm(8))
  expect_no_error(
    flexyBayes:::.fb_check_nonzero_values(
      suppressMessages(fb_from_asreml(y ~ trt, data = d, family = "gaussian")),
      d,
      "stan"
    )
  )
})

test_that("a coefficient is spelt as brms spells it", {
  skip_if_not_installed("brms")
  levels <- c("a", "b 1", "c-2", "d/3 (x)", "e+f", "g^2", "h=1", "i*j", "k'l")
  d <- data.frame(g = factor(rep(levels, 2), levels), y = rep(1:2, each = 9))
  listed <- as.data.frame(brms::default_prior(y ~ g, data = d))
  listed <- setdiff(listed$coef[listed$class == "b"], "")
  columns <- colnames(stats::model.matrix(~g, d))[-1L]
  expect_setequal(flexyBayes:::.fb_brms_coef_name(columns), listed)
})
