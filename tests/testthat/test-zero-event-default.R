# =============================================================================
# The fixed-effect default on yes/no and count models, and the checks on
# their events.
#
# With no events on a treatment the data say only that its rate is low, and
# the prior on the fixed effects decides how low. On a yes/no or count model
# with an intercept and a log or logit link the contrast of a level with no
# events, or only events, takes normal(0, 2.82) on INLA and brms alike, and
# every other column keeps its default; the level is named in a warning, and a
# response with no events, or a yes/no response with only events, is refused
# unless the call states the priors (R/inla_default_priors.R,
# R/event_counts.R).
#
# Expected values are written from the rule, with sd(x) computed here, not
# read back from the code that builds them.
# =============================================================================

.zev_data <- function(seed = 1L) {
  set.seed(seed)
  d <- data.frame(
    trt = factor(rep(c("A", "B", "C"), each = 250L)),
    x = stats::rnorm(750L, 10, 3)
  )
  d$y <- c(
    stats::rbinom(250L, 1L, 0.05),
    rep(0L, 250L),
    stats::rbinom(250L, 1L, 0.08)
  )
  d$n <- stats::rpois(750L, c(2, 0, 3)[as.integer(d$trt)])
  d
}

.zev_fb <- function(fixed, family, prior = NULL, data = .zev_data(), ...) {
  suppressMessages(fb_from_asreml(
    fixed = fixed,
    data = data,
    family = family,
    prior = prior,
    ...
  ))
}


# --- the default each column takes ------------------------------------------ #

test_that("only the contrast of a level with no events takes 2.82", {
  d <- .zev_data()
  fb <- .zev_fb(y ~ trt + x, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  # trt B has no events; trt C has events and keeps INLA's own default, the
  # numeric column the link-class default sqrt(1000) / sd(x).
  expect_identical(sort(names(got)), c("trtB", "x"))
  expect_equal(got[["trtB"]], 2.82)
  expect_equal(got[["x"]], sqrt(1000) / stats::sd(d$x))
  expect_identical(
    unname(attr(got, "basis")[c("trtB", "x")]),
    c("event_contrast", "covariate_scaled")
  )
  expect_false("(Intercept)" %in% names(got))
})

test_that("events on every level leave the default as it was", {
  d <- .zev_data()
  d$y[d$trt == "B"][1:3] <- 1L
  fb <- .zev_fb(y ~ trt + x, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "x")
  expect_false(any(attr(got, "basis") == "event_contrast"))
})

test_that("count models take the same default", {
  d <- .zev_data()
  for (fam in c("poisson", "negative_binomial")) {
    fb <- .zev_fb(n ~ trt + x, fam, data = d)
    got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
    expect_identical(sort(names(got)), c("trtB", "x"), info = fam)
    expect_equal(got[["trtB"]], 2.82, info = fam)
    expect_equal(got[["x"]], sqrt(1000) / stats::sd(d$x), info = fam)
  }
})

test_that("a reference level with no events sets every contrast of its factor", {
  d <- .zev_data()
  d$trt <- stats::relevel(d$trt, ref = "B")
  fb <- .zev_fb(y ~ trt, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(sort(names(got)), c("trtA", "trtC"))
  expect_equal(as.numeric(got), c(2.82, 2.82))
})

test_that("a level with only events on a yes/no response is set", {
  d <- .zev_data()
  d$y[d$trt == "B"] <- 1L
  fb <- .zev_fb(y ~ trt, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "trtB")
})

test_that("an interaction column of the level is set, other columns are not", {
  d <- .zev_data()
  d$g <- factor(rep(c("p", "q"), length.out = nrow(d)))
  fb <- .zev_fb(y ~ trt * g, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(sort(names(got)), c("trtB", "trtB:gq"))
})

test_that("the level is found however its factor is written or coded", {
  d <- .zev_data()
  d$num <- as.integer(d$trt)
  d$ord <- factor(d$trt, ordered = TRUE)
  d$sum <- d$trt
  stats::contrasts(d$sum) <- stats::contr.sum(3)
  d$dose <- factor(
    c(A = "none", B = "N:50", C = "N:100")[as.character(d$trt)],
    levels = c("none", "N:50", "N:100")
  )
  set_by <- function(fixed) {
    fb <- .zev_fb(fixed, "binomial", data = d)
    sort(names(flexyBayes:::.fb_inla_default_fixed_sd(fb, d)))
  }
  expect_identical(set_by(y ~ factor(num)), "factor(num)2")
  expect_identical(set_by(y ~ as.factor(num)), "as.factor(num)2")
  expect_identical(set_by(y ~ factor(trt)), "factor(trt)B")
  expect_identical(set_by(y ~ dose), "doseN:50")
  # B is the middle level: the linear column is 0 there, so A and C determine
  # it, and only the quadratic one reads B. Sum coding reads B in both.
  expect_identical(set_by(y ~ ord), "ord.Q")
  expect_identical(set_by(y ~ sum), c("sum1", "sum2"))
  expect_identical(
    set_by(y ~ relevel(trt, ref = "B")),
    paste0("relevel(trt, ref = \"B\")", c("A", "C"))
  )
  withr::with_options(
    list(contrasts = c("contr.sum", "contr.poly")),
    expect_identical(set_by(y ~ trt), c("trt1", "trt2"))
  )
  expect_warning(
    flexyBayes:::.fb_check_event_counts(
      .zev_fb(y ~ factor(num), "binomial", data = d),
      d
    ),
    "`factor(num)` level \"2\" (0 events in 250 rows)",
    fixed = TRUE,
    class = "flexybayes_warning_level_without_events"
  )
})

test_that("a second factor that shares no level is left alone", {
  d <- .zev_data()
  d$g <- factor(rep(c("p", "q"), length.out = nrow(d)))
  d$trt <- stats::relevel(d$trt, ref = "B")
  fb <- .zev_fb(y ~ g + trt, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(sort(names(got)), c("trtA", "trtC"))
  # A level seen only on rows with a missing response has no rows to count.
  d$g <- factor(ifelse(seq_len(nrow(d)) <= 5L, "r", as.character(d$g)))
  d$y[1:5] <- NA
  fb <- .zev_fb(y ~ g + trt, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(sort(names(got)), c("trtA", "trtC"))
})

test_that("the default stays off every link but log and logit", {
  d <- .zev_data()
  applies <- function(family, link) {
    flexyBayes:::.fb_event_default_applies(list(
      family = family,
      link = link,
      intercept = TRUE
    ))
  }
  expect_true(applies("binomial", NULL))
  expect_true(applies("poisson", NULL))
  expect_true(applies("binomial", "logit"))
  expect_true(applies("negative_binomial", "log"))
  for (link in c("softplus", "squareplus", "identity", "sqrt")) {
    expect_false(applies("negative_binomial", link), info = link)
  }
  for (link in c("probit", "cloglog", "cauchit")) {
    expect_false(applies("binomial", link), info = link)
  }
  # The level is still named, and the message claims no prior.
  fb <- .zev_fb(n ~ trt, "negative_binomial", data = d)
  fb$link <- "softplus"
  expect_length(flexyBayes:::.fb_inla_default_fixed_sd(fb, d), 0L)
  expect_warning(
    flexyBayes:::.fb_check_event_counts(fb, d),
    "not on a log or logit link, so flexyBayes adds no such prior",
    class = "flexybayes_warning_level_without_events"
  )
  expect_warning(
    flexyBayes:::.fb_check_event_counts(
      .zev_fb(y ~ 0 + trt, "binomial", data = d),
      d
    ),
    "has no intercept, so flexyBayes adds no such prior.*b\\(\"trtB\"\\)",
    class = "flexybayes_warning_level_without_events"
  )
})

test_that("Gaussian and other log-link models keep their default", {
  d <- .zev_data()
  d$g <- d$x + 5
  fb <- .zev_fb(x ~ trt + n, "gaussian", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "n")
  expect_equal(got[["n"]], 1e5 * stats::sd(d$x) / stats::sd(d$n))

  fb <- .zev_fb(g ~ trt + n, "gamma", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "n")
  expect_equal(got[["n"]], sqrt(1000) / stats::sd(d$n))
})

test_that("a model without an intercept keeps the link-class default", {
  d <- .zev_data()
  fb <- .zev_fb(y ~ 0 + trt + x, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "x")
  expect_equal(got[["x"]], sqrt(1000) / stats::sd(d$x))
})

test_that("a stated prior is untouched", {
  d <- .zev_data()
  fb <- .zev_fb(
    y ~ trt + x,
    "binomial",
    prior = fb_prior(b("trtB") ~ normal(0, 1.5)),
    data = d
  )
  got <- flexyBayes:::.fb_inla_default_fixed_sd(fb, d)
  expect_identical(names(got), "x")

  # The scalar's supplied flag, as flexybayes() records it.
  fb <- .zev_fb(y ~ trt + x, "binomial", data = d)
  fb$prior_scalars <- list(
    fixed_sd = 10,
    supplied = c(fixed_sd = TRUE, vc_sd = FALSE)
  )
  expect_length(flexyBayes:::.fb_inla_default_fixed_sd(fb, d), 0L)
})

test_that("the aggregated cell contrasts read the levels from the cell totals", {
  d <- .zev_data()
  totals <- function(k) {
    acc <- data.table::data.table(
      trt = factor(c("A", "B", "C")),
      succ_k = k,
      trials_k = 250
    )
    structure(
      list(
        event_levels = flexyBayes:::.fb_stream_event_levels(
          ~trt,
          acc,
          "binomial"
        )
      ),
      class = c("fb_aggregated", "list")
    )
  }
  agg <- totals(c(12, 0, 20))
  fb <- .zev_fb(y ~ trt, "binomial", data = d)
  got <- flexyBayes:::.fb_inla_default_fixed_sd(
    fb,
    NULL,
    coef_names = c("trtB", "trtC"),
    event_data = agg
  )
  expect_identical(names(got), "trtB")
  expect_equal(got[["trtB"]], 2.82)

  # A stated prior on that contrast leaves the others alone: once the stated
  # column was taken out first, B read as the reference and trtC was tied.
  stated <- .zev_fb(
    y ~ trt,
    "binomial",
    prior = fb_prior(b("trtB") ~ normal(0, 5)),
    data = d
  )
  expect_length(
    flexyBayes:::.fb_inla_default_fixed_sd(
      stated,
      NULL,
      coef_names = c("trtB", "trtC"),
      event_data = agg
    ),
    0L
  )

  # Events on every level: nothing.
  agg <- totals(c(12, 3, 20))
  expect_length(
    flexyBayes:::.fb_inla_default_fixed_sd(
      fb,
      NULL,
      coef_names = c("trtB", "trtC"),
      event_data = agg
    ),
    0L
  )

  fb <- .zev_fb(x ~ trt, "gaussian", data = d)
  expect_length(
    flexyBayes:::.fb_inla_default_fixed_sd(
      fb,
      NULL,
      coef_names = "trtB",
      event_data = agg
    ),
    0L
  )
})

test_that("the cell totals count binomial successes in trials", {
  acc <- data.table::data.table(
    trt = factor(c("A", "A", "B", "C")),
    n_k = c(2, 3, 4, 1),
    succ_k = c(1, 0, 40, 0),
    trials_k = c(10, 10, 40, 5)
  )
  got <- flexyBayes:::.fb_stream_event_levels(~trt, acc, "binomial")
  expect_identical(got$level, c("A", "B", "C"))
  expect_equal(got$k, c(1, 40, 0))
  expect_equal(got$n, c(20, 40, 5))
  fb <- .zev_fb(y ~ trt, "binomial")
  agg <- structure(list(event_levels = got), class = c("fb_aggregated", "list"))
  # B has only events (40 in 40 trials), C none.
  expect_identical(
    flexyBayes:::.fb_event_free_levels(fb, agg)$level,
    c("B", "C")
  )
})


# --- what each engine receives ---------------------------------------------- #

test_that("INLA receives precision 1 / 2.82^2 on that contrast alone", {
  skip_if_not_installed("INLA")
  d <- .zev_data()
  fb <- .zev_fb(y ~ trt + x, "binomial", data = d)
  emitted <- suppressWarnings(suppressMessages(emit_inla(
    fb,
    data = d,
    return_code = TRUE,
    verbose = FALSE
  )))
  expect_equal(emitted$control_fixed$prec$trtB, 1 / 2.82^2)
  expect_equal(emitted$control_fixed$mean$trtB, 0)
  expect_null(emitted$control_fixed$prec$trtC)
})

test_that("brms receives the same row, named in its own vocabulary", {
  skip_if_not_installed("brms")
  d <- .zev_data()
  fb <- .zev_fb(y ~ trt + x, "binomial", data = d)
  got <- flexyBayes:::.brms_event_default_specs(
    fb,
    list(),
    stats::as.formula("y ~ trt + x"),
    d,
    list(),
    brms::bernoulli()
  )
  rows <- vapply(got$specs, function(r) r$string, character(1))
  names(rows) <- vapply(got$specs, function(r) r$coef, character(1))
  expect_identical(rows, c(trtB = "normal(0, 2.82)"))
  expect_identical(
    vapply(got$specs, function(r) r$input, character(1)),
    "b:trtB"
  )

  # A coefficient a stated row covers keeps it.
  stated <- list(list(class = "b", coef = "trtB"))
  got <- flexyBayes:::.brms_event_default_specs(
    fb,
    stated,
    stats::as.formula("y ~ trt + x"),
    d,
    list(),
    brms::bernoulli()
  )
  expect_length(got$specs, 0L)
})

test_that("the brms program carries the contrast prior on that level alone", {
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .zev_data()
  code <- suppressWarnings(suppressMessages(flexybayes(
    fixed = y ~ trt,
    data = d,
    family = "binomial",
    backend = "brms",
    return_code = TRUE
  )))
  code <- paste(code, collapse = "\n")
  expect_match(code, "normal_lpdf(b[1] | 0, 2.82)", fixed = TRUE)
  expect_no_match(code, "normal_lpdf(b[2] | 0, 2.82)", fixed = TRUE)
})

test_that("the brms program puts the prior on the empty level in any column order", {
  skip_if_not_installed("brms")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  # brms lists its coefficients alphabetically, the program indexes `b` by
  # design column: a second factor sorting before `trt`, twelve numbered
  # levels and a level name with a space each part the two orders.
  set.seed(1L)
  d <- data.frame(
    trt = factor(rep(1:12, each = 60L)),
    g = factor(rep(c("p", "q"), 360L)),
    x = stats::rnorm(720L)
  )
  d$dose <- factor(
    c("none", "two low", "one high")[(as.integer(d$trt) - 1L) %% 3L + 1L],
    levels = c("none", "two low", "one high")
  )
  d$y <- ifelse(d$trt == "5", 0L, stats::rpois(720L, 2))
  d$z <- ifelse(d$dose == "two low", 0L, stats::rpois(720L, 2))
  cases <- list(
    list(fixed = y ~ trt, empty = "trt5"),
    list(fixed = y ~ trt + g, empty = "trt5"),
    list(fixed = y ~ x + g + trt, empty = "trt5"),
    list(fixed = z ~ dose + g, empty = "dosetwo low")
  )
  for (case in cases) {
    label <- deparse(case$fixed)
    code <- suppressWarnings(suppressMessages(flexybayes(
      fixed = case$fixed,
      data = d,
      family = "poisson",
      backend = "brms",
      return_code = TRUE
    )))
    columns <- colnames(stats::model.matrix(case$fixed, d))[-1L]
    lines <- unlist(strsplit(unlist(code), "\n", fixed = TRUE))
    found <- regmatches(
      lines,
      regexpr("normal_lpdf\\(b\\[[0-9]+\\] \\| 0, 2\\.82\\)", lines)
    )
    expect_identical(
      found,
      sprintf("normal_lpdf(b[%d] | 0, 2.82)", match(case$empty, columns)),
      label = label
    )
  }
})


# --- the checks on events --------------------------------------------------- #

test_that("a response with no events is refused by name", {
  d <- .zev_data()
  d$y <- 0L
  expect_error(
    suppressMessages(flexybayes(
      fixed = y ~ trt,
      data = d,
      family = "binomial",
      backend = "inla"
    )),
    class = "flexybayes_refusal_response_has_no_events"
  )
  d$n <- 0L
  expect_error(
    flexyBayes:::.fb_check_event_counts(.zev_fb(n ~ trt, "poisson"), d),
    class = "flexybayes_refusal_response_has_no_events"
  )
})

test_that("a yes/no response with only events is refused by name", {
  d <- .zev_data()
  d$y <- 1L
  expect_error(
    suppressMessages(flexybayes(
      fixed = y ~ trt,
      data = d,
      family = "binomial",
      backend = "inla"
    )),
    class = "flexybayes_refusal_response_has_only_events"
  )
  # A count with an event on every row is an ordinary count model.
  d$n <- d$n + 1L
  expect_no_error(
    flexyBayes:::.fb_check_event_counts(.zev_fb(n ~ trt, "poisson"), d)
  )
})

test_that("a response with no events is fitted when the call states the priors", {
  d <- .zev_data()
  d$y <- 0L
  checked <- function(prior = NULL, scalar = FALSE) {
    fb <- .zev_fb(y ~ trt, "binomial", prior = prior, data = d)
    if (scalar) {
      fb$prior_scalars <- list(
        fixed_sd = 2,
        supplied = c(fixed_sd = TRUE, vc_sd = FALSE)
      )
    }
    flexyBayes:::.fb_check_event_counts(fb, d)
  }
  stated <- "the prior the call states on the fixed effects decides"
  expect_warning(checked(scalar = TRUE), stated)
  expect_warning(
    checked(fb_prior(
      b("Intercept") ~ normal(-3, 1),
      b("trtB") ~ normal(0, 1),
      b("trtC") ~ normal(0, 1)
    )),
    stated
  )
  # One contrast without a prior is enough to refuse.
  expect_error(
    checked(fb_prior(
      b("Intercept") ~ normal(-3, 1),
      b("trtB") ~ normal(0, 1)
    )),
    class = "flexybayes_refusal_response_has_no_events"
  )
  d$y <- 1L
  expect_error(checked(), class = "flexybayes_refusal_response_has_only_events")
  expect_warning(checked(scalar = TRUE), stated)
})

test_that("a level with no events is named, with its coefficient", {
  d <- .zev_data()
  expect_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(y ~ trt + x, "binomial"), d),
    "`trt` level \"B\" \\(0 events in 250 rows\\).*b\\(\"trtB\"\\)",
    class = "flexybayes_warning_level_without_events"
  )
  expect_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(n ~ trt, "poisson"), d),
    "`trt` level \"B\"",
    class = "flexybayes_warning_level_without_events"
  )

  # The reference level points at a contrast with it.
  d$trt <- stats::relevel(d$trt, ref = "B")
  expect_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(y ~ trt, "binomial"), d),
    "b\\(\"trtA\"\\)",
    class = "flexybayes_warning_level_without_events"
  )
})

test_that("only events on a yes/no response warns, and events on every level do not", {
  d <- .zev_data()
  d$y[d$trt == "B"] <- 1L
  expect_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(y ~ trt, "binomial"), d),
    "`trt` level \"B\" \\(250 events in 250 rows\\)",
    class = "flexybayes_warning_level_without_events"
  )
  d$y[d$trt == "B"][1:10] <- 0L
  expect_no_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(y ~ trt, "binomial"), d)
  )
  # Gaussian responses are not checked.
  expect_no_warning(
    flexyBayes:::.fb_check_event_counts(.zev_fb(x ~ trt, "gaussian"), d)
  )
})


# --- the limit itself ------------------------------------------------------- #

# 0 events in 250 rows. The exact one-sided 97.5% upper limit is
# 1 - 0.025^(1 / 250) = 1.46%. INLA's own normal(0, 31.6) on the contrast
# gave 0.000% (below 1e-5), with no warning. The bar is 0.1%, a hundred
# times above that and well below the exact limit.
test_that("a treatment with no events gets a usable upper limit on INLA", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_best_of = 1L
  )
  d <- .zev_data()
  fit <- suppressWarnings(flexybayes(
    fixed = y ~ trt,
    data = d,
    family = "binomial",
    backend = "inla",
    verbose = FALSE
  ))
  draws <- INLA::inla.posterior.sample(4000L, fit$inla, seed = 11L)
  eta <- vapply(
    draws,
    function(z) {
      l <- z$latent
      l[grep("^\\(Intercept\\)", rownames(l))] + l[grep("^trtB", rownames(l))]
    },
    numeric(1)
  )
  upper <- stats::quantile(stats::plogis(eta), 0.975, names = FALSE)
  expect_gt(upper, 0.001)
  expect_lt(upper, 0.05)
})

# The same three rates on every spelling: 25, 10 and 0 events of 250, where the
# exact limit is again 1.46%. Before, a factor written as a call or coded by
# contr.sum had a limit below 1e-6. Its prior is on other combinations of the
# levels, so the limits differ from the one above and stay in the same range.
test_that("the limit is usable on each spelling, aggregated and per row", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_best_of = 1L
  )
  k <- c(25, 10, 0)
  d <- data.frame(
    trt = factor(rep(c("A", "B", "C"), each = 250L)),
    y = unlist(lapply(k, function(k) rep(1:0, c(k, 250 - k))))
  )
  d$num <- as.integer(d$trt)
  d$sum <- d$trt
  stats::contrasts(d$sum) <- stats::contr.sum(3)
  cases <- list(
    list(fixed = y ~ factor(num), specs = ~num, aggregate = FALSE),
    list(fixed = y ~ sum, specs = ~sum, aggregate = FALSE),
    list(fixed = y ~ sum, specs = ~sum, aggregate = "auto")
  )
  for (case in cases) {
    fit <- suppressWarnings(flexybayes(
      fixed = case$fixed,
      data = d,
      family = "binomial",
      backend = "inla",
      aggregate = case$aggregate,
      verbose = FALSE
    ))
    upper <- as.data.frame(
      emmeans::emmeans(fit, case$specs, type = "response")
    )$asymp.UCL[[3L]]
    label <- paste(deparse(case$fixed), case$aggregate)
    expect_gt(upper, 0.001, label = label)
    expect_lt(upper, 0.05, label = label)
  }
})

test_that("a stated prior on one contrast gives both INLA routes one answer", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_best_of = 1L
  )
  k <- c(1, 225, 0, 125)
  d <- data.frame(
    t = factor(rep(LETTERS[1:4], each = 250L)),
    y = unlist(lapply(k, function(k) rep(1:0, c(k, 250 - k))))
  )
  fits <- lapply(list("auto", FALSE), function(aggregate) {
    coef(suppressWarnings(flexybayes(
      fixed = y ~ t,
      data = d,
      family = "binomial",
      backend = "inla",
      prior = fb_prior(b("tC") ~ normal(0, 5)),
      aggregate = aggregate,
      verbose = FALSE
    )))
  })
  expect_equal(fits[[1L]], fits[[2L]], tolerance = 1e-3)
  # glm() without C gives 7.71 (SE 1.02); under normal(0, 2.82) it was 7.05
  # with the intercept at -4.87 for -5.52.
  expect_gt(fits[[1L]][["tB"]], 7.7)
})


# --- what the warning says -------------------------------------------------- #

.zev_message <- function(fixed, prior = NULL, data = .zev_data(), ...) {
  fb <- .zev_fb(fixed, "binomial", prior = prior, data = data)
  conditionMessage(tryCatch(
    flexyBayes:::.fb_check_event_counts(fb, data, ...),
    warning = identity
  ))
}

test_that("a slope only the level determines is not told 2.82 decides", {
  for (fixed in c(y ~ trt:x, y ~ trt * x)) {
    msg <- .zev_message(fixed)
    expect_match(
      msg,
      "No other row determines the slope (`trtB:x`)",
      fixed = TRUE
    )
    expect_match(msg, "b(\"trtB:x\")", fixed = TRUE)
    expect_no_match(msg, "by default, decides")
  }
  expect_match(
    .zev_message(y ~ trt * x),
    "only normal(0, 2.82) on `trtB`",
    fixed = TRUE
  )
  expect_no_match(.zev_message(y ~ trt:x), "2.82")
  # One slope shared by every level is determined by the others.
  expect_match(
    .zev_message(y ~ trt + x),
    "(`trtB`), normal(0, 2.82)",
    fixed = TRUE
  )
  # The reference level's slope is `x` itself, and every slope contrast.
  d <- .zev_data()
  d$trt <- stats::relevel(d$trt, "B")
  expect_match(
    .zev_message(y ~ trt * x, data = d),
    "(`trtA:x`, `trtC:x`, `x`)",
    fixed = TRUE
  )
  # Both priors stated.
  expect_match(
    .zev_message(
      y ~ trt * x,
      fb_prior(b("trtB") ~ normal(0, 2), b("trtB:x") ~ normal(0, 0.2))
    ),
    "the prior the call states on the fixed effects decides"
  )
})

test_that("a covariate that varies on the level alone is named", {
  # The other treatments are all at dose 0, so the slope is B's alone, and
  # INLA's normal(0, 31.6) on it decided an upper limit of 1.4e-9.
  d <- .zev_data()
  d$dose <- ifelse(d$trt == "B", rep(1:3, length.out = nrow(d)), 0)
  msg <- .zev_message(y ~ trt + dose, data = d)
  expect_match(msg, "No other row determines the slope (`dose`)", fixed = TRUE)
  expect_match(msg, "only normal(0, 2.82) on `trtB`", fixed = TRUE)
  expect_match(msg, "b(\"dose\")", fixed = TRUE)
  expect_no_match(msg, "by default, decides")
  # The unit of the covariate does not matter.
  d$dose_small <- d$dose * 1e-6
  expect_match(
    .zev_message(y ~ trt + dose_small, data = d),
    "the slope (`dose_small`)",
    fixed = TRUE
  )
  # One value per treatment on the others, A at 0 and C at 1: with a contrast
  # for each treatment the slope is still B's alone.
  d$dose_c <- d$dose + (d$trt == "C")
  expect_match(
    .zev_message(y ~ trt + dose_c, data = d),
    "the slope (`dose_c`)",
    fixed = TRUE
  )
  # C at two doses determines it.
  d$dose_d <- d$dose + (d$trt == "C") * rep(0:1, length.out = nrow(d))
  expect_match(
    .zev_message(y ~ trt + dose_d, data = d),
    "(`trtB`), normal(0, 2.82)",
    fixed = TRUE
  )
  # Two covariates in proportion on the other treatments: both are open.
  d$one <- rep(1:5, length.out = nrow(d))
  d$two <- 2 * d$one + (d$trt == "B") * rep(0:1, length.out = nrow(d))
  expect_match(
    .zev_message(y ~ trt + one + two, data = d),
    "the slope (`one`, `two`)",
    fixed = TRUE
  )
  # Two treatments with no events, each at several doses, the others at 0.
  d$pair <- factor(rep(c("control", "drugA", "drugB"), each = 250L))
  d$both <- ifelse(d$pair == "control", 0, rep(1:3, length.out = nrow(d)))
  e <- d
  e$y[e$pair != "control"] <- 0L
  expect_match(
    .zev_message(y ~ pair + both, data = e),
    "the slope (`both`)",
    fixed = TRUE
  )
  # Only the first at several doses: the slope is not the second's.
  e$first <- ifelse(e$pair == "drugA", e$both, 0)
  table <- .fb_event_level_table(~ pair + first, e, e$y, rep(1, nrow(e)), TRUE)
  expect_identical(
    table$slopes,
    list(character(0), "first", character(0))
  )
  # A factor made by addNA() beside the covariate.
  d$g <- addNA(factor(rep(c("p", NA), length.out = nrow(d))))
  expect_match(
    .zev_message(y ~ trt + g + dose, data = d),
    "the slope (`dose`)",
    fixed = TRUE
  )
})

test_that("a covariate far from zero that the other rows determine is not named", {
  d <- .zev_data()
  u <- (d$x - 10) / 3
  d$north <- 6.13e6 + 100 * u
  d$when <- as.POSIXct("2025-06-01", tz = "UTC") + 3600 * u
  d$year <- rep(2020:2025, length.out = nrow(d))
  d$close <- d$x + 1e-4 * cos(seq_len(nrow(d)))
  for (fixed in c(
    y ~ trt + north,
    y ~ trt + when,
    y ~ trt + year + I(year^2),
    y ~ trt + x + close,
    y ~ 0 + trt + north
  )) {
    slopes <- .fb_event_level_table(
      stats::update(fixed, NULL ~ .),
      d,
      d$y,
      rep(1, nrow(d)),
      TRUE
    )$slopes
    expect_length(unlist(slopes), 0L)
  }
  # Moving on that treatment alone, it is named.
  d$north[d$trt != "B"] <- 6.13e6
  expect_match(
    .zev_message(y ~ trt + north, data = d),
    "the slope (`north`)",
    fixed = TRUE
  )
})

test_that("the warning reads a stated prior in every spelling, and in part", {
  d <- .zev_data()
  levels(d$trt) <- c("A", "b 2", "C")
  for (name in c("trtb 2", "trtb.2", "trtb2")) {
    prior <- fb_prior(b(name) ~ normal(0, 1))
    prior$specs[[1L]]$target$name <- name
    expect_match(
      .zev_message(y ~ trt, prior, d),
      "the prior the call states on the fixed effects decides",
      label = name
    )
  }
  d <- .zev_data()
  d$g <- factor(rep(c("p", "q"), 375L))
  d$y[d$g == "q"] <- 0L
  msg <- .zev_message(y ~ trt + g, fb_prior(b("trtB") ~ normal(0, 5)), d)
  expect_match(msg, "(`gq`), normal(0, 2.82) by default", fixed = TRUE)
  expect_match(msg, "with the prior the call states on `trtB`", fixed = TRUE)
  expect_match(msg, "b(\"gq\")", fixed = TRUE)
})

test_that("the example names a coefficient only in a spelling every route takes", {
  d <- .zev_data()
  levels(d$trt) <- c("A", "N:50 +", "C")
  expect_match(
    .zev_message(y ~ trt, data = d),
    "b(\"<coefficient>\")",
    fixed = TRUE
  )
  expect_match(
    .zev_message(y ~ trt, data = d, backend = "brms"),
    "b(\"trtN:50P\")",
    fixed = TRUE
  )
})


# --- the levels and columns found ------------------------------------------- #

test_that("a missing level kept by addNA() is read as a level", {
  d <- .zev_data()
  d$trt[1:20] <- NA
  d$trt <- addNA(d$trt)
  tab <- flexyBayes:::.fb_event_level_table(~trt, d, d$y, rep(1, 750), TRUE)
  expect_identical(tab$columns[tab$level == "B"], list("trtB"))
  d$y[1:20] <- 0L
  tab <- flexyBayes:::.fb_event_level_table(~trt, d, d$y, rep(1, 750), TRUE)
  expect_true(tab$hit[tab$level == "NA"])
  expect_identical(tab$columns[tab$level == "NA"], list("trtNA"))
})

test_that("the open columns are the null space of the other levels' rows", {
  set.seed(8)
  checked <- 0L
  forms <- list(~ a + b, ~ a * b, ~ a / b, ~ a + a:b, ~ 0 + a + b)
  for (i in 1:60) {
    d <- data.frame(
      a = factor(sample(4L, 30L, TRUE), 1:4),
      b = factor(sample(3L, 30L, TRUE), 1:3)
    )
    if (i %% 3L == 0L) {
      stats::contrasts(d$a) <- stats::contr.sum(4L)
    }
    y <- stats::rbinom(30L, 1L, 0.2) * (d$a != "2")
    form <- forms[[1L + i %% length(forms)]]
    tab <- flexyBayes:::.fb_event_level_table(form, d, y, rep(1, 30), TRUE)
    X <- stats::model.matrix(form, d)
    decomposition <- qr(X)
    X <- X[, sort(decomposition$pivot[seq_len(decomposition$rank)])]
    for (j in which(tab$hit)) {
      # Written out: the projection on the null space of the other rows.
      rest <- X[d[[tab$var[[j]]]] != tab$level[[j]], , drop = FALSE]
      s <- svd(rest, nu = 0L, nv = ncol(X))
      size <- c(s$d, numeric(ncol(X) - length(s$d)))
      v <- s$v[, size < 1e-8, drop = FALSE]
      open <- colnames(X)[rowSums(v^2) > 1e-10]
      expect_setequal(tab$columns[[j]], setdiff(open, "(Intercept)"))
      checked <- checked + 1L
    }
  }
  expect_gt(checked, 50L)
})

test_that("a trial of many genotypes is checked in seconds", {
  skip_on_cran()
  d <- expand.grid(gen = factor(1:300), rep = factor(1:6))
  y <- as.numeric(as.integer(d$gen) > 200L & d$rep == "1")
  # 45 s before the levels shared one decomposition; well under 1 s now.
  took <- system.time(
    tab <- flexyBayes:::.fb_event_level_table(
      ~ rep + gen,
      d,
      y,
      rep(1, nrow(d)),
      TRUE
    )
  )[["elapsed"]]
  expect_identical(sum(tab$hit & tab$var == "gen"), 200L)
  expect_lt(took, 20)
  # With covariates too: 19 s when each level had its own decomposition.
  d$x <- cos(seq_len(nrow(d)))
  took <- system.time(
    tab <- flexyBayes:::.fb_event_level_table(
      ~ rep + gen + x,
      d,
      y,
      rep(1, nrow(d)),
      TRUE
    )
  )[["elapsed"]]
  # The rows with events are one plot of each of 100 genotypes, so they leave
  # the slope open.
  expect_identical(unique(unlist(tab$slopes)), "x")
  expect_lt(took, 20)
})


# --- the aggregated and streamed routes ------------------------------------- #

test_that("the aggregated route fits level names that are not R names", {
  skip_if_not_installed("INLA")
  d <- .zev_data()
  levels(d$trt) <- c("ctl", "N:50", "a b+c")
  run <- function(...) {
    suppressMessages(suppressWarnings(flexybayes(
      fixed = y ~ trt,
      data = d,
      family = "binomial",
      backend = "inla",
      verbose = FALSE,
      ...
    )))
  }
  cells <- run()
  rows <- run(aggregate = FALSE)
  expect_identical(cells$exactness, "aggregated_exact")
  expect_named(stats::coef(cells), c("(Intercept)", "trtN:50", "trta b+c"))
  expect_equal(stats::coef(cells), stats::coef(rows), tolerance = 1e-5)
  expect_equal(stats::vcov(cells), stats::vcov(rows), tolerance = 1e-4)
  # The prior reaches the coefficient it names, and is read back there.
  stated <- run(prior = fb_prior(b("trtN:50") ~ normal(0, 0.1)))
  slots <- prior_summary(stated)$slots
  expect_match(
    slots$readback[slots$slot_id == "fixed:trtN:50:beta"],
    "precision = 100"
  )
  expect_lt(abs(stats::coef(stated)[["trtN:50"]]), 0.3)
})

test_that("a streamed interaction is the per-row fit", {
  skip_if_not_installed("INLA")
  d <- .zev_data()
  d$g <- factor(rep(c("p", "q"), 375L))
  expect_warning(
    streamed <- suppressMessages(flexybayes_stream(
      y ~ trt * g,
      source = d,
      family = "binomial",
      verbose = FALSE
    )),
    "`trt` level \"B\" \\(0 events in 250 trials\\)",
    class = "flexybayes_warning_level_without_events"
  )
  rows <- suppressMessages(suppressWarnings(flexybayes(
    y ~ trt * g,
    data = d,
    family = "binomial",
    backend = "inla",
    aggregate = FALSE,
    verbose = FALSE
  )))
  expect_equal(stats::coef(streamed), stats::coef(rows), tolerance = 1e-5)
})

test_that("a stream with no events is refused, or fitted on stated priors", {
  d <- .zev_data()
  d$y <- 0L
  run <- function(response, family, ...) {
    suppressMessages(flexybayes_stream(
      stats::reformulate("trt", response),
      source = d,
      family = family,
      verbose = FALSE,
      ...
    ))
  }
  refusal <- "flexybayes_refusal_response_has_no_events"
  expect_error(run("y", "binomial"), class = refusal)
  expect_error(run("y", "poisson"), class = refusal)
  d$y <- 1L
  expect_error(
    run("y", "binomial"),
    class = "flexybayes_refusal_response_has_only_events"
  )
  skip_if_not_installed("INLA")
  d$y <- 0L
  streamed <- suppressWarnings(run("y", "binomial", prior_fixed_sd = 2))
  rows <- suppressMessages(suppressWarnings(flexybayes(
    y ~ trt,
    data = d,
    family = "binomial",
    backend = "inla",
    prior_fixed_sd = 2,
    aggregate = FALSE,
    verbose = FALSE
  )))
  expect_equal(stats::coef(streamed), stats::coef(rows), tolerance = 1e-5)
  expect_match(prior_summary(streamed)$slots$readback, "precision = 0.25")
})

test_that("prior_summary() of a stream gives the scalar priors of the call", {
  skip_if_not_installed("INLA")
  d <- .zev_data()
  d$block <- factor(rep(1:6, length.out = nrow(d)))
  streamed <- suppressMessages(suppressWarnings(flexybayes_stream(
    y ~ trt,
    random = ~block,
    source = d,
    family = "binomial",
    prior_fixed_sd = 2,
    prior_vc_sd = 0.1,
    verbose = FALSE
  )))
  shown <- prior_summary(streamed)
  expect_equal(shown$vc_sd, 0.1)
  expect_equal(shown$fixed_sd, 2)
  expect_output(print(shown), "prior_vc_sd    = 0.1 ", fixed = TRUE)
})
