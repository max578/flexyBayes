# spl(x) on INLA: the default prior scaled to the units of x, the start of
# the search it implies, close x values merged, and what the fit reports.

.spl_data <- function(seed = 1, n = 40) {
  set.seed(seed)
  d <- data.frame(x = sort(stats::runif(n, 0, 10)))
  d$y <- sin(d$x) + d$x / 3 + stats::rnorm(n, sd = 0.3)
  d$cnt <- stats::rpois(n, exp(1 + sin(d$x) / 2))
  d
}

.spl_fit <- function(d, ...) {
  suppressWarnings(flexybayes(
    random = ~ spl(x),
    data = d,
    backend = "inla",
    verbose = FALSE,
    ...
  ))
}

.spl_sd_median <- function(fit) {
  prec <- fit$inla$summary.hyperpar
  1 / sqrt(prec["Precision for x", "0.5quant"])
}

# 300 rows, 11 values of x and the curve 1.5 sin(2x), with x then multiplied
# by `unit`. `ref` is the curve of a glm() or lm() with x as a factor.
.spl_clear_curve <- function(family, unit, seed = 1L) {
  set.seed(seed)
  n <- 300L
  d <- data.frame(
    f = factor(sample(c("a", "b"), n, TRUE)),
    x = sample(seq(-2, 2, 0.4), n, TRUE)
  )
  eta <- 1.5 * sin(2 * d$x) + 0.9 * (d$f == "b")
  d$s <- if (identical(family, "binary")) {
    stats::rbinom(n, 1L, stats::plogis(eta))
  } else {
    eta + stats::rnorm(n, 0, 1.8)
  }
  d$x <- unit * d$x
  m <- if (identical(family, "binary")) {
    stats::glm(s ~ f + factor(x), stats::binomial(), d)
  } else {
    stats::lm(s ~ f + factor(x), d)
  }
  cf <- stats::coef(m)
  fit <- .spl_fit(d, fixed = s ~ f, family = family)
  list(
    ref = c(0, unname(cf[startsWith(names(cf), "factor(x)")])),
    curve = fit$inla$summary.random$x$mean
  )
}

test_that("a clear curve is kept on binary data and with x in small units", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  # On 0.21.2 both fits were flat: correlations 0.04 and 0.02 with the
  # reference, and a range under a tenth of its range.
  for (case in list(list("binary", 1), list("gaussian", 0.01))) {
    out <- .spl_clear_curve(case[[1L]], case[[2L]])
    label <- paste(case[[1L]], "with x times", case[[2L]])
    expect_length(out$curve, length(out$ref))
    expect_gt(stats::cor(out$curve, out$ref), 0.9, label = label)
    expect_gt(
      diff(range(out$curve)) / diff(range(out$ref)),
      0.5,
      label = label
    )
  }
})

test_that("the walk scale agrees with the dense formula and follows x^1.5", {
  dense <- function(x) {
    t <- sort(unique(x))
    k <- function(a, b) pmin(a, b)^2 * (3 * pmax(a, b) - pmin(a, b)) / 6
    X <- cbind(1, t)
    P <- diag(length(t)) - X %*% solve(crossprod(X), t(X))
    v <- diag(P %*% outer(t - min(t), t - min(t), k) %*% P)
    exp(mean(log(v)) / 2)
  }
  set.seed(3)
  x <- sort(stats::runif(30, 0, 10))
  expect_equal(.fb_spline_walk_scale(x), dense(x), tolerance = 1e-10)
  expect_equal(
    .fb_spline_walk_scale(100 * x),
    100^1.5 * .fb_spline_walk_scale(x),
    tolerance = 1e-10
  )
  expect_true(is.na(.fb_spline_walk_scale(c(1, 2, 2))))
})

test_that("the default spline prior gives the same fit in any units of x", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .spl_data()
  sd_unit <- vapply(
    c(1 / 120, 1, 10, 100),
    function(k) {
      dk <- d
      dk$x <- k * d$x
      .spl_sd_median(.spl_fit(dk, fixed = y ~ 1)) * k^1.5
    },
    numeric(1)
  )
  # Under INLA's own prior and start the ratio was above 30,000.
  expect_lt(max(sd_unit) / min(sd_unit) - 1, 0.01)

  fit <- .spl_fit(d, fixed = y ~ 1)
  ps <- prior_summary(fit)
  expect_identical(
    ps$slots$source[ps$slots$structure %in% "spline"],
    "package"
  )
  expect_named(ps$spline_scale, "x")
  expect_false("sd_x" %in% names(ps$engine_default))
  shown <- paste(utils::capture.output(print(ps)), collapse = "\n")
  expect_match(shown, "divided by the walk scale of spl(x)", fixed = TRUE)
  expect_no_match(shown, "used by no slot", fixed = TRUE)
  vc <- summary(fit)$varcomp
  expect_match(vc$prior[vc$component == "sd_x"], "half_normal", fixed = TRUE)
})

test_that("the spline search starts where the units of x put it", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  # INLA's own start, 4, for a walk scale of 1, whatever the prior.
  expect_equal(.fb_inla_spline_start(list(meta = list(walk_scale = 1))), 4)
  expect_equal(
    .fb_inla_spline_start(list(meta = list(walk_scale = 10))),
    4 + 2 * log(10)
  )
  expect_null(.fb_inla_spline_start(list(meta = list(family = "half_normal"))))

  # From INLA's own start of 4 the search on these data ended far from the
  # mode with x in units 1/120 of the original: the SD came out about 4,000
  # times the one in the original units.
  d <- .spl_data(seed = 2)
  sd_unit <- vapply(
    c(1 / 120, 1),
    function(k) {
      dk <- d
      dk$x <- k * d$x
      .spl_sd_median(.spl_fit(dk, fixed = y ~ 1)) * k^1.5
    },
    numeric(1)
  )
  expect_lt(max(sd_unit) / min(sd_unit) - 1, 0.01)
})

test_that("the default spline prior follows the units of x on a log link", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .spl_data()
  sd_unit <- vapply(
    c(1 / 120, 1, 10, 100),
    function(k) {
      dk <- d
      dk$x <- k * d$x
      fit <- .spl_fit(dk, fixed = cnt ~ 1, family = "poisson")
      .spl_sd_median(fit) * k^1.5
    },
    numeric(1)
  )
  expect_lt(max(sd_unit) / min(sd_unit) - 1, 0.01)
})

test_that("a stated smooth() prior is used as written", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .spl_data()
  fit <- .spl_fit(
    d,
    fixed = y ~ 1,
    prior = fb_prior(
      sigma ~ half_normal(1),
      smooth("x") ~ half_normal(2)
    )
  )
  ps <- prior_summary(fit)
  expect_length(ps$spline_scale, 0L)
  slot <- ps$slots[ps$slots$structure %in% "spline", ]
  # The fit runs on y / sd(y), so the stated scale arrives divided by sd(y).
  sent <- as.numeric(sub(".*s=([0-9.e+-]+);.*", "\\1", slot$readback))
  expect_equal(sent, 2 / stats::sd(d$y), tolerance = 1e-8)
})

test_that("a weakly identified spline SD says a straight curve proves nothing", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  set.seed(4)
  d <- data.frame(x = rep(1:6, 4))
  d$y <- 2 + 0.5 * d$x + stats::rnorm(nrow(d))
  msgs <- character(0)
  withCallingHandlers(
    flexybayes(
      y ~ 1,
      random = ~ spl(x),
      data = d,
      backend = "inla",
      verbose = FALSE
    ),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  weak <- msgs[grepl("weakly identified", msgs, fixed = TRUE)]
  expect_length(weak, 1L)
  expect_match(weak, "sd_x", fixed = TRUE)
  expect_match(weak, "a straight fitted curve is not evidence", fixed = TRUE)
})

test_that("the boundary check reads a spline SD on the scale of the response", {
  x <- seq(0, 0.05, 0.01)
  object <- list(
    fb = list(
      response = "y",
      random_terms = list(list(type = "spline", var = "x"))
    ),
    data = data.frame(x = x, y = seq_along(x)),
    extras = list(
      variance_comps = data.frame(
        component = c("sigma", "sd_x"),
        estimate = c(1, 1),
        q97.5 = c(1.2, 2)
      )
    )
  )
  # 2 times the walk scale of these x values is far below the residual SD.
  reason <- .fb_boundary_collapse_reasons(object)
  expect_length(reason, 1L)
  expect_match(reason, "times the walk scale of its covariate", fixed = TRUE)
  # The same bound with x in units 100 times smaller is not.
  object$data$x <- 100 * x
  expect_length(.fb_boundary_collapse_reasons(object), 0L)
})

test_that("close x values of a spline merge into the next lower value", {
  x <- c(0, 1, 2, 2 + 1e-4, 3, NA, 4)
  m <- .fb_spline_merge_close(x)
  expect_identical(m$x, c(0, 1, 2, 2, 3, NA, 4))
  expect_identical(m$from, 2 + 1e-4)
  expect_identical(m$to, 2)
  # A run of close values goes to the run's first value.
  m <- .fb_spline_merge_close(c(0, 1, 2, 2 + 1e-4, 2 + 2e-4, 3, 4))
  expect_identical(m$x, c(0, 1, 2, 2, 2, 3, 4))
  # At the mark and above nothing moves.
  x <- c(0, 1, 2, 2 + 0.004, 3, 4)
  expect_identical(.fb_spline_merge_close(x)$x, x)
  expect_length(.fb_spline_merge_close(x)$from, 0L)
  # After the merge no spacing is below the mark.
  set.seed(4)
  x <- stats::runif(200, 0, 10)
  s <- sort(unique(.fb_spline_merge_close(x)$x))
  expect_gte(
    min(diff(s)) / (diff(range(s)) / (length(s) - 1)),
    .FB_SPLINE_MERGE_RATIO
  )
})

test_that("a spline fit with a close pair is the fit with the pair merged, and says so", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  d <- .spl_data()
  d$x[[21L]] <- d$x[[20L]] + 1e-4 * diff(range(d$x)) / 39
  merged <- d
  merged$x[[21L]] <- d$x[[20L]]
  expect_message(
    fit <- .spl_fit(d, fixed = cnt ~ 1, family = "poisson"),
    "fits 1 value of x at the next lower value",
    fixed = TRUE
  )
  expect_equal(nrow(fit$inla$summary.random$x), 39L)
  expect_identical(fit$data$x, merged$x)
  expect_no_message(
    fit_merged <- .spl_fit(merged, fixed = cnt ~ 1, family = "poisson"),
    message = "at the next lower value"
  )
  expect_equal(
    .spl_sd_median(fit),
    .spl_sd_median(fit_merged),
    tolerance = 0.01
  )
})

test_that("an ordinal fit keeps the merged x values in its data", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  set.seed(1)
  d <- data.frame(x = rep(seq(0, 4, 0.5), 20))
  d$s <- cut(
    sin(d$x) + stats::rlogis(nrow(d)),
    c(-Inf, -0.5, 0.8, Inf),
    labels = 1:3,
    ordered_result = TRUE
  )
  d$x[[1L]] <- 1e-5
  expect_message(
    fit <- .spl_fit(d, fixed = s ~ 1, family = "cumulative"),
    "at the next lower value",
    fixed = TRUE
  )
  expect_identical(sort(unique(fit$data$x)), fit$inla$summary.random$x$ID)
})

test_that("a spline on a column named sigma is refused under the default prior", {
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .spl_data()
  names(d)[[1L]] <- "sigma"
  for (family in c("gaussian", "poisson")) {
    expect_error(
      flexybayes(
        if (identical(family, "gaussian")) y ~ 1 else cnt ~ 1,
        random = ~ spl(sigma),
        data = d,
        family = family,
        backend = "inla",
        verbose = FALSE
      ),
      class = "flexybayes_refusal_prior_target_unsupported"
    )
  }
})

test_that("a clear hump is found at the first attempt, in any unit of x", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(
    flexyBayes.silence_default_prior_note = TRUE,
    flexyBayes.inla_threads = "1:1"
  )
  # From a start at the prior's scale INLA's first steps on these data went to
  # a flat curve: seed 4 was lost, seed 11 stopped with an engine error and
  # seed 2 was found by the restart alone. With x times 1e8 or 1e-8 the walk
  # scale stopped as computationally singular.
  for (case in list(c(4, 1), c(11, 1), c(2, 1), c(4, 1e8), c(4, 1e-8))) {
    set.seed(case[[1L]])
    d <- data.frame(
      f = factor(sample(c("a", "b"), 300L, TRUE)),
      x = sample(seq(-2, 2, length.out = 11L), 300L, TRUE)
    )
    hump <- 1.5 * exp(-d$x^2)
    d$y <- hump + 0.9 * (d$f == "b") + stats::rnorm(300L, 0, 1.8)
    d$x <- case[[2L]] * d$x
    fit <- .spl_fit(d, fixed = y ~ f)
    label <- paste("seed", case[[1L]], "with x times", case[[2L]])
    curve <- fit$inla$summary.random$x$mean
    expect_gt(diff(range(curve)), 0.75, label = label)
    expect_false(isTRUE(fit$num_check$restart_adopted), label = label)
  }
})

test_that("a stated spline prior starts the search where the units of x put it", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  d <- .spl_data()
  d$x <- 100 * d$x
  fit <- .spl_fit(
    d,
    fixed = cnt ~ 1,
    family = "poisson",
    prior = fb_prior(smooth("x") ~ half_normal(2))
  )
  sent <- paste(deparse(fit$inla$.args$formula), collapse = "")
  start <- as.numeric(sub(".*initial = ([0-9.e+-]+).*", "\\1", sent))
  expect_equal(start, 4 + 2 * log(.fb_spline_walk_scale(fit$data$x)))
})

test_that("a uniform bound is checked against the start that is used", {
  entry <- list(
    prior = "p",
    meta = list(family = "uniform", lower = 0, upper = 0.05)
  )
  # A log precision of 10 is inside the bound, and INLA's own 4 is not.
  expect_match(.inla_hyper_arg(entry, initial = 10), "initial = 10)")
  expect_match(.inla_hyper_arg(entry), "initial = 7.37")
})
