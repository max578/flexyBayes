# =============================================================================
# The restart probe.
#
# `mode.status == 0` and a finite marginal likelihood do not make a fit
# trustworthy. On `agridat::besag.met` with `random = ~ diag(env):gen`, 24
# fits across four prior settings returned no genetic variance in any
# environment on 19 of them and substantial variance on 5, and all 24
# passed that check. ASReml on
# the same rows returns 5.84 and 5.45 in two of six environments, stably.
#
# Restarting from a mode where the pinned components carry real variance
# finds a solution 65 to 154 marginal-log-likelihood units better.
#
# These tests pin the detector, its threshold, and that a healthy fit is
# neither flagged nor charged for the extra fit.
# =============================================================================

fake_hyper <- function(resid_prec, comp_precs, comp_low = NULL) {
  nm <- c(
    "Precision for the Gaussian observations",
    paste0("Precision for f", seq_along(comp_precs))
  )
  low <- c(
    resid_prec * 0.9,
    if (is.null(comp_low)) comp_precs * 0.9 else comp_low
  )
  m <- data.frame(
    mean = c(resid_prec, comp_precs),
    `0.025quant` = low,
    check.names = FALSE
  )
  rownames(m) <- nm
  m
}

test_that("a component pinned at zero variance is detected from the raw table", {
  # A component whose variance is below 1e-4 of the residual's (the 1% rule
  # on the SD scale, squared) counts as pinned.
  fit <- list(
    summary.hyperpar = fake_hyper(
      resid_prec = 0.0025, # residual variance 400
      comp_precs = c(1e10, 0.01) # first is pinned, second is healthy
    )
  )
  hit <- .fb_inla_collapsed_hyper(fit)
  expect_length(hit, 1L)
  expect_equal(hit, "Precision for f1")
})

test_that("a healthy fit yields no pinned components", {
  fit <- list(
    summary.hyperpar = fake_hyper(
      resid_prec = 0.0025,
      comp_precs = c(0.01, 0.02, 0.005)
    )
  )
  expect_equal(.fb_inla_collapsed_hyper(fit), character(0))
})

test_that("the detector reads the low end of the interval, not the mean", {
  # A component whose mean precision is enormous but whose interval reaches
  # a plausible variance is not pinned: the fit is uncertain, not collapsed.
  fit <- list(
    summary.hyperpar = fake_hyper(
      resid_prec = 0.0025,
      comp_precs = c(1e10),
      comp_low = c(0.01)
    )
  )
  expect_equal(.fb_inla_collapsed_hyper(fit), character(0))
})

test_that("a spline is read in units of the response, whatever those of x", {
  # The same curve with x in units 1, 1/100 and 100 of the original: the walk
  # scale goes with x^1.5 and the precision with its square.
  for (unit in c(1, 0.01, 100)) {
    walk <- c(f1 = 0.4 * unit^1.5)
    at <- function(prec) {
      list(
        summary.hyperpar = fake_hyper(1, prec * walk[["f1"]]^2)
      )
    }
    expect_equal(.fb_inla_collapsed_hyper(at(1e5), walk), "Precision for f1")
    expect_equal(.fb_inla_collapsed_hyper(at(1e3), walk), character(0))
  }
  expect_equal(
    .fb_inla_spline_log_unit(
      c("Log precision for f1", "Precision for f1", "Precision for g"),
      c(f1 = 10)
    ),
    c(2 * log(10), 2 * log(10), 0)
  )
})

test_that("the probe does not run when nothing is pinned", {
  # The cost contract: a fit with no collapsed component pays for no extra
  # fit at all.
  expect_null(.fb_inla_restart_probe(list(), list(), character(0)))
})

test_that("a better restart is judged better only beyond the declared margin", {
  probe_at <- function(delta) {
    list(
      mlik_original = -100,
      mlik_restart = -100 + delta,
      delta = delta,
      collapsed = "Precision for f1"
    )
  }
  # The margin is two log units, the conventional positive-evidence step.
  expect_gt(.FB_RESTART_MLIK_MARGIN, 0)
  expect_equal(.FB_RESTART_MLIK_MARGIN, 2)
  txt <- .fb_restart_reason(probe_at(154.02))
  expect_match(txt, "restart from a different starting mode", fixed = TRUE)
  expect_match(txt, "154.02", fixed = TRUE)
  expect_match(txt, "not a property of the data", fixed = TRUE)
})

test_that("the reason names how many components were affected", {
  one <- .fb_restart_reason(list(
    mlik_original = -1,
    mlik_restart = -1,
    delta = 5,
    collapsed = "Precision for f1"
  ))
  many <- .fb_restart_reason(list(
    mlik_original = -1,
    mlik_restart = -1,
    delta = 5,
    collapsed = paste0("Precision for f", 1:6)
  ))
  expect_match(one, "the component ", fixed = TRUE)
  expect_match(many, "the 6 components ", fixed = TRUE)
})

test_that("a live fit that needed a restart returns the restarted fit", {
  skip_on_cran()
  # No skip_on_ci(): where INLA is installed, this live path runs.
  skip_if_not_installed("INLA")
  skip_if_not_installed("agridat")
  e <- new.env()
  utils::data("besag.met", package = "agridat", envir = e)
  d <- e$besag.met
  d$env <- factor(d$county)
  d$gen <- factor(d$gen)
  d <- d[!is.na(d$yield), ]
  d <- d[order(d$env, d$gen), ]
  rownames(d) <- NULL
  fit <- suppressMessages(suppressWarnings(flexybayes(
    yield ~ env,
    random = ~ diag(env):gen,
    data = d,
    backend = "inla",
    verbose = FALSE
  )))

  probe <- fit$num_check$restart_probe
  v <- summary(fit)$varcomp
  sigma <- v$estimate[v$component == "sigma"]
  gen <- v$estimate[startsWith(v$component, "sd_gen__")]
  pinned <- sum(gen < 0.01 * sigma)

  # The structure is bistable, so this asserts the invariant, not a
  # particular outcome. Whichever mode the first optimisation reached, the
  # fit that comes back must be the better one and must say whether it was
  # swapped.
  if (isTRUE(fit$num_check$restart_adopted)) {
    expect_false(is.null(probe))
    expect_true(isTRUE(probe$better))
    expect_gt(probe$delta, .FB_RESTART_MLIK_MARGIN)
    expect_true(nzchar(fit$num_check$restart_adopted_note))
    # The point of adopting: the components the first mode pinned at zero
    # are not pinned in the fit the user receives.
    expect_lt(pinned, length(gen))
  } else {
    # No adoption means the first mode was not beaten, so nothing was
    # silently swapped and the probe either did not run or found no better
    # solution.
    expect_true(is.null(probe) || !isTRUE(probe$better))
  }
})

test_that("the adopted fit is the restarted fit, not the original", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  skip_if_not_installed("agridat")
  e <- new.env()
  utils::data("besag.met", package = "agridat", envir = e)
  d <- e$besag.met
  d$env <- factor(d$county)
  d$gen <- factor(d$gen)
  d <- d[!is.na(d$yield), ]
  d <- d[order(d$env, d$gen), ]
  rownames(d) <- NULL
  fit <- suppressMessages(suppressWarnings(flexybayes(
    yield ~ env,
    random = ~ diag(env):gen,
    data = d,
    backend = "inla",
    verbose = FALSE
  )))
  probe <- fit$num_check$restart_probe
  skip_if(
    !isTRUE(fit$num_check$restart_adopted),
    "this run's first optimisation was not beaten"
  )
  # The returned object must carry the restart's marginal likelihood, not
  # the one it was shown to be worse than. Without this the adoption could
  # record itself while still handing back the original fit.
  expect_equal(fit$inla$mlik[1, 1], probe$mlik_restart, tolerance = 1e-8)
  expect_gt(fit$inla$mlik[1, 1], probe$mlik_original)
  # And the probe record must not smuggle a second copy of the fit into the
  # returned object.
  expect_null(probe$fit)
})

test_that("the restart of a spline starts in the units of x", {
  seen <- NULL
  testthat::local_mocked_bindings(
    .inla_call = function(args) {
      seen <<- args$control.mode$theta
      NULL
    }
  )
  fit <- list(
    mode = list(
      theta = c(
        "Log precision for the Gaussian observations" = 1,
        "Log precision for x" = 30,
        "Log precision for g" = 30
      )
    ),
    mlik = matrix(-1)
  )
  .fb_inla_restart_probe(
    fit,
    list(),
    c("Precision for x", "Precision for g"),
    c(x = 10)
  )
  expect_equal(seen, c(1, 3 + 2 * log(10), 3))
})

test_that("a fit hands the walk scale of its spline to the restart", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  set.seed(1L)
  d <- data.frame(x = rep(1:8, 5L) * 10)
  d$y <- sin(d$x / 15) + stats::rnorm(40L, sd = 0.2)
  detector <- NULL
  probe <- NULL
  testthat::local_mocked_bindings(
    .fb_inla_collapsed_hyper = function(fit, walk_scale = numeric(0)) {
      detector <<- walk_scale
      character(0)
    },
    .fb_inla_restart_probe = function(
      fit,
      inla_args,
      collapsed,
      walk_scale = numeric(0)
    ) {
      force(collapsed)
      probe <<- walk_scale
      NULL
    }
  )
  suppressMessages(suppressWarnings(flexybayes(
    y ~ 1,
    random = ~ spl(x),
    data = d,
    backend = "inla",
    verbose = FALSE
  )))
  expect_equal(detector, c(x = .fb_spline_walk_scale(d$x)))
  expect_equal(probe, detector)
})

test_that("the restart runs on a model without a spline", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  set.seed(2L)
  d <- data.frame(g = factor(rep(1:8, each = 5L)))
  d$y <- stats::rnorm(8L)[d$g] + stats::rnorm(40L, sd = 0.5)
  fit_it <- function() {
    suppressMessages(flexybayes(
      y ~ 1,
      random = ~g,
      data = d,
      backend = "inla",
      verbose = FALSE
    ))
  }
  # The detector itself reads the walk scale on every fit.
  expect_no_warning(fit_it(), message = "second start")
  detector <- .fb_inla_collapsed_hyper
  testthat::local_mocked_bindings(
    .fb_inla_collapsed_hyper = function(fit, walk_scale = numeric(0)) {
      detector(fit, walk_scale)
      "Precision for g"
    }
  )
  expect_no_warning(fit <- fit_it(), message = "second start")
  probe <- fit$num_check$restart_probe
  expect_true(is.finite(probe$mlik_original))
  expect_true(is.finite(probe$mlik_restart))
})

test_that("a restart check that stops is reported", {
  skip_on_cran()
  skip_if_not_installed("INLA")
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  testthat::local_mocked_bindings(
    .fb_inla_collapsed_hyper = function(fit, walk_scale) stop("planted")
  )
  set.seed(2L)
  d <- data.frame(y = stats::rnorm(20L))
  expect_warning(
    suppressMessages(flexybayes(
      y ~ 1,
      data = d,
      backend = "inla",
      verbose = FALSE
    )),
    "second start stopped (planted)",
    fixed = TRUE
  )
})
