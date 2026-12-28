# Wrong numbers and stops of 0.21.2 repaired in 0.21.3 that no other file
# covers: the scale of emmeans and of classify tables, the contrasts a fit was
# made under, ordinal predictions, and what summary() and prior_summary() say.
# The reference is emmeans on glm() or lm(), or a value written out by hand.

r3_quiet <- function(...) {
  withr::with_options(
    list(flexyBayes.silence_default_prior_note = TRUE),
    suppressWarnings(suppressMessages(flexybayes(..., verbose = FALSE)))
  )
}

r3_counts <- function() {
  set.seed(3)
  d <- data.frame(g = gl(4, 15), b = gl(3, 5, 60))
  d$y <- stats::rpois(60, c(1, 2, 4, 6)[d$g])
  d
}

test_that("each link gives emmeans its inverse and the inverse's slope", {
  inverse <- list(
    probit_approx = function(x) 1 / (1 + exp(-(0.07056 * x^3 + 1.5976 * x))),
    softit = function(x) log(1 + exp(x)) / (1 + log(1 + exp(x))),
    softplus = function(x) log(1 + exp(x)),
    squareplus = function(x) (x + sqrt(x^2 + 4)) / 2,
    identity = function(x) x,
    log = exp
  )
  x <- c(0.3, 0.7, 1.1)
  for (link in names(inverse)) {
    f <- .fb_link_functions(link)
    by_hand <- inverse[[link]]
    expect_equal(f$linkinv(x), by_hand(x), label = link)
    expect_equal(
      as.numeric(f$mu.eta(x)),
      (by_hand(x + 1e-6) - by_hand(x - 1e-6)) / 2e-6,
      tolerance = 1e-7,
      label = link
    )
    # The probit approximation is inverted by the probit itself.
    expect_equal(
      f$linkfun(f$linkinv(x)),
      x,
      tolerance = if (link == "probit_approx") 1e-2 else 1e-9,
      label = link
    )
  }
})

test_that("emmeans gives the mean response of a count model, as on glm()", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  d <- r3_counts()
  fit <- r3_quiet(y ~ g, data = d, family = "poisson", backend = "inla")
  ref <- stats::glm(y ~ g, stats::poisson(), d)
  rates <- function(m) {
    as.data.frame(summary(emmeans::emmeans(m, ~g), type = "response"))$rate
  }
  ratios <- function(m) {
    s <- summary(pairs(emmeans::emmeans(m, ~g)), type = "response")
    as.data.frame(s)$ratio
  }
  expect_equal(rates(fit), rates(ref), tolerance = 0.03)
  expect_equal(ratios(fit), ratios(ref), tolerance = 0.05)

  # The classify table stays on the link scale and says so.
  tab <- predict(fit, classify = "g")
  expect_identical(attr(tab, "link"), "log")
  expect_equal(exp(tab$estimate), rates(fit), tolerance = 1e-6)
  shown <- paste(utils::capture.output(print(tab)), collapse = "\n")
  expect_match(shown, "Predicted values on the log scale: g", fixed = TRUE)
  expect_no_match(shown, "Predicted means", fixed = TRUE)
  shown <- paste(
    utils::capture.output(print(tab[, c("g", "estimate")])),
    collapse = "\n"
  )
  expect_no_match(shown, "Predicted means", fixed = TRUE)
})

test_that("a lognormal or hurdle gamma mean on brms is the mean of y", {
  skip_if_not_installed("brms")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  set.seed(5)
  d <- data.frame(t = gl(3, 20, labels = c("A", "B", "C")))
  d$l <- stats::rlnorm(60, c(0.5, 1, 1.2)[d$t], 0.6)
  d$h <- ifelse(rep(c(FALSE, TRUE, TRUE, TRUE), 15), d$l, 0)
  new <- data.frame(t = factor(c("A", "B", "C")))
  for (case in list(c("l", "lognormal"), c("h", "hurdle_gamma"))) {
    fit <- r3_quiet(
      stats::reformulate("t", case[[1L]]),
      data = d,
      family = case[[2L]],
      backend = "brms",
      chains = 2L,
      n_samples = 1000L,
      warmup = 500L,
      seed = 1L,
      mcmc_verbose = FALSE
    )
    tab <- as.data.frame(
      summary(emmeans::emmeans(fit, ~t), type = "response")
    )
    expect_equal(
      tab$response,
      as.numeric(predict(fit, newdata = new)),
      tolerance = 0.03,
      label = case[[2L]]
    )
    refusal <- tryCatch(
      predict(fit, classify = "t"),
      flexybayes_refusal = function(e) e
    )
    expect_identical(refusal$reason_code, "method_argument_not_supported")
  }
})

test_that("a fit is read under the contrasts it was made with", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  d <- r3_counts()
  d$z <- log(d$y + 1)
  withr::with_options(
    list(contrasts = c("contr.sum", "contr.poly")),
    {
      fit <- r3_quiet(z ~ g, data = d, backend = "inla")
      design <- stats::model.matrix(z ~ g, d)
      refit <- fb_refit(fit)
    }
  )
  means <- as.numeric(tapply(d$z, d$g, mean))
  first <- match(levels(d$g), d$g)
  withr::with_options(
    list(contrasts = c("contr.treatment", "contr.poly")),
    {
      expect_equal(
        as.numeric(predict(fit, newdata = d[first, ])),
        means,
        tolerance = 1e-3
      )
      expect_equal(
        as.data.frame(emmeans::emmeans(fit, ~g))$emmean,
        means,
        tolerance = 1e-3
      )
      expect_equal(unclass(model.matrix(fit)), unclass(design))
      expect_equal(
        coef(suppressMessages(fb_refit(fit))),
        coef(refit),
        tolerance = 1e-4
      )
      expect_identical(getOption("contrasts")[[1L]], "contr.treatment")
    }
  )
})

test_that("an ordinal model with no fixed effect predicts the shares", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  set.seed(9)
  d <- data.frame(
    s = factor(sample(3, 300, TRUE, c(0.2, 0.5, 0.3)), ordered = TRUE)
  )
  fit <- r3_quiet(s ~ 1, data = d, family = "cumulative", backend = "inla")
  share <- as.numeric(prop.table(table(d$s)))
  expect_equal(unname(predict(fit, seed = 1)[1L, ]), share, tolerance = 0.03)
  expect_equal(unname(fitted(fit, seed = 1)[1L, ]), share, tolerance = 0.03)
})

test_that("an ordinal prediction is NA where the data estimate nothing", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  d <- expand.grid(a = factor(1:2), b = factor(1:2), r = 1:40)
  d <- d[!(d$a == 2 & d$b == 2), ]
  set.seed(2)
  d$s <- factor(sample(1:3, nrow(d), TRUE), ordered = TRUE)
  fit <- r3_quiet(
    s ~ a * b,
    data = d,
    family = "cumulative",
    backend = "inla",
    fixed_alias = "drop"
  )
  p <- predict(fit, newdata = expand.grid(a = factor(1:2), b = factor(1:2)))
  expect_identical(
    unname(attr(p, "status")),
    c("Estimable", "Estimable", "Estimable", "Aliased")
  )
  expect_true(all(is.na(p[4L, ])))
  expect_false(anyNA(p[1:3, ]))
})

test_that("summary() works on an aggregated fit with no variance component", {
  skip_if_not_installed("INLA")
  skip_on_cran()
  d <- data.frame(t = gl(2, 50), y = rep(c(0L, 1L, 1L, 0L), 25))
  fit <- r3_quiet(y ~ t, data = d, family = "binomial", backend = "inla")
  expect_s3_class(fit, "flexybayes_aggregated")
  expect_identical(nrow(summary(fit)$varcomp), 0L)
})

test_that("summary() prints the prior the correlated slope ran under", {
  skip_if_not_installed("brms")
  skip_on_cran()
  set.seed(8)
  d <- data.frame(g = gl(8, 10), x = stats::runif(80, 0, 100))
  d$y <- 5 + stats::rnorm(8)[d$g] + 0.1 * d$x + stats::rnorm(80)
  fit <- r3_quiet(
    y ~ x + (x | g),
    data = d,
    backend = "brms",
    chains = 1L,
    n_samples = 200L,
    warmup = 200L,
    seed = 1L,
    mcmc_verbose = FALSE
  )
  v <- summary(fit)$varcomp
  scale_of <- function(component) {
    p <- v$prior[v$component == component]
    as.numeric(sub(".*scale=([0-9.eE+-]+)\\).*", "\\1", p))
  }
  expect_equal(scale_of("sd_g"), 5 * stats::sd(d$y), tolerance = 1e-6)
  expect_equal(
    scale_of("sd_g__x"),
    5 * stats::sd(d$y) / stats::sd(d$x),
    tolerance = 1e-6
  )
})

test_that("prior_summary() leaves out a coefficient with a prior of its own", {
  line <- function(named) {
    x <- list(
      scalars_supplied = c(fixed_sd = TRUE),
      fixed_sd_applied = 10,
      fixed_b_named = named
    )
    paste(
      utils::capture.output(.prior_summary_cat_fixed_line(x)),
      collapse = " "
    )
  }
  expect_match(line(character(0)), "every fixed effect, intercept included,")
  expect_match(line("g2"), "every fixed effect except `g2`")
  expect_no_match(line("(Intercept)"), "intercept included")
})

test_that("a streamed fit is read under the contrasts it was made with", {
  skip_if_not_installed("INLA")
  skip_if_not_installed("emmeans")
  skip_on_cran()
  d <- r3_counts()
  withr::with_options(
    list(contrasts = c("contr.sum", "contr.poly")),
    fit <- suppressMessages(flexybayes_stream(
      y ~ g,
      source = d,
      family = "poisson",
      verbose = FALSE
    ))
  )
  withr::with_options(
    list(contrasts = c("contr.helmert", "contr.poly")),
    expect_equal(
      as.data.frame(emmeans::emmeans(fit, ~g))$emmean,
      as.numeric(log(tapply(d$y, d$g, mean))),
      tolerance = 0.05
    )
  )
})

test_that("a pooled sigma is centred in the units of y on a log link", {
  skip_if_not_installed("brms")
  set.seed(5)
  d <- data.frame(f = gl(6, 8), v = gl(8, 1, 48))
  d$y <- 200 + stats::rnorm(48, 0, 30)
  centre <- function(link, kind, unit = 1) {
    d$y <- d$y * unit
    fb <- list(response = "y", family = "gaussian", link = link)
    .fb_pooled_location(fb, d, kind)
  }
  expect_equal(centre("log", "sigma"), log(stats::sd(d$y)))
  expect_equal(centre("identity", "sigma"), log(stats::sd(d$y)))
  expect_equal(
    centre("log", "sigma", 1 / 1000),
    centre("log", "sigma") - log(1000)
  )
  # The random-effect SDs stay on the link's scale, free of the unit.
  expect_equal(centre("log", "sd", 1 / 1000), centre("log", "sd"))
})
