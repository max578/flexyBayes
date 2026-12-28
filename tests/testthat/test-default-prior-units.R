# The default priors do not move with the unit of measurement: sigma of a
# Gaussian model takes 5 sd(y) on every link, and the slope's standard
# deviation under (x | g) is divided by sd(x) on brms as under (x || g).
# Each check runs at y and 1000 y, or at x and 1000 x.

du_data <- function() {
  set.seed(20261222)
  d <- data.frame(g = gl(6, 10), x = stats::rnorm(60))
  d$y <- exp(1 + 0.2 * d$x + stats::rnorm(6, 0, 0.3)[d$g]) +
    stats::rnorm(60, 0, 0.3)
  d$y1000 <- 1000 * d$y
  d$x1000 <- 1000 * d$x
  d
}

# The scale in the prior statement on `par` in a program, read from either
# route's spelling: brms's normal_lpdf(par | 0, s) or native's
# fb_half_normal_lpdf(par | s).
du_scale <- function(code, par) {
  lines <- strsplit(code, "\n", fixed = TRUE)[[1L]]
  pat <- paste0("_lpdf\\(", gsub("([][])", "\\\\\\1", par), " \\|")
  hit <- grep(pat, lines, value = TRUE)
  expect_length(hit, 1L)
  as.numeric(sub(".*[|,] *([0-9.eE+-]+)\\);?\\s*$", "\\1", hit))
}

du_code <- function(..., backend) {
  withr::local_options(flexyBayes.silence_default_prior_note = TRUE)
  flexybayes(..., backend = backend, return_code = TRUE, verbose = FALSE)
}


test_that("sigma's default is 5 sd(y) on every Gaussian link, the random SDs keep the link's scale", {
  d <- du_data()
  for (link in c("identity", "log", "logit")) {
    p <- .default_half_normal_prior(
      data = d,
      response = "y",
      family = "gaussian",
      link = link,
      random_groups = "g"
    )
    p1000 <- .default_half_normal_prior(
      data = d,
      response = "y1000",
      family = "gaussian",
      link = link,
      random_groups = "g"
    )
    sigma_of <- function(p) p$specs[[1L]]$spec$args$scale
    sd_of <- function(p) p$specs[[2L]]$spec$args$scale
    expect_equal(sigma_of(p), 5 * stats::sd(d$y), info = link)
    expect_equal(sigma_of(p1000), 5 * stats::sd(d$y1000), info = link)
    link_scale <- c(identity = 5 * stats::sd(d$y), log = 3, logit = 5)
    expect_equal(sd_of(p), link_scale[[link]], info = link)
    if (identical(link, "identity")) {
      expect_null(attr(p, "fb_prior_default_sigma_scale"))
    } else {
      expect_equal(sd_of(p1000), sd_of(p), info = link)
      expect_equal(attr(p, "fb_prior_default_sigma_scale"), sigma_of(p))
      expect_identical(
        attr(p, "fb_prior_default_sigma_basis"),
        "identity_sd_half_normal"
      )
    }
  }
})

test_that("families other than Gaussian keep one scale for sigma and the SDs", {
  d <- du_data()
  d$k <- stats::rpois(nrow(d), 3)
  p <- .default_half_normal_prior(
    data = d,
    response = "k",
    family = "poisson",
    random_groups = "g"
  )
  expect_equal(p$specs[[1L]]$spec$args$scale, 3)
  expect_null(attr(p, "fb_prior_default_sigma_scale"))
  ln <- .default_half_normal_prior(
    data = d,
    response = "y",
    family = "lognormal",
    random_groups = "g"
  )
  expect_equal(
    ln$specs[[1L]]$spec$args$scale,
    ln$specs[[2L]]$spec$args$scale
  )
  expect_null(attr(ln, "fb_prior_default_sigma_scale"))
})

test_that("sigma's default moves with y on both routes, on the log and logit links", {
  skip_if_not_installed("brms")
  d <- du_data()
  for (backend in "brms") {
    for (link in c("log", "logit")) {
      code <- du_code(
        y ~ x,
        random = ~g,
        data = d,
        family = "gaussian",
        link = link,
        backend = backend
      )
      code1000 <- du_code(
        y1000 ~ x,
        random = ~g,
        data = d,
        family = "gaussian",
        link = link,
        backend = backend
      )
      info <- paste(backend, link)
      expect_equal(
        du_scale(code, "sigma"),
        5 * stats::sd(d$y),
        tolerance = 1e-10,
        info = info
      )
      expect_equal(
        du_scale(code1000, "sigma"),
        5 * stats::sd(d$y1000),
        tolerance = 1e-10,
        info = info
      )
    }
  }
})

test_that("sigma's default is 5 sd(y) on the inverse link, not the scale of 1/y", {
  d <- du_data()
  for (link in c("inverse", "probit", "cloglog", "cauchit")) {
    for (resp in c("y", "y1000")) {
      got <- .default_sigma_scale(d, resp, "gaussian", link)$scale
      expect_equal(got, 5 * stats::sd(d[[resp]]), info = paste(link, resp))
    }
  }
  got <- .default_sigma_scale(d, "y", stats::gaussian(link = "inverse"))$scale
  expect_equal(got, 5 * stats::sd(d$y))
})

test_that("the slope's default under (x | g) is divided by sd(x) on brms, as under (x || g)", {
  skip_if_not_installed("brms")
  d <- du_data()
  s <- 5 * stats::sd(d$y)
  for (xv in c("x", "x1000")) {
    for (bar in c("||", "|")) {
      f <- stats::as.formula(sprintf("y ~ %s + (%s %s g)", xv, xv, bar))
      for (backend in "brms") {
        code <- du_code(f, data = d, family = "gaussian", backend = backend)
        slope_par <- if (identical(backend, "brms")) "sd_1[2]" else "sd_slope_1"
        expect_equal(
          du_scale(code, slope_par),
          s / stats::sd(d[[xv]]),
          tolerance = 1e-10,
          info = paste(backend, xv, bar)
        )
      }
    }
  }
})

test_that("the fit-time note states sigma's scale where it is its own", {
  .emit_state_set("default_prior_note", FALSE)
  withr::defer(.emit_state_set("default_prior_note", FALSE))
  withr::local_options(flexyBayes.silence_default_prior_note = FALSE)
  expect_message(
    .default_prior_note_once(
      scale = 3,
      basis = "log_link_half_normal",
      sigma_scale = 6.5,
      sigma_basis = "identity_sd_half_normal"
    ),
    paste0(
      "residual standard deviation has a half_normal\\(scale = 6.5\\) ",
      "prior, in the units of the response, and each random-effect ",
      "standard deviation has a half_normal\\(scale = 3\\) prior, on the ",
      "log scale of the mean"
    )
  )
  .emit_state_set("default_prior_note", FALSE)
  expect_message(
    .default_prior_note_once(scale = 3, basis = "log_link_half_normal"),
    "the residual and each random-effect standard deviation have a"
  )
})

test_that("a random SD on another link takes the response's scale carried onto the link", {
  d <- du_data()
  d$k <- stats::rpois(nrow(d), 9)
  d$k10 <- 10L * d$k
  scale_of <- function(resp, family, link) {
    .default_half_normal_scale(d, resp, family, link)
  }
  carried <- function(resp, slope) 5 * stats::sd(d[[resp]]) * slope
  cases <- list(
    list("gaussian", "inverse", function(m) 1 / m^2),
    list("gamma", "identity", function(m) 1),
    list("gamma", "inverse", function(m) 1 / m^2),
    list("hurdle_gamma", "identity", function(m) 1)
  )
  for (cs in cases) {
    for (resp in c("y", "y1000")) {
      got <- scale_of(resp, cs[[1L]], cs[[2L]])
      info <- paste(cs[[1L]], cs[[2L]], resp)
      expect_identical(got$basis, "link_carried_half_normal", info = info)
      expect_equal(
        got$scale,
        carried(resp, cs[[3L]](mean(d[[resp]]))),
        info = info
      )
    }
  }
  # On 1/y a unit 1000 times smaller divides the scale by 1000.
  expect_equal(
    scale_of("y1000", "gamma", "inverse")$scale,
    scale_of("y", "gamma", "inverse")$scale / 1000
  )
  for (family in c("poisson", "negative_binomial")) {
    expect_equal(scale_of("k", family, "identity")$scale, carried("k", 1))
    expect_equal(
      scale_of("k10", family, "sqrt")$scale,
      carried("k10", 1 / (2 * sqrt(mean(d$k10))))
    )
    expect_equal(scale_of("k", family, "log")$scale, 3)
  }
  for (link in c("probit", "cloglog", "cauchit")) {
    got <- scale_of("y", "gaussian", link)
    expect_identical(got$basis, "bounded_link_half_normal", info = link)
    expect_equal(got$scale, 5, info = link)
  }
  expect_equal(scale_of("y", "gaussian", "logit")$scale, 5)
  expect_equal(scale_of("y", "gamma", "log")$scale, 3)
})

test_that("the carried scale reaches the random SD's prior on both routes", {
  skip_if_not_installed("brms")
  d <- du_data()
  for (backend in "brms") {
    for (resp in c("y", "y1000")) {
      for (link in c("identity", "inverse")) {
        code <- du_code(
          stats::reformulate("x", resp),
          random = ~g,
          data = d,
          family = "gamma",
          link = link,
          backend = backend
        )
        slope <- if (identical(link, "inverse")) 1 / mean(d[[resp]])^2 else 1
        expect_equal(
          du_scale(code, "sd_1"),
          5 * stats::sd(d[[resp]]) * slope,
          tolerance = 1e-10,
          info = paste(backend, resp, link)
        )
      }
    }
  }
})
