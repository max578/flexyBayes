# Simulation-based calibration (SBC) of the native Stan nodes.
#
# The method is that of Talts et al. (2018, arXiv:1804.06788) with the rank
# conventions of Modrak et al. (2023, Bayesian Analysis,
# doi:10.1214/23-BA1404). For one IR and one fixed data design (the
# covariates and the grouping are held fixed), each simulation
#
# 1. draws every parameter from the prior the native program states, with
#    base R samplers, from the IR's prior-slot table
#    (.fb_stan_ir_prior_slots()); the program text is not read;
# 2. simulates a response from the generative model;
# 3. fits the native program, compiled once, to that response;
# 4. records the rank of each true value among thinned posterior draws.
#
# If the program and the sampler are right, each rank is uniform on
# 0, ..., L, where L is the number of thinned draws. A chi-square test on
# binned ranks checks that, per quantity, with a Bonferroni rule over the
# quantities of one run (PROTOCOL_2.5_sbc.md states the pass line).
#
# Each node of the model is simulated by its own node definition, found by
# name: the function sbc_node_<module id>() returns it. The fixed effects
# are the one part every program has, and the core draws them. A new
# covariance or family module is added by defining sbc_node_<id>() in its
# own helper file (helper-sbc-node-<id>.R); nothing here changes.
#
# A covariance node is a list with
#   simulate(ir, i, design, draw_prior) -> list(
#     values = named numeric, every quantity the node draws, under the
#              program's names ("sd_1", "u_1[3]", ...);
#     eta    = numeric of length N, the node's part of the linear predictor;
#     rank   = character, the names in `values` to rank)
#   eta_draws(ir, i, design, draws) -> a matrix, one row per row of
#     `draws` (a matrix whose columns carry the program's names) and N
#     columns, the node's part of the linear predictor at each draw.
# A family node is a list with
#   simulate(ir, design, eta, draw_prior) -> list(values, y, rank)
#   loglik(ir, design, y, eta, draws) -> one log likelihood per row of
#     `draws`, where `eta` holds one linear predictor per row.
# A covariance node whose module owns the likelihood (a marginal module,
# such as the separable residual) also carries
#   loglik(ir, i, design, y, eta, draws) -> one log likelihood per row of
#     `draws`, which replaces the family's;
# its simulate() returns as `eta` the residual it draws, and its eta_draws()
# returns zeros, since the program's linear predictor leaves it out.
# draw_prior(parameter, n = 1L) draws n values from the prior of the slot
# the program calls `parameter`. A node whose prior slots use a
# distribution the core has no sampler for adds `prior_samplers`, a named
# list of function(n, location, scale).
#
# Every simulation's ranks are appended to the run's ranks.tsv as soon as
# the fit ends, so an interrupted run leaves its evidence and resumes where
# it stopped.

# The node definition of one module id.
sbc_node <- function(id) {
  maker <- get0(paste0("sbc_node_", id), mode = "function")
  if (is.null(maker)) {
    stop(
      "No SBC simulator is defined for the native module '",
      id,
      "'. Define sbc_node_",
      id,
      "() in a helper file.",
      call. = FALSE
    )
  }
  maker()
}

# The base R samplers of the prior distributions the slot table names.
sbc_prior_samplers <- function() {
  list(
    normal = function(n, location, scale) stats::rnorm(n, location, scale),
    lognormal = function(n, location, scale) {
      stats::rlnorm(n, location, scale)
    },
    fb_half_normal = function(n, location, scale) {
      abs(stats::rnorm(n, 0, scale))
    },
    # The block priors' slots (E1 step 6). A half Student-t has location 0
    # and takes its degrees of freedom from the slot's `df`; gamma and
    # inv_gamma read `location` as the shape and `scale` as Stan's second
    # argument, the rate of the gamma.
    std_normal = function(n, location, scale) stats::rnorm(n),
    fb_half_student_t = function(n, location, scale, df) {
      abs(stats::rt(n, df)) * scale
    },
    beta = function(n, location, scale) stats::rbeta(n, location, scale),
    gamma = function(n, location, scale) {
      stats::rgamma(n, shape = location, rate = scale)
    },
    inv_gamma = function(n, location, scale) {
      1 / stats::rgamma(n, shape = location, rate = scale)
    }
  )
}

# The data design of a run: the analysis data, with any response column
# (it is replaced in every simulation), and the program data built from it.
sbc_design <- function(ir, data) {
  stan_data <- .fb_stan_data(ir, data, .fb_to_fixed_only_formula(ir))
  list(data = data, stan_data = stan_data, X = stan_data$X, N = stan_data$N)
}

# A run's configuration. `fixed_prior_sd` gives the fixed effects a
# normal(0, fixed_prior_sd) prior where the IR leaves them flat (the
# fb_prior() form): SBC needs a proper prior, so the core then adds that
# statement to the program, in the form the scalar-pair program states it,
# and draws the fixed effects from it.
sbc_config <- function(
  ir,
  data,
  fixed_prior_sd = NULL,
  chains = 3L,
  warmup = 500L,
  sampling = 330L,
  thin = 10L,
  adapt_delta = 0.95,
  bins = 10L,
  alpha = 0.01
) {
  design <- sbc_design(ir, data)
  slots <- .fb_stan_ir_prior_slots(ir)
  if (!is.null(fixed_prior_sd)) {
    stopifnot(identical(slots$distribution[slots$parameter == "b"], "flat"))
    slots$distribution[slots$parameter == "b"] <- "normal"
    slots$location[slots$parameter == "b"] <- 0
    slots$scale[slots$parameter == "b"] <- fixed_prior_sd
  }
  draws_kept <- chains * (sampling %/% thin)
  if ((draws_kept + 1L) %% bins != 0L) {
    stop(
      "The ",
      draws_kept + 1L,
      " possible ranks do not split into ",
      bins,
      " equal bins.",
      call. = FALSE
    )
  }
  list(
    ir = ir,
    design = design,
    slots = slots,
    fixed_prior_sd = fixed_prior_sd,
    chains = as.integer(chains),
    warmup = as.integer(warmup),
    sampling = as.integer(sampling),
    thin = as.integer(thin),
    adapt_delta = adapt_delta,
    draws_kept = as.integer(draws_kept),
    bins = as.integer(bins),
    alpha = alpha
  )
}

# The program a run fits: the emitted program, with the fixed-effect prior
# statement added when the configuration supplies one.
sbc_program <- function(config) {
  program <- as.character(.fb_emit_stan(config$ir))
  if (is.null(config$fixed_prior_sd)) {
    return(program)
  }
  stated <- config$ir
  stated$priors <- list(
    fixed_sd = config$fixed_prior_sd,
    vc_sd = 1,
    legacy = TRUE
  )
  line <- .fb_stan_prior_line(stated, "b")
  at <- which(startsWith(program, "  target += "))[[1L]]
  append(program, line, after = at - 1L)
}

# A planted prior defect: the program's prior statement on `parameter`
# with its scale multiplied by `factor`. Refuses when the statement is not
# found, so a planted run cannot silently fit the true program.
sbc_plant_scale <- function(program, parameter, factor) {
  pattern <- paste0(
    "^(  target \\+= [A-Za-z_]+_lpdf\\(",
    gsub("([][])", "\\\\\\1", parameter),
    " \\| (.*, )?)([0-9.eE+-]+)\\);$"
  )
  hit <- grep(pattern, program)
  if (length(hit) != 1L) {
    stop(
      "Found ",
      length(hit),
      " prior statements on ",
      parameter,
      "; expected one.",
      call. = FALSE
    )
  }
  scale <- as.numeric(sub(pattern, "\\3", program[[hit]]))
  program[[hit]] <- sub(
    pattern,
    paste0("\\1", format(scale * factor, digits = 15L), ");"),
    program[[hit]]
  )
  program
}

# One simulation from the prior: the true values, the ranked names and the
# response.
sbc_simulate <- function(config) {
  ir <- config$ir
  design <- config$design
  slots <- config$slots
  samplers <- sbc_prior_samplers()
  ids <- .fb_stan_term_module_ids(ir)
  nodes <- lapply(ids, sbc_node)
  family <- sbc_node(.fb_stan_lowering_plan(ir)$family)
  for (node in c(nodes, list(family))) {
    samplers[names(node$prior_samplers)] <- node$prior_samplers
  }
  draw_prior <- function(parameter, n = 1L) {
    s <- slots[slots$parameter == parameter, ]
    if (nrow(s) != 1L) {
      stop("No single prior slot named ", parameter, ".", call. = FALSE)
    }
    sampler <- samplers[[s$distribution]]
    if (is.null(sampler)) {
      stop(
        "No SBC sampler for the ",
        s$distribution,
        " prior on ",
        parameter,
        ".",
        call. = FALSE
      )
    }
    if ("df" %in% names(formals(sampler))) {
      return(sampler(n, s$location, s$scale, df = s$df))
    }
    sampler(n, s$location, s$scale)
  }

  # Fixed effects, the part every program has --------------------------------
  if (is.null(.fb_stan_block_design(ir, design$data))) {
    b <- draw_prior("b", design$stan_data$K)
    values <- stats::setNames(b, sprintf("b[%d]", seq_along(b)))
    rank <- names(values)
  } else {
    fixed <- sbc_block_fixed(ir, design, draw_prior)
    b <- fixed$b
    values <- fixed$values
    rank <- fixed$rank
    draw_prior <- fixed$draw_prior
  }
  eta <- drop(design$X %*% b)

  # Random terms, then the family ---------------------------------------------
  for (i in seq_along(nodes)) {
    s <- nodes[[i]]$simulate(ir, i, design, draw_prior)
    values <- c(values, s$values)
    rank <- c(rank, s$rank)
    eta <- eta + s$eta
  }
  f <- family$simulate(ir, design, eta, draw_prior)
  list(
    values = c(values, f$values),
    rank = c(rank, f$rank),
    y = f$y,
    nodes = nodes,
    family = family
  )
}

# The fixed part under block priors (E1 step 6). Written from the sources,
# as .fb_stan_reference_fixed() states them, not from the program text:
# each block's coefficient is its standardised coefficient times
# sigma / sd(x), so sigma is drawn first. ridge_reml() and group_ridge()
# scale a standard normal by the block's or the term's scale; the
# regularised horseshoe (Piironen and Vehtari 2017, eq. 2.8) is
# z * tau * lambda_tilde with tau = p0 / (D - p0) / sqrt(N) * (global
# scale) and c^2 = slab_scale^2 * (slab variable); r2d2m2() (Aguilar and
# Bürkner 2023; 2025, eq. 14) gives coefficient k the standardised SD
# sqrt(phi_k * R2 / (1 - R2)), and the shares after the block's set the
# random-term SDs sigma * sqrt(phi * R2 / (1 - R2) / C). C is taken from
# lme4's Z (sbc_scale_oracle()), never from the module the run checks.
#
# Returns `b`, the true values and ranked names of the fixed part, and a
# `draw_prior` that returns that same sigma, and each budget-set SD, when
# the family and the covariance nodes ask for them.
sbc_block_fixed <- function(ir, design, draw_prior) {
  bd <- .fb_stan_block_design(ir, design$data)
  X <- design$X
  sigma <- draw_prior("sigma")
  b <- numeric(ncol(X))
  b[bd$fix] <- draw_prior("b_fix", length(bd$fix))
  values <- numeric(0)
  rank <- character(0)
  set_sd <- list()
  for (j in seq_along(bd$blocks)) {
    block <- bd$blocks[[j]]
    a <- block$args
    n <- length(block$idx)
    at <- function(name) sprintf("%s_%d", name, j)
    z <- draw_prior(at("zb"), n)
    standardised <- switch(
      block$family,
      ridge_reml = {
        sb <- draw_prior(at("sb"))
        values[[at("sb")]] <- sb
        rank <- c(rank, at("sb"))
        z * sb
      },
      group_ridge = {
        sb <- draw_prior(at("sb"), max(block$group))
        named <- sprintf("%s[%d]", at("sb"), seq_along(sb))
        values[named] <- sb
        rank <- c(rank, named)
        z * sb[block$group]
      },
      horseshoe = {
        lambda <- draw_prior(at("hs_local"), n)
        global <- draw_prior(at("hs_global"))
        slab <- draw_prior(at("hs_slab"))
        tau <- a$p0 / (n - a$p0) / sqrt(design$N) * global
        c2 <- a$slab_scale^2 * slab
        named <- c(
          sprintf("%s[1]", at("hs_local")),
          at("hs_global"),
          at("hs_slab")
        )
        values[named] <- c(lambda[[1L]], global, slab)
        rank <- c(rank, named)
        z * tau * sqrt(c2 * lambda^2 / (c2 + tau^2 * lambda^2))
      },
      r2d2m2 = {
        C <- lapply(
          seq_along(ir$random_terms),
          function(i) sbc_scale_oracle(ir, i, design$data)
        )
        n_phi <- n + sum(lengths(C))
        phi <- if (identical(a$decomposition, "dirichlet")) {
          g <- draw_prior(at("r2d2_g"), n_phi)
          g / sum(g)
        } else {
          e <- exp(c(draw_prior(at("r2d2_zphi"), n_phi - 1L), 0))
          e / sum(e)
        }
        R2 <- draw_prior(at("r2d2_R2"))
        tau2 <- R2 / (1 - R2)
        start <- n
        for (i in seq_along(C)) {
          take <- start + seq_along(C[[i]])
          start <- start + length(C[[i]])
          set_sd[[sprintf("sd_%d", i)]] <- sigma *
            sqrt(phi[take] * tau2 / C[[i]])
        }
        values[[at("r2d2_R2")]] <- R2
        rank <- c(rank, at("r2d2_R2"))
        z * sqrt(phi[seq_len(n)] * tau2)
      }
    )
    b[block$idx] <- standardised *
      sigma /
      apply(X[, block$idx, drop = FALSE], 2L, stats::sd)
  }
  b_names <- sprintf("b[%d]", seq_along(b))
  list(
    b = b,
    values = c(stats::setNames(b, b_names), values),
    rank = c(b_names, rank),
    draw_prior = function(parameter, n = 1L) {
      if (identical(parameter, "sigma")) {
        stopifnot(n == 1L)
        return(sigma)
      }
      sd <- set_sd[[parameter]]
      if (!is.null(sd)) {
        stopifnot(length(sd) == n)
        return(sd)
      }
      draw_prior(parameter, n)
    }
  )
}

# The scaling constant C of random term i, per variance it carries: the
# mean over rows of the term's variance with that one unit variance
# switched on, the diagonal of Z G Z' averaged, with Z from lme4 and G
# built here (the 5e F2 pattern). An independent oracle for the modules'
# reference_scale(): id() is (1 | g) with G = I; diag(f):g and us(f):g are
# (0 + f | g), lme4 ordering Z by level of g and then of f, with
# G = I (x) E_aa for level a of f; vm(g, K) is (1 | g) with G = K, K
# supplied by the caller in the levels of g.
sbc_scale_oracle <- function(ir, i, frame, K = NULL) {
  term <- ir$random_terms[[i]]
  id <- .fb_stan_term_module_ids(ir)[[i]]
  frame$y_oracle_ <- seq_len(nrow(frame))
  zt_of <- function(bar) {
    lme4::lFormula(
      stats::as.formula(paste0("y_oracle_ ~ 1 + (", bar, ")")),
      data = frame,
      control = lme4::lmerControl(
        check.nobs.vs.nlev = "ignore",
        check.nobs.vs.nRE = "ignore",
        check.nlev.gtr.1 = "ignore"
      )
    )$reTrms$Zt
  }
  mean_var <- function(zt, G) {
    mean(Matrix::diag(Matrix::crossprod(zt, G %*% zt)))
  }
  switch(
    id,
    id = {
      zt <- zt_of(paste("1 |", term$var))
      mean_var(zt, diag(nrow(zt)))
    },
    vm = {
      zt <- zt_of(paste("1 |", term$var))
      g_levels <- levels(factor(frame[[term$var]]))
      mean_var(zt, K[g_levels, g_levels])
    },
    diag = ,
    us = {
      # Both IR types (at_simple, us_gxe) name f `outer` and g `inner`.
      f <- term$outer
      levels_f <- if (identical(id, "diag")) {
        term$outer_levels
      } else {
        term$stan_outer_levels
      }
      frame[[f]] <- factor(as.character(frame[[f]]), levels = levels_f)
      # lme4 would drop rows outside the kept levels, changing N.
      if (anyNA(frame[[f]])) {
        stop(
          "The scale oracle covers terms that keep every level of ",
          f,
          ".",
          call. = FALSE
        )
      }
      zt <- zt_of(paste0("0 + ", f, " | ", term$inner))
      nf <- nlevels(frame[[f]])
      vapply(
        seq_len(nf),
        function(a) {
          E <- matrix(0, nf, nf)
          E[a, a] <- 1
          mean_var(zt, kronecker(diag(nrow(zt) / nf), E))
        },
        numeric(1)
      )
    },
    stop("No scale oracle for the module '", id, "'.", call. = FALSE)
  )
}

# The linear predictor at each row of a matrix of parameter values.
sbc_eta <- function(config, nodes, draws) {
  X <- config$design$X
  b <- draws[, sprintf("b[%d]", seq_len(ncol(X))), drop = FALSE]
  eta <- b %*% t(X)
  for (i in seq_along(nodes)) {
    eta <- eta + nodes[[i]]$eta_draws(config$ir, i, config$design, draws)
  }
  eta
}

# The log likelihood of a simulation's model: a marginal node's, which owns
# the likelihood, or else the family's.
sbc_loglik <- function(sim) {
  for (i in seq_along(sim$nodes)) {
    node <- sim$nodes[[i]]
    if (!is.null(node$loglik)) {
      return(function(ir, design, y, eta, draws) {
        node$loglik(ir, i, design, y, eta, draws)
      })
    }
  }
  sim$family$loglik
}

# Fit one simulated response and rank its true values.
sbc_one <- function(config, model, sim, seed) {
  stan_data <- config$design$stan_data
  stan_data$y <- sim$y
  started <- proc.time()[["elapsed"]]
  # The sampler's informational messages during warmup are not kept; its
  # divergences, tree depths and ESS are recorded below.
  fit <- NULL
  suppressMessages(utils::capture.output(
    fit <- .fb_stan_sample(
      model,
      stan_data,
      seed = seed,
      chains = config$chains,
      iter_warmup = config$warmup,
      iter_sampling = config$sampling,
      adapt_delta = config$adapt_delta
    ),
    type = "output"
  ))
  seconds <- proc.time()[["elapsed"]] - started
  arr <- fit$draws(format = "draws_array")
  keep <- seq(config$thin, config$sampling, by = config$thin)
  thinned <- posterior::as_draws_matrix(arr[keep, , ])
  draws <- matrix(
    unclass(thinned),
    nrow = nrow(thinned),
    dimnames = list(NULL, posterior::variables(thinned))
  )
  truth <- matrix(
    sim$values,
    nrow = 1L,
    dimnames = list(NULL, names(sim$values))
  )

  # Ranks of the parameters, then of the log likelihood ----------------------
  ranks <- vapply(
    sim$rank,
    function(v) sum(draws[, v] < sim$values[[v]]),
    numeric(1)
  )
  design <- config$design
  loglik <- sbc_loglik(sim)
  ll_draws <- loglik(
    config$ir,
    design,
    sim$y,
    sbc_eta(config, sim$nodes, draws),
    draws
  )
  ll_true <- loglik(
    config$ir,
    design,
    sim$y,
    sbc_eta(config, sim$nodes, truth),
    truth
  )
  ranks <- c(ranks, loglik = sum(ll_draws < ll_true))

  sampler <- fit$diagnostic_summary(quiet = TRUE)
  ess <- vapply(
    sim$rank,
    function(v) posterior::ess_bulk(posterior::extract_variable_matrix(arr, v)),
    numeric(1)
  )
  c(
    ranks,
    seconds = seconds,
    divergent = sum(sampler$num_divergent),
    max_treedepth = sum(sampler$num_max_treedepth),
    min_ess_bulk = min(ess)
  )
}

# Run (or resume) S simulations, appending each one's ranks to
# <dir>/ranks.tsv as it finishes. `plant` is NULL for the true program or a
# function(program) returning the planted program. The same seeds give the
# same simulated datasets in the true run and in every planted run.
sbc_run <- function(
  config,
  S,
  dir,
  plant = NULL,
  seed = 20261119L,
  verbose = TRUE
) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  program <- sbc_program(config)
  if (!is.null(plant)) {
    planted <- plant(program)
    if (identical(planted, program)) {
      stop("The planted defect left the program unchanged.", call. = FALSE)
    }
    program <- planted
  }
  writeLines(program, file.path(dir, "program.stan"))
  model <- .fb_stan_compile(program)

  path <- file.path(dir, "ranks.tsv")
  done <- if (file.exists(path)) {
    utils::read.delim(path, check.names = FALSE)$sim
  } else {
    integer(0)
  }
  for (s in setdiff(seq_len(S), done)) {
    sim <- .fb_with_seed(seed + s, sbc_simulate(config))
    row <- sbc_one(config, model, sim, seed = seed + s)
    out <- data.frame(sim = s, seed = seed + s, t(row), check.names = FALSE)
    utils::write.table(
      out,
      path,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE,
      append = file.exists(path),
      col.names = !file.exists(path)
    )
    if (verbose) {
      cat(sprintf("sim %d of %d: %.1f s\n", s, S, row[["seconds"]]))
    }
  }
  utils::read.delim(path, check.names = FALSE)
}

# The quantities ranked in a ranks table.
sbc_quantities <- function(ranks) {
  setdiff(
    names(ranks),
    c("sim", "seed", "seconds", "divergent", "max_treedepth", "min_ess_bulk")
  )
}

# The chi-square uniformity test of each ranked quantity, with the pass
# line: the run is uniform when every p value is at least alpha / m, m the
# number of quantities (Bonferroni).
sbc_uniformity <- function(ranks, draws_kept, bins = 10L, alpha = 0.01) {
  quantities <- sbc_quantities(ranks)
  width <- (draws_kept + 1L) / bins
  m <- length(quantities)
  rows <- lapply(quantities, function(q) {
    bin <- floor(ranks[[q]] / width) + 1L
    observed <- tabulate(bin, nbins = bins)
    expected <- nrow(ranks) / bins
    statistic <- sum((observed - expected)^2 / expected)
    data.frame(
      quantity = q,
      S = nrow(ranks),
      chisq = statistic,
      df = bins - 1L,
      p_value = stats::pchisq(statistic, bins - 1L, lower.tail = FALSE),
      threshold = alpha / m,
      flagged = stats::pchisq(statistic, bins - 1L, lower.tail = FALSE) <
        alpha / m,
      counts = paste(observed, collapse = " "),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# Rank histograms (with the 99% band of a bin count under uniformity) and
# ECDF-difference plots, one pair per quantity, to a .png file.
sbc_plot <- function(ranks, draws_kept, file, title, bins = 10L) {
  quantities <- sbc_quantities(ranks)
  S <- nrow(ranks)
  grDevices::png(
    file,
    width = 300 * 2,
    height = 220 * length(quantities),
    res = 110
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(
    mfrow = c(length(quantities), 2L),
    mar = c(3, 3, 1.6, 0.5),
    mgp = c(1.8, 0.5, 0),
    oma = c(0, 0, 2, 0)
  )
  width <- (draws_kept + 1L) / bins
  band <- stats::qbinom(c(0.005, 0.995), S, 1 / bins)
  grid <- seq(0, 1, length.out = 101L)
  for (q in quantities) {
    counts <- tabulate(floor(ranks[[q]] / width) + 1L, nbins = bins)
    graphics::barplot(
      counts,
      ylim = c(0, max(counts, band[[2L]]) * 1.1),
      col = "grey75",
      border = "grey40",
      main = q,
      cex.main = 0.9,
      xlab = "rank bin",
      ylab = "count"
    )
    graphics::abline(h = band, lty = 2, col = "#1b7837")
    graphics::abline(h = S / bins, col = "#1b7837")
    u <- (ranks[[q]] + 0.5) / (draws_kept + 1L)
    ecdf_diff <- stats::ecdf(u)(grid) - grid
    half <- stats::qnorm(0.995) * sqrt(grid * (1 - grid) / S)
    graphics::plot(
      grid,
      ecdf_diff,
      type = "s",
      ylim = range(c(ecdf_diff, -half, half)),
      xlab = "fractional rank",
      ylab = "ECDF difference",
      main = q,
      cex.main = 0.9
    )
    graphics::lines(grid, half, lty = 2, col = "#1b7837")
    graphics::lines(grid, -half, lty = 2, col = "#1b7837")
    graphics::abline(h = 0, col = "grey50")
  }
  graphics::mtext(title, outer = TRUE, cex = 0.9)
  invisible(file)
}
