# helper-stan-bank.R, the bank-evaluation gate of the native Stan route:
# a program's REML log-likelihood at ASReml's banked variance parameters.
#
# A row of the gate is one entry of .sb_specs(): the model as the native
# route spells it, the data set, the banked ASReml fit it is read against,
# the parameter map from ASReml's components to the program's parameters,
# and the covariance V of the response written from ASReml's definition of
# the same model in dense R.
#
# At the banked components theta, with beta the GLS estimate under the dense
# V, the program's log density is evaluated with every latent parameter (the
# standardised effects z_i and the missing plots miss_i) integrated out. The
# log density is exactly quadratic in the latent block, so one Newton step
# from zero reaches its maximum and the integral is
#   log p(y | beta, theta) = lp* - log prior(beta, theta)
#                            + q / 2 log(2 pi) - 1 / 2 log|H|,
# with lp* the program's log density (no Jacobian) at the maximum, q the
# block's size and H the negative Hessian of the block, both from the
# program's own model methods. The REML log-likelihood in ASReml's
# convention, constants dropped, is then
#   log p(y | beta, theta) + N / 2 log(2 pi) - 1 / 2 log|X' V^-1 X|,
# the REML term computed in R from the dense V. The dense REML of the same
# theta, -1 / 2 (log|V| + log|X' V^-1 X| + y' P y), is reported beside it.

# Data sets ------------------------------------------------------------------

# The data of each banked fit, built as the bank built it, so the frames are
# the banked ones (the bank's evidence script checks each digest).
.sb_agridat <- function(name) {
  e <- new.env()
  utils::data(list = name, package = "agridat", envir = e)
  e[[name]]
}

.sb_besag <- function(n_env = NULL) {
  d <- .sb_agridat("besag.met")
  d$env <- factor(d$county)
  d$gen <- factor(d$gen)
  d$rep <- factor(d$rep)
  d <- d[!is.na(d$yield), ]
  if (!is.null(n_env)) {
    d <- d[d$env %in% levels(d$env)[seq_len(n_env)], ]
    d$env <- droplevels(d$env)
    d$gen <- droplevels(d$gen)
  }
  d <- d[order(d$env, d$gen), ]
  rownames(d) <- NULL
  d
}

.sb_frame <- function(name) {
  switch(
    name,
    john = list(d = .sb_agridat("john.alpha")),
    serp = {
      g <- .sb_agridat("gilmour.serpentine")
      g <- g[order(g$col, g$row), ]
      rownames(g) <- NULL
      g$colf <- factor(g$col)
      g$rowf <- factor(g$row)
      g$yield <- as.numeric(g$yield)
      list(d = g)
    },
    nin = {
      nin <- .sb_agridat("stroup.nin")
      nin$rep <- factor(ifelse(is.na(nin$rep), "F0", as.character(nin$rep)))
      nin$colf <- factor(nin$col)
      nin$rowf <- factor(nin$row)
      list(d = nin[order(nin$colf, nin$rowf), ])
    },
    d07 = list(d = .sb_besag(3L)),
    besag6 = list(d = .sb_besag()),
    dasilva4 = {
      d <- .sb_agridat("dasilva.maize")
      d <- d[order(d$env, d$gen), c("env", "gen", "rep", "yield")]
      rownames(d) <- NULL
      d <- droplevels(d[d$env %in% c("E1", "E2", "E3", "E4"), ])
      list(d = d[order(d$env, d$gen), ])
    },
    yan = {
      d <- .sb_agridat("yan.winterwheat")
      d$gen <- factor(d$gen)
      d$env <- factor(d$env)
      d <- d[order(d$env, d$gen), ]
      rownames(d) <- NULL
      list(d = d)
    },
    metsim = withr::with_seed(20261119L, {
      sd <- sqrt(c(1, 2, 1.5))
      R <- matrix(c(1, .6, .4, .6, 1, .5, .4, .5, 1), 3)
      G <- R * outer(sd, sd)
      lev <- c("E1", "E2", "E3")
      dimnames(G) <- list(lev, lev)
      ngm <- 60L
      gl <- sprintf("V%02d", seq_len(ngm))
      U <- matrix(stats::rnorm(ngm * 3L), ngm) %*% chol(G)
      dm <- expand.grid(
        rep = factor(1:2),
        gen = factor(gl, levels = gl),
        env = factor(lev, levels = lev)
      )[, c("env", "gen", "rep")]
      dm$yield <- c(E1 = 5, E2 = 6, E3 = 4)[as.character(dm$env)] +
        U[cbind(as.integer(dm$gen), as.integer(dm$env))] +
        stats::rnorm(nrow(dm), 0, sqrt(2))
      list(d = dm)
    }),
    vmsim = withr::with_seed(20261118L, {
      ng <- 100L
      lv <- sprintf("G%03d", seq_len(ng))
      M <- matrix(
        stats::rbinom(
          ng * 500L,
          2L,
          rep(stats::runif(500L, 0.1, 0.5), each = ng)
        ),
        ng
      )
      Mc <- sweep(M, 2, colMeans(M))
      K <- tcrossprod(Mc) /
        sum(apply(M, 2, function(x) {
          p <- mean(x) / 2
          2 * p * (1 - p)
        }))
      K <- K + diag(0.01, ng)
      dimnames(K) <- list(lv, lv)
      u <- drop(t(chol(K)) %*% stats::rnorm(ng))
      dv <- data.frame(
        gen = factor(rep(lv, 3L), levels = lv),
        rep = factor(rep(1:3, each = ng))
      )
      dv$yield <- 10 +
        u[as.integer(dv$gen)] +
        stats::rnorm(3L, 0, sqrt(0.2))[as.integer(dv$rep)] +
        stats::rnorm(nrow(dv))
      list(d = dv, K = K)
    }),
    vmsim2 = withr::with_seed(20261119L, {
      n_gen <- 80L
      n_mrk <- 400L
      p <- stats::runif(n_mrk, 0.1, 0.9)
      M <- sapply(p, function(pj) stats::rbinom(n_gen, 2L, pj))
      W <- sweep(M, 2L, 2 * p)
      K <- tcrossprod(W) / (2 * sum(p * (1 - p))) + diag(0.01, n_gen)
      lev <- sprintf("G%03d", seq_len(n_gen))
      dimnames(K) <- list(lev, lev)
      a <- drop(t(chol(K)) %*% stats::rnorm(n_gen))
      nad <- stats::rnorm(n_gen, sd = sqrt(0.3))
      d <- expand.grid(gen = factor(lev, levels = lev), rep = factor(1:2))
      r_eff <- stats::rnorm(2L, sd = sqrt(0.5))
      d$yield <- 10 +
        a[as.integer(d$gen)] +
        nad[as.integer(d$gen)] +
        r_eff[as.integer(d$rep)] +
        stats::rnorm(nrow(d))
      list(d = d, K = K)
    }),
    # Drawn from the banded model chol(env, 1), G = U D U' with every D
    # inside its range, for the bank of chol(f, k) (cairn 2026-11-22
    # chol-k-bank-gate-on-cholsim).
    cholsim = withr::with_seed(20261121L, {
      lev <- paste0("E", 1:5)
      n_gen <- 80L
      U <- diag(5L)
      U[cbind(2:5, 1:4)] <- c(0.7, -0.5, 0.6, 0.4)
      G <- U %*% diag(c(1, 0.6, 0.9, 0.5, 0.8)) %*% t(U)
      u <- matrix(stats::rnorm(n_gen * 5L), n_gen) %*% chol(G)
      gl <- sprintf("V%02d", seq_len(n_gen))
      d <- expand.grid(
        rep = factor(1:2),
        gen = factor(gl, levels = gl),
        env = factor(lev, levels = lev)
      )[, c("env", "gen", "rep")]
      d$yield <- c(5, 6, 4, 5.5, 4.5)[as.integer(d$env)] +
        u[cbind(as.integer(d$gen), as.integer(d$env))] +
        stats::rnorm(nrow(d), 0, sqrt(0.5))
      list(d = d)
    })
  )
}

# The analysis frame of a spec: the banked frame, a pasted factor for each
# A:B term (the native route lowers one iid factor; the model is the same),
# and the observed rows only, as na_action = "omit" leaves them.
.sb_analysis_frame <- function(frame, spec) {
  d <- frame$d
  for (nm in names(spec$paste)) {
    d[[nm]] <- interaction(
      d[spec$paste[[nm]]],
      drop = TRUE,
      sep = ":",
      lex.order = TRUE
    )
  }
  d[!is.na(d[[all.vars(spec$fixed)[[1L]]]]), , drop = FALSE]
}


# Dense covariance pieces, from ASReml's definitions ---------------------------

# One iid effect per level of f: the incidence product Z Z'.
.sb_iid <- function(f) {
  f <- as.character(f)
  1 * outer(f, f, "==")
}

# An outer covariance G among the levels of `outer` (its rows and columns
# named by those levels), by the identity on `inner`.
.sb_kron <- function(G, outer, inner) {
  o <- as.character(outer)
  G[o, o] * .sb_iid(inner)
}

# An AR1 x AR1 field: s_i s_j rho1^|a_i - a_j| rho2^|b_i - b_j|, with a and b
# each row's position among the levels of the first and second factor and s
# each row's scale.
.sb_ar1ar1 <- function(first, second, rho1, rho2, s) {
  a <- as.integer(first)
  b <- as.integer(second)
  outer(s, s) * rho1^abs(outer(a, a, "-")) * rho2^abs(outer(b, b, "-"))
}

# The us() covariance from ASReml's lower-triangle components
# `<prefix><Ei>:<Ej>`, its rows and columns in the order of `lev`.
.sb_us_G <- function(vc, prefix, lev) {
  w <- length(lev)
  G <- matrix(0, w, w, dimnames = list(lev, lev))
  for (i in seq_len(w)) {
    for (j in seq_len(i)) {
      G[i, j] <- G[j, i] <- vc[[paste0(prefix, lev[[i]], ":", lev[[j]])]]
    }
  }
  G
}

# The per-level components `<prefix><level><suffix>` in the order of `lev`.
.sb_per_level <- function(vc, prefix, lev, suffix = "") {
  unname(vapply(
    lev,
    function(l) vc[[paste0(prefix, l, suffix)]],
    numeric(1)
  ))
}


# The rows of the gate ---------------------------------------------------------

# Each spec: `row` (the row of the parity table), `spelling` (as written for ASReml), `data`,
# `fit` (the banked fit), `fixed`, `random`, `residual`, `paste` (factors
# pasted for A:B terms), `native(vc, d)` (the program's parameters by name)
# and `dense(vc, d)` (V). `vc` is the named vector of ASReml's components.
.sb_specs <- function() {
  gxe_dense <- function(G, extra = NULL) {
    function(vc, d) {
      V <- .sb_kron(G(vc, d), d$env, d$gen) + diag(vc[["units!R"]], nrow(d))
      if (!is.null(extra)) {
        V <- V + vc[[extra]] * .sb_iid(d$env_rep)
      }
      V
    }
  }
  sep_native <- function(rep_name, scale) {
    function(vc, d) {
      list(
        sd_1 = sqrt(vc[[rep_name]]),
        sd_2 = as.array(scale(vc, d)),
        rho_2 = as.array(vc[["colf:rowf!colf!cor"]]),
        rho2_2 = as.array(vc[["colf:rowf!rowf!cor"]])
      )
    }
  }
  sep_dense <- function(rep_name, scale) {
    function(vc, d) {
      s <- scale(vc, d)
      s <- if (length(s) == 1L) rep(s, nrow(d)) else s[as.integer(d$colf)]
      vc[[rep_name]] *
        .sb_iid(d$rep) +
        .sb_ar1ar1(
          d$colf,
          d$rowf,
          vc[["colf:rowf!colf!cor"]],
          vc[["colf:rowf!rowf!cor"]],
          s
        )
    }
  }
  # The field's SD: the residual scale R alone for the plain field, the
  # column variance with R fixed at 1 for ar1v(), and one variance per
  # column for ar1h().
  scale_plain <- function(vc, d) sqrt(vc[["colf:rowf!R"]])
  scale_ar1v <- function(vc, d) {
    sqrt(vc[["colf:rowf!R"]] * vc[["colf:rowf!colf!var"]])
  }
  scale_ar1h <- function(vc, d) {
    sqrt(
      vc[["colf:rowf!R"]] *
        .sb_per_level(vc, "colf:rowf!colf_", levels(d$colf))
    )
  }
  john <- function(rep_name, spelling, fit) {
    list(
      row = if (identical(rep_name, "rep")) "id" else "idv",
      spelling = spelling,
      data = "john",
      fit = fit,
      fixed = yield ~ gen,
      random = ~ id(rep) + rep_block,
      residual = NULL,
      paste = list(rep_block = c("rep", "block")),
      native = function(vc, d) {
        list(
          sigma = sqrt(vc[["units!R"]]),
          sd_1 = sqrt(vc[[rep_name]]),
          sd_2 = sqrt(vc[["rep:block"]])
        )
      },
      dense = function(vc, d) {
        vc[[rep_name]] *
          .sb_iid(d$rep) +
          vc[["rep:block"]] * .sb_iid(d$rep_block) +
          diag(vc[["units!R"]], nrow(d))
      }
    )
  }
  sep <- function(row, spelling, data, fit, residual, rep_name, scale) {
    list(
      row = row,
      spelling = spelling,
      data = data,
      fit = fit,
      fixed = yield ~ gen,
      random = ~ id(rep),
      residual = residual,
      paste = list(),
      native = sep_native(rep_name, scale),
      dense = sep_dense(rep_name, scale)
    )
  }
  gxe <- function(row, spelling, data, fit, random, native, G, env_rep) {
    list(
      row = row,
      spelling = spelling,
      data = data,
      fit = fit,
      fixed = yield ~ env,
      random = random,
      residual = NULL,
      paste = if (env_rep) list(env_rep = c("env", "rep")) else list(),
      native = function(vc, d) {
        out <- c(list(sigma = sqrt(vc[["units!R"]])), native(vc, d))
        if (env_rep) {
          out$sd_2 <- sqrt(vc[["env:rep"]])
        }
        out
      },
      dense = gxe_dense(G, if (env_rep) "env:rep")
    )
  }
  diag_G <- function(vc, d) {
    lev <- levels(d$env)
    G <- diag(.sb_per_level(vc, "env:gen!env_", lev), length(lev))
    dimnames(G) <- list(lev, lev)
    G
  }
  diag_native <- function(vc, d) {
    list(sd_1 = sqrt(.sb_per_level(vc, "env:gen!env_", levels(d$env))))
  }
  us_G <- function(vc, d) .sb_us_G(vc, "env:gen!env_", levels(d$env))
  us_native <- function(vc, d) {
    G <- us_G(vc, d)
    list(sd_1 = sqrt(diag(G)), Lcorr_1 = t(chol(stats::cov2cor(G))))
  }
  equi_G <- function(sd) {
    function(vc, d) {
      lev <- levels(d$env)
      s <- sd(vc, d)
      s <- if (length(s) == 1L) rep(s, length(lev)) else s
      rho <- vc[["env:gen!env!cor"]]
      C <- matrix(rho, length(lev), length(lev)) + diag(1 - rho, length(lev))
      G <- C * outer(s, s)
      dimnames(G) <- list(lev, lev)
      G
    }
  }
  cor_sd <- function(vc, d) sqrt(vc[["env:gen"]])
  corh_sd <- function(vc, d) {
    sqrt(.sb_per_level(vc, "env:gen!env_", levels(d$env)))
  }
  equi_native <- function(sd) {
    function(vc, d) list(sd_1 = sd(vc, d), rho_1 = vc[["env:gen!env!cor"]])
  }
  vm <- function(data, fit) {
    list(
      row = "vm+ide",
      spelling = "~ rep + vm(gen, Kinv) + ide(gen)",
      data = data,
      fit = fit,
      fixed = yield ~ 1,
      random = ~ rep + vm(gen, K) + ide(gen),
      residual = NULL,
      paste = list(),
      native = function(vc, d) {
        list(
          sigma = sqrt(vc[["units!R"]]),
          sd_1 = sqrt(vc[["rep"]]),
          sd_2 = sqrt(vc[["vm(gen, Kinv)"]]),
          sd_3 = sqrt(vc[["ide(gen)"]])
        )
      },
      dense = function(vc, d, K) {
        g <- as.character(d$gen)
        vc[["rep"]] *
          .sb_iid(d$rep) +
          vc[["vm(gen, Kinv)"]] * K[g, g] +
          vc[["ide(gen)"]] * .sb_iid(d$gen) +
          diag(vc[["units!R"]], nrow(d))
      }
    )
  }
  dsum_sigma <- function(vc, d) {
    sqrt(.sb_per_level(vc, "env_", levels(d$env), "!R"))
  }
  # chol(env, k):gen as ASReml reports it: the entries of U below the
  # diagonal (in its first k sub-diagonals, by row and then by column) and
  # D on the diagonal, both relative to the residual variance, so that
  # G = R U D U'.
  chol_band <- function(lev, k) {
    w <- length(lev)
    a <- unlist(lapply(2:w, function(i) rep(i, i - max(1L, i - k))))
    b <- unlist(lapply(2:w, function(i) seq(max(1L, i - k), i - 1L)))
    cbind(a, b)
  }
  chol_parts <- function(vc, d, k) {
    lev <- levels(d$env)
    pairs <- chol_band(lev, k)
    name <- function(a, b) paste0("env:gen!env_", lev[a], ":", lev[b])
    U <- diag(length(lev))
    U[pairs] <- vapply(
      seq_len(nrow(pairs)),
      function(i) {
        vc[[name(pairs[i, 1L], pairs[i, 2L])]]
      },
      numeric(1)
    )
    D <- vapply(seq_along(lev), function(a) vc[[name(a, a)]], numeric(1))
    list(lev = lev, U = U, D = D, band = U[pairs])
  }
  chol_G <- function(k) {
    function(vc, d) {
      p <- chol_parts(vc, d, k)
      G <- vc[["units!R"]] * p$U %*% diag(p$D) %*% t(p$U)
      dimnames(G) <- list(p$lev, p$lev)
      G
    }
  }
  chol_native <- function(k) {
    function(vc, d) {
      p <- chol_parts(vc, d, k)
      list(sd_1 = sqrt(vc[["units!R"]] * p$D), lband_1 = p$band)
    }
  }

  list(
    john(
      "rep",
      "yield ~ gen, ~ id(rep) + rep:block, units",
      "id_john"
    ),
    john(
      "rep!rep",
      "yield ~ gen, ~ idv(rep) + rep:block, units",
      "idv_john"
    ),
    sep(
      "id",
      "yield ~ gen, ~ id(rep), ~ ar1(colf):ar1(rowf)",
      "serp",
      "id_serp",
      ~ ar1(colf):ar1(rowf),
      "rep",
      scale_plain
    ),
    sep(
      "idv",
      "yield ~ gen, ~ idv(rep), ~ ar1(colf):ar1(rowf)",
      "serp",
      "idv_serp",
      ~ ar1(colf):ar1(rowf),
      "rep!rep",
      scale_plain
    ),
    sep(
      "ar1xar1_residual",
      "yield ~ gen, ~ id(rep), ~ ar1(colf):ar1(rowf)",
      "serp",
      "id_serp",
      ~ ar1(colf):ar1(rowf),
      "rep",
      scale_plain
    ),
    sep(
      "ar1xar1_residual",
      "yield ~ gen, ~ rep, ~ ar1(colf):ar1(rowf), at ar1v_nin",
      "nin",
      "ar1v_nin",
      ~ ar1(colf):ar1(rowf),
      "rep",
      scale_ar1v
    ),
    sep(
      "ar1v",
      "yield ~ gen, ~ rep, ~ ar1v(colf):ar1(rowf)",
      "serp",
      "ar1v_serp",
      ~ ar1v(colf):ar1(rowf),
      "rep",
      scale_ar1v
    ),
    sep(
      "ar1v",
      "yield ~ gen, ~ rep, ~ ar1v(colf):ar1(rowf)",
      "nin",
      "ar1v_nin",
      ~ ar1v(colf):ar1(rowf),
      "rep",
      scale_ar1v
    ),
    sep(
      "ar1h",
      "yield ~ gen, ~ rep, ~ ar1h(colf):ar1(rowf)",
      "serp",
      "ar1h_serp",
      ~ ar1h(colf):ar1(rowf),
      "rep",
      scale_ar1h
    ),
    sep(
      "ar1h",
      "yield ~ gen, ~ rep, ~ ar1h(colf):ar1(rowf)",
      "nin",
      "ar1h_nin",
      ~ ar1h(colf):ar1(rowf),
      "rep",
      scale_ar1h
    ),
    gxe(
      "idh",
      "yield ~ env, ~ idh(env):gen, units",
      "d07",
      "idh_d07",
      ~ idh(env):gen,
      diag_native,
      diag_G,
      FALSE
    ),
    gxe(
      "idh",
      "yield ~ env, ~ idh(env):gen + env:rep, units",
      "dasilva4",
      "idh_das4",
      ~ idh(env):gen + env_rep,
      diag_native,
      diag_G,
      TRUE
    ),
    gxe(
      "diag",
      "yield ~ env, ~ diag(env):gen, units",
      "besag6",
      "03_diag_gxe",
      ~ diag(env):gen,
      diag_native,
      diag_G,
      FALSE
    ),
    gxe(
      "diag",
      "yield ~ env, ~ diag(env):gen, units, at idh_d07",
      "d07",
      "idh_d07",
      ~ diag(env):gen,
      diag_native,
      diag_G,
      FALSE
    ),
    gxe(
      "at",
      "yield ~ env, ~ at(env):gen, units, at idh_d07",
      "d07",
      "idh_d07",
      ~ at(env):gen,
      diag_native,
      diag_G,
      FALSE
    ),
    gxe(
      "at",
      "yield ~ env, ~ at(env):gen + env:rep, units, at idh_das4",
      "dasilva4",
      "idh_das4",
      ~ at(env):gen + env_rep,
      diag_native,
      diag_G,
      TRUE
    ),
    gxe(
      "us",
      "yield ~ env, ~ us(env):gen + env:rep, units",
      "dasilva4",
      "us_das4",
      ~ us(env):gen + env_rep,
      us_native,
      us_G,
      TRUE
    ),
    gxe(
      "us",
      "yield ~ env, ~ us(env):gen, units",
      "metsim",
      "35_metsim_us",
      ~ us(env):gen,
      us_native,
      us_G,
      FALSE
    ),
    gxe(
      "us",
      "yield ~ env, ~ us(env):gen, units",
      "d07",
      "33_d07_us",
      ~ us(env):gen,
      us_native,
      us_G,
      FALSE
    ),
    gxe(
      "cor",
      "yield ~ env, ~ cor(env):gen, units",
      "d07",
      "cor_d07",
      ~ cor(env):gen,
      equi_native(cor_sd),
      equi_G(cor_sd),
      FALSE
    ),
    gxe(
      "cor",
      "yield ~ env, ~ cor(env):gen + env:rep, units",
      "dasilva4",
      "cor_das4",
      ~ cor(env):gen + env_rep,
      equi_native(cor_sd),
      equi_G(cor_sd),
      TRUE
    ),
    gxe(
      "corh",
      "yield ~ env, ~ corh(env):gen, units",
      "d07",
      "corh_d07",
      ~ corh(env):gen,
      equi_native(corh_sd),
      equi_G(corh_sd),
      FALSE
    ),
    gxe(
      "corh",
      "yield ~ env, ~ corh(env):gen + env:rep, units",
      "dasilva4",
      "corh_das4",
      ~ corh(env):gen + env_rep,
      equi_native(corh_sd),
      equi_G(corh_sd),
      TRUE
    ),
    # chol(f, k) on one simulated data set, at k = 1 and k = 2 (cairn
    # 2026-11-22 chol-k-bank-gate-on-cholsim): the real sets' banded REML
    # maximum needs a negative D, which the module cannot take.
    gxe(
      "chol(f,k)",
      "yield ~ env, ~ chol(env, 1):gen, units",
      "cholsim",
      "chol1_cholsim",
      ~ chol(env, 1):gen,
      chol_native(1L),
      chol_G(1L),
      FALSE
    ),
    gxe(
      "chol(f,k)",
      "yield ~ env, ~ chol(env, 2):gen, units",
      "cholsim",
      "chol2_cholsim",
      ~ chol(env, 2):gen,
      chol_native(2L),
      chol_G(2L),
      FALSE
    ),
    vm("vmsim", "vm_ide_vmsim"),
    vm("vmsim2", "vm_ide_vmsim2"),
    list(
      row = "dsum_units",
      spelling = "yield ~ env, ~ gen, ~ dsum(~ units | env)",
      data = "yan",
      fit = "04_dsum_residual",
      fixed = yield ~ env,
      random = ~gen,
      residual = ~ dsum(~ units | env),
      paste = list(),
      native = function(vc, d) {
        list(sigma = dsum_sigma(vc, d), sd_1 = sqrt(vc[["gen"]]))
      },
      dense = function(vc, d) {
        vc[["gen"]] *
          .sb_iid(d$gen) +
          diag(dsum_sigma(vc, d)[as.integer(d$env)]^2, nrow(d))
      }
    ),
    list(
      row = "dsum_units",
      spelling = "yield ~ env, ~ diag(env):gen, ~ dsum(~ units | env)",
      data = "besag6",
      fit = "05_combined_met",
      fixed = yield ~ env,
      random = ~ diag(env):gen,
      residual = ~ dsum(~ units | env),
      paste = list(),
      native = function(vc, d) {
        c(list(sigma = dsum_sigma(vc, d)), diag_native(vc, d))
      },
      dense = function(vc, d) {
        .sb_kron(diag_G(vc, d), d$env, d$gen) +
          diag(dsum_sigma(vc, d)[as.integer(d$env)]^2, nrow(d))
      }
    )
  )
}

# GLS beta, the REML term log|X'V^-1 X| and the dense REML log-likelihood
# (ASReml's convention, constants dropped) of one spec at the components vc,
# on the analysis frame d. X and y default to the fixed design of the spec.
.sb_dense_reml <- function(spec, vc, d, K = NULL, X = NULL, y = NULL) {
  if (is.null(X)) {
    design <- fb_fixed_design(spec$fixed, d)
    X <- matrix(design$X, nrow = nrow(design$X))
    y <- as.numeric(stats::model.response(design$frame))
  }
  V <- if (is.null(K)) spec$dense(vc, d) else spec$dense(vc, d, K)
  R <- chol(V)
  solve_v <- function(b) backsolve(R, forwardsolve(t(R), b))
  xvx <- crossprod(X, solve_v(X))
  ld_x <- 2 * sum(log(diag(chol(xvx))))
  beta <- drop(solve(xvx, crossprod(X, solve_v(y))))
  r <- y - drop(X %*% beta)
  list(
    beta = beta,
    ld_x = ld_x,
    reml_dense = -0.5 * (2 * sum(log(diag(R))) + ld_x + sum(r * solve_v(r)))
  )
}

# The key of a spec: row, data set and banked fit.
.sb_key <- function(spec) paste(spec$row, spec$data, spec$fit, sep = "/")


# The evaluation ---------------------------------------------------------------

# Inside a separate process (the model methods link CmdStan's TBB, as
# .fb_stan_log_density_child() explains): for each point, the latent block's
# Newton step, the program's log density at its maximum and the log
# determinant of its negative Hessian.
.sb_laplace_child <- function(fit, points) {
  private <- fit$.__enclos_env__$private
  hpp_code <- private$model_methods_env_$hpp_code_
  if (length(hpp_code)) {
    private$model_methods_env_ <- new.env()
    private$model_methods_env_$hpp_code_ <- hpp_code
  }
  fit$init_model_methods(hessian = TRUE)
  lapply(points, function(p) {
    u0 <- fit$unconstrain_variables(p$at_zero)
    u1 <- fit$unconstrain_variables(p$at_one)
    latent <- which(u0 != u1)
    h <- fit$hessian(u0, jacobian = FALSE)
    H <- -h$hessian[latent, latent, drop = FALSE]
    g <- h$grad_log_prob[latent]
    R <- chol(H)
    step <- backsolve(R, forwardsolve(t(R), g))
    u_star <- u0
    u_star[latent] <- u0[latent] + step
    list(
      q = length(latent),
      log_det = 2 * sum(log(diag(R))),
      lp_star = fit$log_prob(u_star, jacobian = FALSE),
      lp_predicted = h$log_prob + 0.5 * sum(g * step)
    )
  })
}
environment(.sb_laplace_child) <- baseenv()

# The native and dense REML log-likelihoods of one spec at one or more sets
# of ASReml components. `vcs` is a list of named component vectors, `maps`
# an optional list of native maps of the same length (a planted defect
# replaces the spec's own map). `in_session = TRUE` builds the model methods
# in this process, for a session that has loaded no other TBB.
.sb_evaluate <- function(spec, vcs, maps = NULL, in_session = FALSE) {
  frame <- .sb_frame(spec$data)
  d <- .sb_analysis_frame(frame, spec)
  known <- if (!is.null(frame$K)) list(K = frame$K) else list()
  ir <- fb_from_asreml(
    fixed = spec$fixed,
    random = spec$random,
    residual = spec$residual,
    data = d,
    known_matrices = known
  )
  ir <- .fb_stan_vm_fill(.fb_stan_cov_fill(ir, d), known)
  program <- .fb_emit_stan(ir)
  model <- .fb_stan_compile(program, model_methods = TRUE)
  sdata <- .fb_stan_data(ir, d, .fb_to_fixed_only_formula(ir))
  fit <- .fb_stan_sample(
    model,
    sdata,
    seed = 1L,
    chains = 1L,
    iter_warmup = 0L,
    iter_sampling = 1L,
    fixed_param = TRUE
  )
  pars <- model$variables()$parameters
  latent <- grep("^(z|miss)_[0-9]+$", names(pars), value = TRUE)
  slots <- .fb_stan_ir_prior_slots(ir)
  X <- sdata$X
  y <- sdata$y
  N <- length(y)

  # Dense REML, GLS beta and the REML term, per set of components --------------
  dense_parts <- lapply(vcs, function(vc) {
    .sb_dense_reml(spec, vc, d, frame$K, X, y)
  })

  # The program's points: beta, the mapped components, the latent block -------
  maps <- maps %||% rep(list(spec$native), length(vcs))
  thetas <- Map(function(map, vc) map(vc, d), maps, vcs)
  points <- Map(
    function(theta, dp) {
      at <- function(value) {
        p <- c(list(b = dp$beta), theta)
        for (nm in latent) {
          p[[nm]] <- rep(value, .sb_latent_size(fit, sdata, nm))
        }
        p
      }
      list(at_zero = at(0), at_one = at(1))
    },
    thetas,
    dense_parts
  )
  laplace <- if (in_session) {
    .sb_laplace_child(fit, points)
  } else {
    .fb_isolated_call(
      .sb_laplace_child,
      list(fit = fit, points = points),
      engine = "none",
      entry_point = ".sb_laplace_child()"
    )
  }

  Map(
    function(theta, dp, lp) {
      log_prior <- sum(vapply(
        slots$parameter,
        function(s) {
          value <- if (identical(s, "b")) dp$beta else theta[[s]]
          .fb_stan_reference_prior(ir, s, value)
        },
        numeric(1)
      ))
      log_lik <- lp$lp_star -
        log_prior +
        0.5 * lp$q * log(2 * pi) -
        0.5 * lp$log_det
      list(
        reml_native = log_lik + 0.5 * N * log(2 * pi) - 0.5 * dp$ld_x,
        reml_dense = dp$reml_dense,
        newton_gap = lp$lp_star - lp$lp_predicted,
        N = N,
        rank_X = ncol(X),
        q = lp$q
      )
    },
    thetas,
    dense_parts,
    laplace
  )
}

# The length of a latent parameter, read from the fixed-parameter run. A
# separable residual with no missing plot has an empty miss_i, which the run
# does not record; its length is the program's M_i.
.sb_latent_size <- function(fit, sdata, name) {
  sizes <- fit$metadata()$stan_variable_sizes[[name]]
  if (!is.null(sizes)) {
    return(prod(sizes))
  }
  m <- sdata[[sub("^miss_", "M_", name)]]
  if (startsWith(name, "miss_") && identical(as.integer(m), 0L)) {
    return(0L)
  }
  stop("No size recorded for ", name, ".", call. = FALSE)
}


# The planted defects ----------------------------------------------------------

# One wrong parameter map per map class (some classes on two rows), each
# replacing a spec's native map. The dense REML term is unchanged, so only
# the program's value moves, and the gate must see it.
.sb_plants <- function(specs) {
  by_key <- stats::setNames(specs, vapply(specs, .sb_key, ""))
  native_of <- function(key) by_key[[key]]$native
  rev_levels <- function(key, var) {
    function(vc, d) {
      d[[var]] <- factor(d[[var]], levels = rev(levels(d[[var]])))
      native_of(key)(vc, d)
    }
  }
  # The covariance of level i given to level w + 1 - i.
  us_reversed <- function(key) {
    function(vc, d) {
      G <- .sb_us_G(vc, "env:gen!env_", levels(d$env))
      G <- G[rev(seq_len(nrow(G))), rev(seq_len(nrow(G)))]
      out <- native_of(key)(vc, d)
      out$sd_1 <- sqrt(diag(G))
      out$Lcorr_1 <- t(chol(stats::cov2cor(G)))
      out
    }
  }
  replace <- function(key, fn) {
    function(vc, d) fn(native_of(key)(vc, d), vc)
  }
  list(
    list(
      key = "id/john/id_john",
      class = "SD: a variance passed where an SD is expected",
      map = replace("id/john/id_john", function(out, vc) {
        out$sd_2 <- vc[["rep:block"]]
        out
      })
    ),
    list(
      key = "vm+ide/vmsim2/vm_ide_vmsim2",
      class = "SD: the vm() and ide() variances swapped",
      map = replace("vm+ide/vmsim2/vm_ide_vmsim2", function(out, vc) {
        out[c("sd_2", "sd_3")] <- out[c("sd_3", "sd_2")]
        out
      })
    ),
    list(
      key = "us/dasilva4/us_das4",
      class = "us: the covariance read in the reverse level order",
      map = us_reversed("us/dasilva4/us_das4")
    ),
    list(
      key = "us/metsim/35_metsim_us",
      class = "us: the covariance read in the reverse level order",
      map = us_reversed("us/metsim/35_metsim_us")
    ),
    list(
      key = "corh/dasilva4/corh_das4",
      class = "equicorrelation: corh SDs in the reverse level order",
      map = rev_levels("corh/dasilva4/corh_das4", "env")
    ),
    list(
      key = "cor/dasilva4/cor_das4",
      class = "equicorrelation: the correlation passed as a covariance",
      map = replace("cor/dasilva4/cor_das4", function(out, vc) {
        out$rho_1 <- vc[["env:gen!env!cor"]] * vc[["env:gen"]]
        out
      })
    ),
    list(
      key = "idh/dasilva4/idh_das4",
      class = "diagonal: SDs in the reverse level order",
      map = rev_levels("idh/dasilva4/idh_das4", "env")
    ),
    list(
      key = "ar1v/serp/ar1v_serp",
      class = "separable: ar1v scale not fixed (R read as the field's scale)",
      map = replace("ar1v/serp/ar1v_serp", function(out, vc) {
        out$sd_2 <- as.array(sqrt(vc[["colf:rowf!R"]]))
        out
      })
    ),
    list(
      key = "ar1v/nin/ar1v_nin",
      class = "separable: ar1v scale not fixed (R read as the field's scale)",
      map = replace("ar1v/nin/ar1v_nin", function(out, vc) {
        out$sd_2 <- as.array(sqrt(vc[["colf:rowf!R"]]))
        out
      })
    ),
    list(
      key = "ar1xar1_residual/serp/id_serp",
      class = "separable: the two AR1 correlations on the wrong factors",
      map = replace("ar1xar1_residual/serp/id_serp", function(out, vc) {
        out[c("rho_2", "rho2_2")] <- out[c("rho2_2", "rho_2")]
        out
      })
    ),
    list(
      key = "ar1h/nin/ar1h_nin",
      class = "separable: ar1h SDs in the reverse column order",
      map = rev_levels("ar1h/nin/ar1h_nin", "colf")
    ),
    list(
      key = "dsum_units/yan/04_dsum_residual",
      class = "dsum: residual SDs in the reverse level order",
      map = rev_levels("dsum_units/yan/04_dsum_residual", "env")
    ),
    list(
      key = "chol(f,k)/cholsim/chol1_cholsim",
      class = "chol(f, k): D read as a variance, not relative to R",
      map = replace("chol(f,k)/cholsim/chol1_cholsim", function(out, vc) {
        out$sd_1 <- out$sd_1 / sqrt(vc[["units!R"]])
        out
      })
    ),
    list(
      key = "chol(f,k)/cholsim/chol2_cholsim",
      class = "chol(f, k): the band read in the reverse order",
      map = replace("chol(f,k)/cholsim/chol2_cholsim", function(out, vc) {
        out$lband_1 <- rev(out$lband_1)
        out
      })
    )
  )
}


# The referee rule: the rows read against a referee ----------------------------

# Five evaluations fail the pre-stated gate because ASReml's reported
# log-likelihood lies 4e-4 to 1e-3 below the REML value of its own banked
# parameters. The referee rule reads each of them against a referee,
# and only after the pre-stated test has failed:
#
# - us (three fits), route "referee", the rule's two conditions. With
#   tolerance 1e-4, (R1) the program at the referee's own REML solution gives
#   the referee's reported REML log-likelihood, and (R2) the program at
#   ASReml's banked parameters does not exceed the program at the referee's
#   solution by more than 1e-4. The program stays within 1e-8 of the dense
#   formula at both points. The referee is glmmTMB, and on d07, where
#   glmmTMB reaches no REML solution, the dense oracle's own optimum.
# - ar1h (two fits), route "dense_oracle": no second program fits this row.
#   It is accepted as a dense-oracle deviation, weaker evidence than a
#   second program: the program equals the dense formula within 1e-8 at
#   ASReml's parameters, and the dense REML maximised from ASReml's point is
#   at or above the value there.
#
# Each referee's solution is written in ASReml's component names, so the
# row's own parameter map and dense V read it. The values are transcribed at
# 17 significant digits from the points file of the bank evaluation,
# bank_eval_referee_points.tsv. Its script repeats the referee fits of
# bank_eval_referee.R with the same code: glmmTMB 1.1.14 under R 4.6.1 on
# dasilva4 and metsim, the optimum of the dense oracle (oracle_us.R) on d07, and the dense REML maximised in R from
# ASReml's point on the ar1h fits. Each `loglik` is the referee's reported
# REML log-likelihood in ASReml's convention, and equals the value at the
# line of bank_eval_referee.tsv given beside it to that file's 15 printed
# digits.
.sb_referees <- function() {
  list(
    `us/dasilva4/us_das4` = list(
      route = "referee",
      referee = "glmmTMB 1.1.14 REML",
      # Points file line 2, and bank_eval_referee.tsv line 4.
      loglik = -326.13359667134785,
      # Points file lines 3 to 14.
      vc = c(
        `env:gen!env_E1:E1` = 0.55827063378789843,
        `env:gen!env_E2:E1` = 0.24778150326873635,
        `env:gen!env_E2:E2` = 0.12053699333060625,
        `env:gen!env_E3:E1` = 0.20975807759817272,
        `env:gen!env_E3:E2` = 0.10232110877114071,
        `env:gen!env_E3:E3` = 0.1673313686552812,
        `env:gen!env_E4:E1` = 0.18443638540495311,
        `env:gen!env_E4:E2` = 0.16564143218625532,
        `env:gen!env_E4:E3` = 0.20684977165372398,
        `env:gen!env_E4:E4` = 0.77703991091219737,
        `units!R` = 0.74780702605307869,
        `env:rep` = 0.016247515197569663
      )
    ),
    `us/metsim/35_metsim_us` = list(
      route = "referee",
      referee = "glmmTMB 1.1.14 REML",
      # Points file line 15, and bank_eval_referee.tsv line 3.
      loglik = -367.65193558496827,
      # Points file lines 16 to 22.
      vc = c(
        `env:gen!env_E1:E1` = 0.69845868114187326,
        `env:gen!env_E2:E1` = 0.99145037875452957,
        `env:gen!env_E2:E2` = 1.4363190525277205,
        `env:gen!env_E3:E1` = 0.4649174900630772,
        `env:gen!env_E3:E2` = 0.78147654879283035,
        `env:gen!env_E3:E3` = 0.81931997216735819,
        `units!R` = 2.1578947534053481
      )
    ),
    `us/d07/33_d07_us` = list(
      route = "referee",
      referee = "dense oracle optimum (glmmTMB reaches no REML solution on d07)",
      # Points file line 23, and bank_eval_referee.tsv line 5.
      loglik = -1957.6592229463286,
      # Points file lines 24 to 30.
      vc = c(
        `env:gen!env_C1:C1` = 23.115921752131491,
        `env:gen!env_C2:C1` = 30.863037066907221,
        `env:gen!env_C2:C2` = 41.206535789795325,
        `env:gen!env_C3:C1` = 39.742005544361518,
        `env:gen!env_C3:C2` = 53.061219162323368,
        `env:gen!env_C3:C3` = 68.326369228312132,
        `units!R` = 302.85283729152542
      )
    ),
    `ar1h/serp/ar1h_serp` = list(
      route = "dense_oracle",
      referee = "dense REML maximised from ASReml's point",
      # Points file line 31, and bank_eval_referee.tsv line 7.
      loglik = -1091.4952801371023,
      # Points file lines 32 to 50.
      vc = c(
        `rep` = 6.8827176410527147e-05,
        `colf:rowf!R` = 1,
        `colf:rowf!colf!cor` = 0.46058218555826824,
        `colf:rowf!colf_1` = 12794.233903922888,
        `colf:rowf!colf_2` = 41105.722952281889,
        `colf:rowf!colf_3` = 6929.4076242639985,
        `colf:rowf!colf_4` = 21094.799829762105,
        `colf:rowf!colf_5` = 17033.284264673272,
        `colf:rowf!colf_6` = 35819.241667428556,
        `colf:rowf!colf_7` = 26751.943180741477,
        `colf:rowf!colf_8` = 20609.259417109835,
        `colf:rowf!colf_9` = 10816.922755855974,
        `colf:rowf!colf_10` = 20963.268390558151,
        `colf:rowf!colf_11` = 7964.5724110835263,
        `colf:rowf!colf_12` = 5270.725329653872,
        `colf:rowf!colf_13` = 22268.284706831819,
        `colf:rowf!colf_14` = 10486.199630936735,
        `colf:rowf!colf_15` = 31626.804986008614,
        `colf:rowf!rowf!cor` = 0.89872518546568014
      )
    ),
    `ar1h/nin/ar1h_nin` = list(
      route = "dense_oracle",
      referee = "dense REML maximised from ASReml's point",
      # Points file line 51, and bank_eval_referee.tsv line 8.
      loglik = -378.17703703860462,
      # Points file lines 52 to 77.
      vc = c(
        `rep` = 2.5001535145074037e-13,
        `colf:rowf!R` = 1,
        `colf:rowf!colf!cor` = 0.66267166234104291,
        `colf:rowf!colf_1` = 59.842699306511847,
        `colf:rowf!colf_2` = 76.842152557403736,
        `colf:rowf!colf_3` = 82.258186129587855,
        `colf:rowf!colf_4` = 111.79084894191281,
        `colf:rowf!colf_5` = 66.60430678100019,
        `colf:rowf!colf_6` = 35.021305562749653,
        `colf:rowf!colf_7` = 71.213014924886068,
        `colf:rowf!colf_8` = 25.425716915549838,
        `colf:rowf!colf_9` = 35.220520740316204,
        `colf:rowf!colf_10` = 0.51779787253192322,
        `colf:rowf!colf_11` = 24.061041335364092,
        `colf:rowf!colf_12` = 16.355137705802843,
        `colf:rowf!colf_13` = 35.18313322297098,
        `colf:rowf!colf_14` = 72.442019631541783,
        `colf:rowf!colf_15` = 32.059800392518788,
        `colf:rowf!colf_16` = 17.545403186730024,
        `colf:rowf!colf_17` = 29.937643147317839,
        `colf:rowf!colf_18` = 87.62461649541261,
        `colf:rowf!colf_19` = 44.616321775722859,
        `colf:rowf!colf_20` = 46.311007913116811,
        `colf:rowf!colf_21` = 12.836998250240066,
        `colf:rowf!colf_22` = 41.594660621830606,
        `colf:rowf!rowf!cor` = 0.47236609028243237
      )
    )
  )
}

# The verdict of one evaluation. `r` holds the row (`row`, `data`, `fit`),
# ASReml's `loglik`, `main` (the program and the dense formula at ASReml's
# parameters) and, on the referee route, `referee` (both at the referee's
# solution). `ref` is the row's entry of .sb_referees(), NULL for a row the
# ruling does not cover. `native_minus_dense` is the largest absolute
# difference between the program and the dense formula at the points read.
.sb_verdict <- function(r, ref = NULL, tol = 1e-4) {
  main <- r$main
  pre_stated <- abs(main$reml_native - r$loglik) <= tol
  out <- data.frame(
    row = r$row,
    data = r$data,
    fit = r$fit,
    loglik_asreml = r$loglik,
    reml_native = main$reml_native,
    native_minus_asreml = main$reml_native - r$loglik,
    pre_stated = pre_stated,
    evidence = "pre-stated gate",
    referee = "",
    loglik_referee = NA_real_,
    native_at_referee = NA_real_,
    r1_gap = NA_real_,
    excess_over_referee = NA_real_,
    native_minus_dense = abs(main$reml_native - main$reml_dense),
    verdict = if (pre_stated) "PASS" else "FAIL"
  )
  if (pre_stated || is.null(ref)) {
    return(out)
  }
  out$referee <- ref$referee
  out$loglik_referee <- ref$loglik
  if (identical(ref$route, "referee")) {
    at_ref <- r$referee
    out$evidence <- "referee conditions R1 and R2"
    out$native_at_referee <- at_ref$reml_native
    out$r1_gap <- ref$loglik - at_ref$reml_native
    out$excess_over_referee <- main$reml_native - at_ref$reml_native
    out$native_minus_dense <- max(
      out$native_minus_dense,
      abs(at_ref$reml_native - at_ref$reml_dense)
    )
    holds <- abs(out$r1_gap) <= tol &&
      out$excess_over_referee <= tol &&
      out$native_minus_dense <= 1e-8
  } else {
    out$evidence <- "dense-oracle deviation, weaker evidence: no second program"
    out$excess_over_referee <- main$reml_dense - ref$loglik
    holds <- out$native_minus_dense <= 1e-8 && out$excess_over_referee <= 0
  }
  out$verdict <- if (holds) "PASS" else "FAIL"
  out
}

# One planted defect per condition of the ruling, each a change to an
# evaluation `r` or its referee `ref` that the condition must fail on.
# `holds(v)` reads that condition alone from a verdict row.
.sb_referee_plants <- function() {
  list(
    list(
      route = "referee",
      class = "R1: the program at the referee's solution shifted by 1e-3",
      apply = function(r, ref) {
        r$referee$reml_native <- r$referee$reml_native + 1e-3
        list(r = r, ref = ref)
      },
      holds = function(v) abs(v$r1_gap) <= 1e-4
    ),
    list(
      route = "referee",
      class = "R2: the referee's solution swapped for a point 1e-3 below ASReml's",
      apply = function(r, ref) {
        below <- r$main$reml_native - 1e-3
        r$referee$reml_native <- below
        r$referee$reml_dense <- below
        ref$loglik <- below
        list(r = r, ref = ref)
      },
      holds = function(v) v$excess_over_referee <= 1e-4
    ),
    list(
      route = "dense_oracle",
      class = "dense: the program at ASReml's parameters shifted by 1e-3",
      apply = function(r, ref) {
        r$main$reml_native <- r$main$reml_native + 1e-3
        list(r = r, ref = ref)
      },
      holds = function(v) v$native_minus_dense <= 1e-8
    ),
    list(
      route = "dense_oracle",
      class = "optimum: the dense optimum swapped for a point 1e-3 below ASReml's",
      apply = function(r, ref) {
        ref$loglik <- r$main$reml_dense - 1e-3
        list(r = r, ref = ref)
      },
      holds = function(v) v$excess_over_referee <= 0
    )
  )
}
