# inla_design_condition.R, covariates far from zero for their spread on INLA.
#
# The distance of a covariate is r = |mean| / SD on the rows with a response.
# Two faults grow with it, both without a message from INLA. Measured on INLA
# 26.08.07 against glm(), or the exact posterior under the same priors.
#
# 1. INLA can add a small ridge to the precision matrix, which limits the
#    standard deviation of the intercept and of every slope tied to it. Seen on
#    400 to 20,000 rows of yes/no data and of counts with means 2 to 500. It
#    came on in every fit to counts with mean 500, and seldom on small data.
#    Where it was on, the slope's SD was 1 / sqrt(1 + 2e-7 r^2) of the right
#    one: 0.99 at r = 300, 0.95 at 700, 0.91 at 1,000 and 0.74 at 2,000. In some
#    of those fits the slope itself lost the square of that, 9% at 700 and 17%
#    at 1,000. Gaussian fits of `trt + x` on the identity link were right or
#    stopped.
# 2. A default prior acts where the covariate is zero. In `t * year` the prior
#    on a treatment contrast is a prior on the difference in year 0, and it
#    holds the slopes together, on Gaussian models too. A Gaussian `x * z` or
#    `x + I(x^2)` was right up to r = 700, because the default on a numeric
#    column is far wider there. A cumulative model has its threshold prior at
#    zero, so a plain covariate is enough.
#
# With `x + I(x^2)` the first fault comes much earlier. What counts is the
# distance of the origin from the data in the plane of both columns, which is
# r^2 / sqrt(2) for a normal covariate and 1.1 r^2 for an evenly spread one. On
# 400 counts with mean 500 and a normal covariate, fits were right at r = 35 and
# lost a third of the curvature at 37. A cubic in 20 to 29, at a distance of
# 819, was right with mean 100 and kept 43% of the cubic term with mean 500.

# The distance from which a model other than Gaussian with the identity link is
# refused. The slope has then lost 13% and its SD 7%, where the ridge is on.
.FB_INLA_FAR_REFUSE <- 850

# The distance from which the same models get a warning, a loss of 1% to 2%, and
# from which a covariate with its powers does (r between 16 and 21 for a
# square).
.FB_INLA_FAR_WARN <- 300

# The distance from which a covariate crossed with another term gets a warning.
# On 400 yes/no rows with four treatments the SD of a slope contrast was 0.97 of
# the one centred at 20, 0.85 at 50 and 0.31 at 300.
.FB_INLA_FAR_CROSSED <- 20

# The same for any covariate of a cumulative model with K categories, as
# (K - 1) times its distance: the prior acts once on each threshold. Two
# categories lose as much as three at the same distance, or less, and take
# their limits. The loss grows as the rows fall and as one category holds more
# of them (inst/KNOWN_ISSUES.md, item 38). Rows are not in the limit, because a
# covariate that varies only between blocks has far fewer values than rows.
.FB_INLA_FAR_CUMULATIVE <- 2

# (K - 1) times the distance from which a cumulative model is refused, a
# distance of 2 with three categories and 0.5 with nine. At 4 the slope kept
# 91% to 95% on 100 rows with categories of equal size, and 78% to 83% with 60%
# of the rows in the lowest one.
.FB_INLA_FAR_CUMULATIVE_REFUSE <- 4

#' The distance of the origin from a set of columns, in their own spread
#'
#' For one column `|mean| / SD`. For several, the Mahalanobis distance.
#'
#' @param columns A numeric matrix without missing values.
#' @returns A single number, 0 when no column varies.
#' @noRd
#' @keywords internal
.fb_origin_distance <- function(columns) {
  centre <- colMeans(columns)
  spread <- sqrt(colMeans(sweep(columns, 2L, centre)^2))
  # A column constant up to rounding is the aliasing check's (R/fixed_alias.R).
  varies <- is.finite(spread) & spread > .FB_FIXED_RANK_TOL * abs(centre)
  if (!any(varies)) {
    return(0)
  }
  centre <- centre[varies] / spread[varies]
  if (length(centre) == 1L) {
    return(abs(centre[[1L]]))
  }
  unit <- scale(columns[, varies, drop = FALSE], scale = spread[varies])
  decomposition <- qr(unit / sqrt(nrow(unit)), tol = .FB_FIXED_RANK_TOL)
  kept <- seq_len(decomposition$rank)
  R <- qr.R(decomposition)[kept, kept, drop = FALSE]
  sqrt(sum(
    backsolve(R, centre[decomposition$pivot[kept]], transpose = TRUE)^2
  ))
}

#' The column that stands for a covariate itself among those that read it
#'
#' `I(rate - 3)` does, and `I((rate - 3)^2)` does not: only the first keeps the
#' covariate's order. Where several do, the one closest to a straight line in
#' the covariate is taken.
#'
#' @param columns A list of numeric matrices, one per term that reads it.
#' @param covariate The covariate's name.
#' @param data The data, and `where` the environment to look in after them.
#' @param rows The rows of the data the columns hold.
#' @returns `index`, the matrix in `columns` it is in, and `k`, its place
#'   there, or `NULL` when no column is known to keep the order.
#' @noRd
#' @keywords internal
.fb_own_column <- function(columns, covariate, data, where, rows) {
  value <- data[[covariate]] %||% get0(covariate, envir = where)
  if (!is.atomic(value) || length(value) != length(rows)) {
    return(NULL)
  }
  text <- is.character(value) || is.factor(value)
  readings <- if (text) {
    # Numbers held as text, then the order of the levels.
    list(
      suppressWarnings(as.numeric(as.character(value))),
      as.numeric(as.factor(value))
    )
  } else {
    list(as.numeric(value))
  }
  for (base in readings) {
    base <- base[rows]
    if (!all(is.finite(base)) || length(unique(base)) < 2L) {
      next
    }
    own <- NULL
    for (i in seq_along(columns)) {
      for (k in seq_len(ncol(columns[[i]]))) {
        column <- columns[[i]][, k]
        if (
          length(unique(column)) < 2L ||
            abs(stats::cor(rank(column), rank(base))) < 1 - 1e-8
        ) {
          next
        }
        line <- abs(stats::cor(column, base))
        if (is.null(own) || line > own$line + 1e-8) {
          own <- list(index = i, k = k, line = line)
        }
      }
    }
    if (!is.null(own)) {
      return(own)
    }
  }
  NULL
}

#' How far from the data a covariate's columns are zero together
#'
#' A prior at zero acts where every column of the covariate is zero. For
#' `I(x - 3) + I((x - 3)^2)` that is at `x` = 3, in the data. For
#' `I(x - 3) + I(x^2)` it is nowhere: where the first is zero the second is 9.
#' So each other column is read where the covariate's own column is zero, or
#' nearest to it in the data. It counts by the smaller of its value there and
#' its mean, both over its SD: a column with a mean of zero, as `poly(x, 2)`
#' gives, is not harmed wherever it is zero.
#'
#' @param columns A list of numeric matrices, one per term.
#' @param own The covariate's own column, from `.fb_own_column()`.
#' @param others Whether the other columns count.
#' @returns `judged`, the largest of the own column's `|mean| / SD` and what
#'   the other columns count, and `index` and `r`, the term it belongs to and
#'   that column's `|mean| / SD`.
#' @noRd
#' @keywords internal
.fb_joint_zero <- function(columns, own, others) {
  base <- columns[[own$index]][, own$k]
  r <- .fb_origin_distance(cbind(base))
  far <- list(judged = r, index = own$index, r = r)
  if (!others) {
    return(far)
  }
  first <- !duplicated(base)
  at <- min(max(0, min(base)), max(base))
  for (i in seq_along(columns)) {
    for (k in seq_len(ncol(columns[[i]]))) {
      column <- columns[[i]][, k]
      r <- .fb_origin_distance(cbind(column))
      if (r == 0 || (i == own$index && k == own$k)) {
        next
      }
      # Exact for a power up to the third.
      value <- if (sum(first) > 2L) {
        stats::spline(base[first], column[first], xout = at)$y
      } else {
        stats::approx(base[first], column[first], xout = at)$y
      }
      spread <- sqrt(mean((column - mean(column))^2))
      counts <- min(abs(value) / spread, r)
      if (counts > far$judged) {
        far <- list(judged = counts, index = i, r = r)
      }
    }
  }
  far
}

#' How far each numeric covariate of the fixed part is from zero
#'
#' A covariate and the calls that read it alone, such as `year` and
#' `I(year^2)`, are one entry. No design matrix is built.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @returns `NULL` when the fixed part has no numeric covariate. Otherwise a
#'   data frame with one row per covariate: `covariate`, `r`, its largest
#'   `|mean| / SD`, `own_r`, the same for the term shown to the user,
#'   `distance`, the same for its columns taken together, `powers`, whether `r`
#'   and `distance` differ. For a cumulative model `judged` is how far its
#'   columns are from being zero together, 0 for a product of covariates the
#'   model also has alone, `joint` the distance of all its columns taken
#'   together, and `curve` and `curve_r` the furthest term beside the
#'   covariate's own and its `|mean| / SD`. The list column
#'   `prior_terms` holds the terms whose default prior acts where a far
#'   covariate is zero, and `power_terms` those of a covariate with its powers.
#'   The attribute `factor_terms` names the terms without a numeric covariate.
#' @noRd
#' @keywords internal
.fb_covariate_distances <- function(fb, data) {
  if (!length(fb$fixed_terms) || !is.data.frame(data)) {
    return(NULL)
  }
  fixed <- .fb_checkable_fixed_formula(fb)
  frame <- stats::model.frame(
    fixed,
    data = data,
    na.action = stats::na.pass
  )
  design_terms <- stats::terms(frame)
  used <- attr(design_terms, "factors") > 0
  if (!length(used)) {
    return(NULL)
  }
  rows <- .fb_inla_default_rows(fb, data) & stats::complete.cases(frame)
  numeric_var <- vapply(
    frame,
    function(v) is.numeric(v) || inherits(v, c("Date", "POSIXt", "difftime")),
    logical(1)
  )
  if (sum(rows) < 2L || !any(numeric_var)) {
    return(NULL)
  }
  cumulative <- identical(.fb_ordinal_family(fb$family), "cumulative")
  labels <- attr(design_terms, "term.labels")
  calls <- as.list(attr(design_terms, "variables"))[-1L]
  # A numeric term that `fixed_alias = "drop"` leaves out of the fit.
  dropped <- labels %in%
    fb$fixed_alias$terms &
    colSums(used[!numeric_var, , drop = FALSE]) == 0
  used <- used[, !dropped, drop = FALSE]
  labels <- labels[!dropped]

  # The numeric part of each term, and the terms with the same one ----------
  numeric_part <- lapply(seq_along(labels), function(j) {
    which(used[, j] & numeric_var)
  })
  reads <- vapply(
    numeric_part,
    function(v) {
      if (!length(v)) {
        return(NA_character_)
      }
      data_columns <- if (length(v) == 1L) all.vars(calls[[v]])
      # A constant, as `m` in `I(x - m)`, is not a covariate.
      constant <- vapply(
        data_columns,
        function(name) {
          !name %in% names(data) &&
            length(get0(name, envir = environment(fixed))) == 1L
        },
        logical(1)
      )
      data_columns <- data_columns[!as.logical(constant)]
      if (length(data_columns) == 1L) {
        data_columns
      } else {
        paste(names(frame)[v], collapse = ":")
      }
    },
    character(1)
  )
  part_values <- function(v) {
    values <- lapply(frame[v], function(x) {
      x <- if (is.matrix(x)) unclass(x) else as.matrix(as.numeric(x))
      x[rows, , drop = FALSE]
    })
    if (length(v) > 1L && all(vapply(values, ncol, 1L) == 1L)) {
      return(Reduce(`*`, values))
    }
    do.call(cbind, unname(values))
  }

  # A product is zero wherever one of its covariates is, so where that one has
  # a term of its own the product adds no distance.
  alone <- unlist(numeric_part[lengths(numeric_part) == 1L])
  is_product <- function(v, value) {
    if (length(v) > 1L) {
      return(any(v %in% alone))
    }
    factors <- match(all.vars(calls[[v]]), names(frame))
    length(factors) > 1L &&
      all(factors %in% alone) &&
      ncol(value) == 1L &&
      isTRUE(all.equal(
        value[, 1L],
        part_values(factors)[, 1L],
        check.attributes = FALSE
      ))
  }

  found <- lapply(unique(reads[!is.na(reads)]), function(covariate) {
    own <- which(reads %in% covariate)
    parts <- unique(numeric_part[own])
    values <- lapply(parts, part_values)
    each <- vapply(
      values,
      function(x) {
        max(vapply(
          seq_len(ncol(x)),
          function(k) .fb_origin_distance(x[, k, drop = FALSE]),
          1
        ))
      },
      1
    )
    r <- max(each)
    # The covariate's own column, where the model has it beside its powers.
    plain <- which(vapply(
      parts,
      function(v) identical(names(frame)[v], covariate),
      logical(1)
    ))
    distance <- if (length(parts) > 1L) {
      .fb_origin_distance(do.call(cbind, values))
    } else {
      r
    }
    widest <- which.max(each)
    own_column <- if (length(plain)) {
      list(index = plain[[1L]], k = 1L)
    } else if (cumulative) {
      .fb_own_column(values, covariate, data, environment(fixed), rows)
    }
    # A matrix column has no single column that stands for it.
    matrix <- length(plain) && ncol(values[[plain[[1L]]]]) > 1L
    curve <- if (is.null(own_column) || length(parts) == 1L) {
      widest
    } else {
      which.max(replace(each, own_column$index, -1))
    }
    zero <- if (is.null(own_column) || matrix) {
      list(judged = r, index = if (cumulative) widest, r = r)
    } else if (cumulative) {
      # A step or an exponential of a centred covariate is not zero with it
      # either. Only a column that nearly repeats the others, as `x^2` far from
      # zero does, puts the origin much further off than each column alone.
      .fb_joint_zero(values, own_column, others = distance > 2 * r)
    } else {
      list(judged = r, index = own_column$index, r = each[[own_column$index]])
    }
    prior_terms <- character(0)
    # Crossed with a factor, or with a covariate that has a term of its own.
    for (j in which(vapply(
      numeric_part,
      function(v) {
        any(vapply(parts, function(p) all(p %in% v), logical(1)))
      },
      logical(1)
    ))) {
      others <- setdiff(which(used[, j]), unlist(parts))
      if (!length(others)) {
        next
      }
      partner <- which(vapply(
        seq_along(labels),
        function(i) setequal(which(used[, i]), others),
        logical(1)
      ))
      if (length(partner)) {
        prior_terms <- c(prior_terms, labels[partner])
      } else if (!all(numeric_var[others])) {
        prior_terms <- c(prior_terms, labels[[j]])
      }
    }
    # With no intercept each level of a factor has its mean where the
    # covariate is zero. A continuation ratio has its steps there.
    if (!isTRUE(fb$intercept)) {
      prior_terms <- c(prior_terms, labels[is.na(reads)])
    }
    if (identical(.fb_ordinal_family(fb$family), "cratio")) {
      prior_terms <- c(prior_terms, "(Intercept)")
    }
    powers <- distance > 2 * r
    list(
      covariate = if (length(parts) == 1L) {
        paste(names(frame)[parts[[1L]]], collapse = ":")
      } else {
        if (is.null(zero$index) || ncol(values[[zero$index]]) > 1L) {
          covariate
        } else {
          names(frame)[[parts[[zero$index]]]]
        }
      },
      r = r,
      own_r = zero$r,
      joint = if (cumulative) {
        .fb_origin_distance(do.call(cbind, values))
      } else {
        r
      },
      curve = paste(names(frame)[parts[[curve]]], collapse = ":"),
      curve_r = each[[curve]],
      judged = if (cumulative && is_product(parts[[1L]], values[[1L]])) {
        0
      } else {
        zero$judged
      },
      distance = distance,
      powers = powers,
      prior_terms = unique(prior_terms),
      power_terms = if (powers) utils::head(labels[own], -1L)
    )
  })
  if (!length(found)) {
    return(NULL)
  }
  pick <- function(what, type) vapply(found, `[[`, type, what)
  out <- data.frame(
    covariate = pick("covariate", ""),
    r = pick("r", 1),
    own_r = pick("own_r", 1),
    distance = pick("distance", 1),
    powers = pick("powers", TRUE),
    joint = pick("joint", 1),
    curve = pick("curve", ""),
    curve_r = pick("curve_r", 1),
    judged = pick("judged", 1)
  )
  out$prior_terms <- lapply(found, `[[`, "prior_terms")
  out$power_terms <- lapply(found, `[[`, "power_terms")
  attr(out, "factor_terms") <- labels[is.na(reads)]
  out
}

#' Whether a stated prior on the intercept removes the ridge's effect
#'
#' With `prior_fixed_sd`, or a `b("Intercept")` prior, the intercept is known
#' whatever the distance of the covariate. What then counts is the prior's
#' standard deviation times the square root of the information in the data.
#' Fits on up to 10,000 units of information were right up to 2,900, and with
#' 200,000 counts some were wrong at 2,260 and none at 900.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @returns A single logical.
#' @noRd
#' @keywords internal
.fb_intercept_prior_holds <- function(fb, data) {
  # The thresholds of an ordinal model take no such prior.
  if (!isTRUE(fb$intercept) || .fb_is_ordinal(fb)) {
    return(FALSE)
  }
  precision <- .build_inla_control_fixed(
    fb,
    .fb_prior_scalar_value(fb, "fixed_sd"),
    data = data
  )[["prec.intercept"]] %||%
    0
  if (precision <= 0) {
    return(FALSE)
  }
  y <- .fb_response_values(fb, data)
  y <- if (is.numeric(y) || is.logical(y)) as.numeric(y[!is.na(y)])
  information <- if (!length(y) || !.fb_is_event_family(fb)) {
    nrow(data)
  } else if (.fb_is_yes_no_family(fb)) {
    length(y) * mean(y) * (1 - mean(y))
  } else {
    sum(y)
  }
  sqrt(information / precision) <= if (information <= 1e4) 3000 else 1000
}

#' What is wrong with a fixed part on INLA
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @returns A list of covariate names: `refuse`, those INLA cannot be trusted
#'   with, `ridge`, those with a small loss, `prior`, those whose slopes the
#'   default priors pull towards zero, `cumulative`, the same through the
#'   threshold prior, and `derived`, the squares, products and other functions
#'   of a centred covariate that lose part of their coefficient that way. `r`
#'   and `derived_r` hold their distances.
#' @noRd
#' @keywords internal
.fb_inla_far_covariates <- function(fb, data) {
  none <- list(
    refuse = character(0),
    ridge = character(0),
    prior = character(0),
    cumulative = character(0),
    derived = character(0)
  )
  far <- .fb_covariate_distances(fb, data)
  if (is.null(far)) {
    return(none)
  }
  gaussian <- identical(.resolve_inla_family(fb), "gaussian") &&
    (is.null(fb$link) || identical(fb$link, "identity"))
  cumulative <- identical(.fb_ordinal_family(fb$family), "cumulative")
  steps <- if (cumulative) {
    max((fb$ordinal %||% .fb_ordinal_record(fb, data))$K - 1L, 2L)
  } else {
    0
  }
  pull <- steps * far$judged

  ridge <- !gaussian & far$distance > .FB_INLA_FAR_WARN
  # Between a covariate and its square the dependence does not go through the
  # intercept, so a prior on the intercept does not help.
  if (any(ridge & !far$powers) && .fb_intercept_prior_holds(fb, data)) {
    ridge <- ridge & far$powers
  }
  refuse <- (ridge & far$distance > .FB_INLA_FAR_REFUSE) |
    pull > .FB_INLA_FAR_CUMULATIVE_REFUSE

  # A default prior where the covariate is zero -----------------------------
  # On the identity link the default on a numeric column is wide enough to do
  # nothing (R/inla_default_priors.R), and only a factor's contrasts matter.
  wide <- identical(.fb_default_link_class(fb$family, fb$link), "identity")
  if (wide) {
    far$prior_terms <- lapply(
      far$prior_terms,
      intersect,
      attr(far, "factor_terms")
    )
  }
  crossed <- lengths(far$prior_terms) > 0L & far$r > .FB_INLA_FAR_CROSSED
  powers <- !wide & far$powers & far$distance > .FB_INLA_FAR_WARN
  prior <- rep(FALSE, nrow(far))
  if (any(crossed | powers) && !.fb_prior_scalar_supplied(fb, "fixed_sd")) {
    stated <- .fb_stated_terms(fb, data)
    for (k in which(crossed | powers)) {
      acting <- c(
        if (crossed[[k]]) far$prior_terms[[k]],
        if (powers[[k]]) far$power_terms[[k]]
      )
      prior[[k]] <- !all(acting %in% stated)
    }
  }

  # The square of a centred covariate has a mean, and so can a product or a
  # hinge. The loss follows the distance of all its columns together, which is
  # much larger than each alone where they nearly repeat each other
  # (KNOWN_ISSUES, item 38). A refusal would stop fits that are right on more
  # rows, and centring the covariate cures nothing.
  derived <- !refuse &
    pull <= .FB_INLA_FAR_CUMULATIVE &
    steps * far$joint > .FB_INLA_FAR_CUMULATIVE_REFUSE

  names <- far$covariate
  list(
    refuse = names[refuse],
    ridge = names[ridge & !refuse & !prior],
    prior = names[prior],
    cumulative = names[!refuse & pull > .FB_INLA_FAR_CUMULATIVE],
    derived = far$curve[derived],
    r = stats::setNames(far$own_r, names),
    derived_r = stats::setNames(far$curve_r, far$curve)[derived]
  )
}

# The fixed terms whose every coefficient has a prior stated by a `b()` row.
.fb_stated_terms <- function(fb, data) {
  if (
    !inherits(fb$priors, "fb_prior") ||
      !any(vapply(
        fb$priors$specs,
        function(s) identical(s$target$type, "b"),
        logical(1)
      ))
  ) {
    return(character(0))
  }
  design <- fb_fixed_design(.fb_checkable_fixed_formula(fb), data)
  stated <- .fb_stated_columns(fb, design$X)
  setdiff(design$column_terms, design$column_terms[!stated])
}

# How to centre the covariates in `x`, in words.
.fb_centre_advice <- function(x) {
  paste0(
    "Subtract its mean first, as in `d$x <- d$x - mean(d$x)`, for ",
    .fb_name_list(x),
    ", and do it before squaring the covariate or crossing it with another ",
    "term."
  )
}

#' Refuse or warn of a covariate far from zero on INLA
#'
#' A Gaussian model with the identity link is never refused: INLA solves it, or
#' stops (`.inla_program_failed_condition()` then names the covariate).
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @returns `NULL`, invisibly. Refuses with `inla_design_nearly_singular` and
#'   warns with class `flexybayes_warning_covariate_far_from_zero`.
#' @noRd
#' @keywords internal
.fb_inla_check_fixed_design <- function(fb, data) {
  far <- .fb_inla_far_covariates(fb, data)
  if (length(far$refuse)) {
    stop(.fb_refusal_condition(
      reason_code = "inla_design_nearly_singular",
      message = paste0(
        "A covariate is too far from zero for its spread: ",
        .fb_distance_list(far$refuse, far$r),
        ". INLA can then return a slope that is wrong or an interval that is ",
        "too narrow, without a message. ",
        .fb_centre_advice(far$refuse)
      ),
      family_class = "flexybayes_backend_refusal",
      columns = far$refuse
    ))
  }
  if (length(far$derived)) {
    warning(warningCondition(
      paste0(
        "flexyBayes: a square, a product or another function of a covariate ",
        "is far from zero for its spread: ",
        .fb_distance_list(far$derived, far$derived_r),
        ". The prior on the thresholds of a cumulative model on INLA acts ",
        "where it is zero, and it can pull its coefficient towards zero, most ",
        "of all with few rows. Centring the covariate may not be enough. ",
        "Compute it as a column of the data and subtract its own mean, as in ",
        "`d$x2 <- d$x^2 - mean(d$x^2)`."
      ),
      class = "flexybayes_warning_covariate_far_from_zero",
      call = NULL,
      covariates = far$derived
    ))
  }
  named <- unique(c(far$cumulative, far$prior, far$ridge))
  if (!length(named)) {
    return(invisible(NULL))
  }
  warning(warningCondition(
    paste0(
      "flexyBayes: a covariate is far from zero for its spread: ",
      .fb_distance_list(named, far$r),
      ". ",
      if (length(far$cumulative)) {
        paste0(
          "The prior on the thresholds of a cumulative model on INLA acts ",
          "where the covariate is zero, and it can pull the slope towards ",
          "zero and make its interval too narrow. "
        )
      },
      if (length(far$prior)) {
        paste0(
          "The model has it crossed with another term, squared, or with no ",
          "intercept. INLA's default priors then act where the covariate is ",
          "zero, and they can pull the slopes towards zero and make their ",
          "intervals too narrow. "
        )
      },
      if (length(far$ridge)) {
        paste0(
          "INLA can then return a slope up to 13% too small and an interval ",
          "up to 7% too narrow. "
        )
      },
      .fb_centre_advice(named)
    ),
    class = "flexybayes_warning_covariate_far_from_zero",
    call = NULL,
    covariates = named
  ))
  invisible(NULL)
}

# "`north` (mean 61,300 times its standard deviation)", for each covariate.
.fb_distance_list <- function(x, r) {
  paste0(
    "`",
    x,
    "` (its mean is ",
    format(signif(r[x], 3), big.mark = ",", scientific = FALSE, trim = TRUE),
    " times its standard deviation)",
    collapse = ", "
  )
}

# Whether the INLA fit of a planned model would refuse on a covariate. A model
# it would only warn of gives the plan the same warning.
.fb_inla_plan_refuses_design <- function(fb, data) {
  tryCatch(
    {
      .fb_inla_check_fixed_design(fb, data)
      FALSE
    },
    flexybayes_refusal_inla_design_nearly_singular = function(e) TRUE
  )
}

.populate_refusal_registry_inla_design <- function() {
  .register_refusal(
    reason_code = "inla_design_nearly_singular",
    description = paste0(
      "A model other than Gaussian with the identity link, on INLA, with a ",
      "covariate whose mean is more than 850 times its standard deviation, or ",
      "about 30 times when its square is in the model too. A cumulative ",
      "model with K categories is refused from 4 / (K - 1) times, and from ",
      "twice with two categories. INLA can then return a wrong slope or an ",
      "interval that is too narrow, without a message. ",
      "Subtract the covariate's mean."
    ),
    message_template = "%s",
    registered_in_adr = "INLA uncentred covariates (2026-12-28)",
    plan_field = NA_character_,
    since_version = "0.21.3"
  )
  invisible(NULL)
}
