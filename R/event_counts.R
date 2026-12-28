# event_counts.R, the checks on a yes/no or count response before a fit.
#
# With no events on a treatment the data say only that its rate is low, and
# the prior on the fixed effects decides how low (R/inla_default_priors.R).
# A factor level with no events, or with only events on a yes/no response,
# is named in a warning, with the prior call that changes its limit. A
# response with no events at all is refused unless the call states the priors
# that determine the rate, and so is a yes/no response with only events.
#
# A hurdle gamma model has the same gap on its non-zero values. The linear
# predictor sets their mean, so a treatment whose every response is 0 says
# nothing about its coefficient, and fixed effects are flat by default. On 24
# rows with one such treatment of three, brms returned -10.6 (SD 12.3) with
# Rhat 1.00, a number its default intercept prior sets. Such a model is
# refused unless the call states the priors that determine it.

#' Check the events a yes/no or count response holds
#'
#' Read over the rows with an observed response. Refuses a response with no
#' events (`response_has_no_events`) and a yes/no response with only events
#' (`response_has_only_events`), unless the priors stated in the call
#' determine every fixed effect. Warns, with class
#' `flexybayes_warning_level_without_events`, for each level of a factor in
#' the fixed part that has no events, or only events on a yes/no response.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from, or the `fb_aggregated` object
#'   of a streamed one, whose cell totals are read.
#' @param backend The engine the call asks for, whose spelling of a
#'   coefficient the warning uses.
#' @returns `NULL`, invisibly.
#' @noRd
#' @keywords internal
.fb_check_event_counts <- function(fb, data, backend = "auto") {
  if (!.fb_is_event_family(fb)) {
    return(invisible(NULL))
  }
  if (inherits(data, "fb_aggregated")) {
    cells <- .fb_cell_event_totals(data$sufficient_stats, fb$family)
    any_event <- any(cells$k > 0)
    only_events <- all(cells$k == cells$n)
    observed <- paste0(
      format(sum(cells$n), big.mark = ",", scientific = FALSE),
      if (cells$trials) " trials" else " observed values"
    )
  } else {
    y <- .fb_response_values(fb, data)
    if (!is.numeric(y) && !is.logical(y)) {
      return(invisible(NULL))
    }
    event <- as.numeric(y[!is.na(y)]) > 0
    if (!length(event)) {
      return(invisible(NULL))
    }
    any_event <- any(event)
    only_events <- all(event)
    observed <- paste(length(event), "observed values")
  }

  # A response with no events ---------------------------------------------
  if (!any_event && !.fb_priors_determine_model(fb, data)) {
    stop(.fb_refusal_condition(
      reason_code = "response_has_no_events",
      message = paste0(
        "The response `",
        fb$response,
        "` has no events in ",
        observed,
        ". The data then say only that the rate is ",
        "low, and the call states no prior that determines it. ",
        "Check that `",
        fb$response,
        "` is the intended column; a trial with no events is reported as ",
        "0 events, with its number of rows or trials, and without a model. ",
        "To fit it on the prior, state one on every fixed ",
        "effect with `prior_fixed_sd`, the intercept included."
      ),
      family_class = "flexybayes_response_refusal",
      column = fb$response
    ))
  }

  # A yes/no response with only events -------------------------------------
  if (
    .fb_is_yes_no_family(fb) &&
      only_events &&
      !.fb_priors_determine_model(fb, data)
  ) {
    stop(.fb_refusal_condition(
      reason_code = "response_has_only_events",
      message = paste0(
        "The response `",
        fb$response,
        "` has only events in ",
        observed,
        ". The data then say only that the rate is ",
        "high, and the call states no prior that determines it. ",
        "Check that `",
        fb$response,
        "` is the intended column; a trial with only events is reported as ",
        "its count, without a model. To fit it on the prior, state one on ",
        "every fixed ",
        "effect with `prior_fixed_sd`, the intercept included."
      ),
      family_class = "flexybayes_response_refusal",
      column = fb$response
    ))
  }

  # Factor levels with no events, or only events ---------------------------
  levels_found <- .fb_event_free_levels(fb, data)
  if (!nrow(levels_found)) {
    return(invisible(NULL))
  }
  found <- paste0(
    "`",
    levels_found$var,
    "` level \"",
    levels_found$level,
    "\" (",
    levels_found$k,
    " events in ",
    levels_found$n,
    if (inherits(data, "fb_aggregated") && .fb_is_yes_no_family(fb)) {
      " trials)"
    } else {
      " rows)"
    }
  )
  warning(warningCondition(
    paste0(
      "flexyBayes: ",
      if (length(found) == 1L) "a factor level has" else "factor levels have",
      " no events or only events: ",
      paste(found, collapse = "; "),
      ". With no events the data say only that a rate is low (with only ",
      "events, that it is high), and ",
      .fb_event_prior_text(
        fb,
        unique(unlist(levels_found$columns)),
        unique(unlist(levels_found$slopes)),
        backend
      )
    ),
    class = "flexybayes_warning_level_without_events",
    call = NULL
  ))
  invisible(NULL)
}

#' What decides the interval of a level with no events, in words
#'
#' The prior the call states, the package's default, or on a model that takes
#' no default (`.fb_event_default_applies()`) nothing yet. The default is for
#' contrasts, so a slope that only the level's rows determine needs a stated
#' prior.
#'
#' @param fb An `fb_terms` object.
#' @param contrasts,slopes The design columns the levels leave open, as
#'   `.fb_event_level_table()` gives them.
#' @param backend The engine the call asks for.
#' @returns The end of the warning, one string.
#' @noRd
#' @keywords internal
.fb_event_prior_text <- function(fb, contrasts, slopes, backend) {
  open <- c(contrasts, slopes)
  design <- matrix(0, 1L, length(open), dimnames = list(NULL, open))
  stated <- .fb_stated_columns(fb, design)
  if (
    .fb_prior_scalar_supplied(fb, "fixed_sd") || (length(open) && all(stated))
  ) {
    return(paste0(
      "the prior the call states on the fixed effects decides how low, so ",
      "the interval depends on that prior. prior_summary() shows it."
    ))
  }
  bare_contrasts <- setdiff(contrasts, open[stated])
  bare_slopes <- setdiff(slopes, open[stated])
  also_stated <- if (any(stated)) {
    paste0(", with the prior the call states on ", .fb_name_list(open[stated]))
  }
  state_one <- .fb_event_prior_example(c(bare_slopes, bare_contrasts), backend)

  if (!.fb_event_default_applies(fb)) {
    return(paste0(
      "only a prior decides how low. This model ",
      if (isTRUE(fb$intercept)) {
        "is not on a log or logit link"
      } else {
        "has no intercept"
      },
      ", so flexyBayes adds no such prior, and the interval of that level is ",
      "not usable until you state one",
      if (length(c(bare_contrasts, bare_slopes))) {
        paste0(" on ", .fb_name_list(c(bare_contrasts, bare_slopes)))
      },
      ". ",
      state_one
    ))
  }
  if (length(bare_slopes)) {
    return(paste0(
      "only priors decide how low. No other row determines the slope (",
      .fb_name_list(bare_slopes),
      "), and flexyBayes adds no prior made for it",
      if (length(bare_contrasts)) {
        paste0(
          ", only normal(0, ",
          format(.FB_EVENT_FIXED_SD),
          ") on ",
          .fb_name_list(bare_contrasts)
        )
      },
      ". The interval of that level is not usable until you state a prior on ",
      "the slope. ",
      state_one
    ))
  }
  paste0(
    "the prior on what the other rows leave open (",
    .fb_name_list(bare_contrasts),
    "), normal(0, ",
    format(.FB_EVENT_FIXED_SD),
    ") by default, decides how low",
    also_stated,
    ". The interval depends on that prior. prior_summary() shows it. ",
    state_one
  )
}

# Up to six coefficient names in backticks.
.fb_name_list <- function(x) {
  shown <- utils::head(x, 6L)
  paste0(
    paste0("`", shown, "`", collapse = ", "),
    if (length(x) > 6L) paste0(" and ", length(x) - 6L, " more")
  )
}

#' The call that states a prior on an open coefficient
#'
#' The routes spell a coefficient differently when a level name or a call
#' holds a mark other than a letter, a digit, `.` or `_`. The route is not
#' known here except for `backend = "brms"`, so such a name is not written.
#'
#' @param open The design columns with no stated prior.
#' @param backend The engine the call asks for.
#' @returns One or two sentences.
#' @noRd
#' @keywords internal
.fb_event_prior_example <- function(open, backend) {
  brms <- identical(backend, "brms")
  same <- grepl("^[A-Za-z.][A-Za-z0-9._]*(:[A-Za-z.][A-Za-z0-9._]*)*$", open)
  coefficient <- if (!length(open) || !(brms || same[[1L]])) {
    "<coefficient>"
  } else if (brms) {
    .fb_brms_coef_name(open[[1L]])
  } else {
    open[[1L]]
  }
  paste0(
    "To state one, write for example `prior = fb_prior(b(\"",
    coefficient,
    "\") ~ normal(0, 1.5))`, with a mean and a standard deviation you can ",
    "defend on the link scale.",
    if (identical(coefficient, "<coefficient>")) {
      paste0(
        " `prior_summary(fit)$slots` lists the names this fit gives its ",
        "coefficients, in `slot_id`."
      )
    }
  )
}

#' The factor levels with no events, or only events
#'
#' Read over the rows with an observed response, for each factor, character
#' or logical variable of the fixed part, a call such as `factor(dose)`
#' included. "Only events" applies to a yes/no response alone. The warning and
#' the fixed-effect default (`.fb_event_free_columns()`) both read this, so
#' a level the prior is placed on is a level the warning names.
#'
#' @param fb An `fb_terms` object.
#' @param data The rows of the fit, before any aggregation, or an
#'   `fb_aggregated` object, whose `event_levels` holds the totals of every
#'   row it read (`.fb_stream_event_levels()`).
#' @returns A data frame with columns `var`, `level`, `k` (events), `n` (rows,
#'   or trials on an aggregated binomial fit), `columns` and `slopes`, lists
#'   of the design columns the level sets (`.fb_event_level_table()`), one row
#'   per level found; no rows when the model is not a yes/no or count model,
#'   or no level qualifies.
#' @noRd
#' @keywords internal
.fb_event_free_levels <- function(fb, data) {
  none <- data.frame(
    var = character(0),
    level = character(0),
    k = numeric(0),
    n = numeric(0)
  )
  none$columns <- list()
  none$slopes <- list()
  if (!.fb_is_event_family(fb)) {
    return(none)
  }
  if (inherits(data, "fb_aggregated")) {
    tab <- data$event_levels
    if (is.null(tab) || !nrow(tab)) {
      return(none)
    }
    return(tab[tab$hit, setdiff(names(tab), "hit"), drop = FALSE])
  }
  if (!is.data.frame(data)) {
    return(none)
  }
  y <- .fb_response_values(fb, data)
  if (!is.numeric(y) && !is.logical(y)) {
    return(none)
  }
  tab <- .fb_event_level_table(
    .fb_checkable_fixed_formula(fb),
    data,
    k = as.numeric(as.numeric(y) > 0),
    n = as.numeric(!is.na(y)),
    yes_no = .fb_is_yes_no_family(fb)
  )
  tab[tab$hit, setdiff(names(tab), "hit"), drop = FALSE]
}

#' The events on each level of each factor, and the columns a level sets
#'
#' A factor is any variable of the design's model frame that is a factor, a
#' character or a logical: a column of the data, or a call such as
#' `factor(dose)` or `relevel(trt, ref = "C")`.
#'
#' A level's columns are read from the design, not from their names, so they
#' are right under any contrasts and for any level name. They are the
#' coefficients that the rows of the other levels leave undetermined: under
#' treatment coding the level's own contrast and its interaction columns,
#' for a reference level every contrast with it, and under sum or polynomial
#' coding every column of the factor. Columns that hold a numeric variable
#' are left out, since the default is for contrasts. Those of a term that
#' gives the level its own slope, and of a covariate whose slope the rows of
#' the other levels do not determine, are returned beside them, for the
#' warning.
#'
#' @param form The fixed-effect design formula, or `NULL`.
#' @param data A data frame of rows or of aggregated cells.
#' @param k,n The events and the observed rows (or trials) of each row of
#'   `data`; `n` is 0 where the response is missing.
#' @param yes_no Whether a level with only events counts.
#' @returns A data frame with columns `var`, `level`, `k`, `n`, `hit` (no
#'   events, or only events), and two lists of design column names, empty
#'   where `hit` is `FALSE`: `columns`, the contrasts the level sets, and
#'   `slopes`, the slopes it sets. One row per level.
#' @noRd
#' @keywords internal
.fb_event_level_table <- function(form, data, k, n, yes_no) {
  none <- data.frame(
    var = character(0),
    level = character(0),
    k = numeric(0),
    n = numeric(0),
    hit = logical(0)
  )
  none$columns <- list()
  none$slopes <- list()
  if (is.null(form)) {
    return(none)
  }
  # The fit builds this frame again and gives any warning of its calls there.
  frame <- suppressWarnings(
    stats::model.frame(form, data = data, na.action = stats::na.pass)
  )
  is_group <- vapply(
    frame,
    function(x) is.factor(x) || is.character(x) || is.logical(x),
    logical(1)
  )
  groups <- names(frame)[is_group]
  if (!length(groups)) {
    return(none)
  }
  used <- n > 0
  k[!used] <- 0

  # Totals of each level, by its code: a level made by addNA() has no name ---
  by_level <- lapply(frame[groups], as.factor)
  out <- do.call(
    rbind,
    lapply(groups, function(v) {
      f <- by_level[[v]]
      code <- factor(as.integer(f), seq_len(nlevels(f)))
      n_level <- as.numeric(tapply(n, code, sum))
      k_level <- as.numeric(tapply(k, code, sum))
      n_level[is.na(n_level)] <- 0
      k_level[is.na(k_level)] <- 0
      data.frame(
        var = rep(v, nlevels(f)),
        level = paste0(levels(f)),
        code = seq_len(nlevels(f)),
        k = k_level,
        n = n_level
      )
    })
  )
  code <- out$code
  out$code <- NULL
  out$hit <- out$n > 0 & (out$k == 0 | (yes_no & out$k == out$n))
  out$columns <- rep(list(character(0)), nrow(out))
  out$slopes <- out$columns
  if (!any(out$hit)) {
    return(out)
  }

  # The design, one row per combination of levels, numeric variables at 1 ----
  key <- frame[groups]
  key$used <- used
  cells <- which(!duplicated(key))
  tt <- attr(frame, "terms")
  small <- frame[cells, , drop = FALSE]
  for (v in names(frame)[!is_group]) {
    small[[v]][] <- 1
  }
  attr(small, "terms") <- tt
  X <- suppressWarnings(stats::model.matrix(tt, small))
  assign <- attr(X, "assign")
  in_term <- attr(tt, "factors") > 0
  has_number <- vapply(
    assign,
    function(a) a > 0L && !all(is_group[rownames(in_term)[in_term[, a]]]),
    logical(1)
  )
  keep <- used[cells] & stats::complete.cases(X)
  X <- X[keep, , drop = FALSE]
  cells <- cells[keep]
  contrasts <- X[, !has_number, drop = FALSE]

  # What the other levels leave undetermined --------------------------------
  # With X = QR and Q_l the rows of Q at a level, the other rows leave a
  # direction c of Q open when |Q_l c| = |c|, a singular value of 1. One
  # decomposition then serves every level.
  decomposition <- qr(contrasts, tol = .FB_FIXED_RANK_TOL)
  rank <- decomposition$rank
  pivot <- decomposition$pivot[seq_len(rank)]
  R <- qr.R(decomposition)[seq_len(rank), seq_len(rank), drop = FALSE]
  open_slopes <- character(0)
  if (any(has_number)) {
    free <- Reduce(
      `|`,
      lapply(which(out$hit), function(i) {
        as.integer(by_level[[out$var[[i]]]]) == code[[i]]
      })
    )
    full <- suppressWarnings(stats::model.matrix(tt, frame))
    rows <- which(used & stats::complete.cases(full))
    full <- full[rows, , drop = FALSE]
    free <- free[rows]
    open_slopes <- .fb_open_slopes(
      full[, has_number, drop = FALSE],
      full[, !has_number, drop = FALSE],
      free
    )
  }
  for (i in which(out$hit)) {
    v <- out$var[[i]]
    at_level <- which(as.integer(by_level[[v]])[cells] == code[[i]])
    if (rank > 0L && length(at_level)) {
      open <- .fb_level_directions(R, contrasts[at_level, pivot, drop = FALSE])
      if (ncol(open)) {
        open <- abs(open)
        sets <- apply(open, 1L, max) > .FB_FIXED_RANK_TOL * max(open)
        out$columns[[i]] <- setdiff(
          colnames(contrasts)[sort(pivot[sets])],
          "(Intercept)"
        )
      }
    }
    # The level's own slopes: the columns of a term that crosses the factor
    # with a number, the ones the level's rows hold if there are any.
    own <- which(has_number & c(FALSE, in_term[v, ])[assign + 1L])
    held <- own[colSums(X[at_level, own, drop = FALSE] != 0) > 0]
    out$slopes[[i]] <- colnames(X)[if (length(held)) held else own]
    # A covariate that takes one value on all the rows with events, as a dose
    # given on such levels alone, has its slope from those levels too. It
    # bears on this one if the covariate moves between its rows and those.
    shared <- intersect(
      open_slopes,
      colnames(X)[setdiff(which(has_number), own)]
    )
    if (length(shared)) {
      compared <- !free | as.integer(by_level[[v]])[rows] == code[[i]]
      moves <- vapply(
        shared,
        function(j) length(unique(full[compared, j])) > 1L,
        logical(1)
      )
      out$slopes[[i]] <- c(out$slopes[[i]], shared[moves])
    }
  }
  out
}

#' The directions of the coefficients that only a level's rows determine
#'
#' @param R The triangular factor of the whole design's decomposition.
#' @param rows The level's rows of the design, columns in the order of `R`.
#' @returns A matrix with one row per column of `R` and one column per
#'   direction the other rows leave open.
#' @noRd
#' @keywords internal
.fb_level_directions <- function(R, rows) {
  Q <- t(backsolve(R, t(rows), transpose = TRUE))
  parts <- svd(Q, nu = 0L)
  open <- parts$v[, 1 - parts$d^2 < .FB_EVENT_OPEN_TOL, drop = FALSE]
  if (ncol(open)) backsolve(R, open) else open
}

#' The slopes that only rows without information on them determine
#'
#' A slope is open when the rows with events do not determine it and all the
#' rows together do. Both are read from the covariate columns net of the
#' factor columns, which leaves every slope as it is and keeps a covariate far
#' from zero, such as a northing or a date, from being read as a multiple of
#' the intercept or of a treatment.
#'
#' @param numbers The design columns that hold a number.
#' @param groups The other design columns.
#' @param free Whether each row is at a level with no events, or only events.
#' @returns Names of columns of `numbers`.
#' @noRd
#' @keywords internal
.fb_open_slopes <- function(numbers, groups, free) {
  net <- .fb_net_of(numbers, groups)
  decomposition <- qr(net, tol = .FB_FIXED_RANK_TOL)
  rank <- decomposition$rank
  if (rank == 0L) {
    return(character(0))
  }
  # The columns some row determines, and their directions at unit length.
  columns <- decomposition$pivot[seq_len(rank)]
  R <- qr.R(decomposition)[seq_len(rank), seq_len(rank), drop = FALSE]
  kept <- colnames(net)[columns]
  rest <- .fb_net_of(
    numbers[!free, kept, drop = FALSE],
    groups[!free, , drop = FALSE]
  )
  unit <- rbind(
    t(backsolve(R, t(rest), transpose = TRUE)),
    matrix(0, rank, rank)
  )
  parts <- svd(unit, nu = 0L)
  open <- parts$v[, parts$d^2 < .FB_EVENT_OPEN_TOL, drop = FALSE]
  if (!ncol(open)) {
    return(character(0))
  }
  # Each coefficient on the scale of its column, so a unit does not decide.
  size <- apply(abs(backsolve(R, open)), 1L, max) *
    sqrt(colSums(net[, columns, drop = FALSE]^2))
  kept[size > .FB_FIXED_RANK_TOL * max(size)]
}

# The columns of `X` net of the columns of `groups`, a column that `groups`
# determines at zero.
.fb_net_of <- function(X, groups) {
  if (!nrow(X) || !ncol(groups)) {
    return(X)
  }
  decomposition <- qr(groups, tol = .FB_FIXED_RANK_TOL)
  # Centred first where `groups` holds the constant, for accuracy.
  if (all(abs(qr.resid(decomposition, rep(1, nrow(X)))) < 1e-8)) {
    X <- sweep(X, 2L, colMeans(X))
  }
  net <- qr.resid(decomposition, X)
  gone <- colSums(net^2) <= .FB_FIXED_RANK_TOL^2 * colSums(X^2)
  net[, gone] <- 0
  net
}

# How far below 1 the squared singular value of an open direction may lie.
.FB_EVENT_OPEN_TOL <- 1e-10

#' The directions of the coefficients a set of design rows leaves open
#'
#' @param rows A design matrix with no missing value.
#' @returns A matrix with one row per column of `rows` and one column per
#'   open direction: `rows %*% result` is zero. No columns when the rows
#'   determine every coefficient. The attribute `free` holds the column of
#'   `rows` that is 1 in each direction and 0 in the others.
#' @noRd
#' @keywords internal
.fb_null_directions <- function(rows) {
  p <- ncol(rows)
  if (nrow(rows) == 0L) {
    return(structure(diag(p), free = seq_len(p)))
  }
  decomposition <- qr(rows, tol = .FB_FIXED_RANK_TOL)
  rank <- decomposition$rank
  if (rank == p) {
    return(structure(matrix(0, p, 0L), free = integer(0)))
  }
  free <- if (rank == 0L) {
    seq_len(p)
  } else {
    sort(decomposition$pivot[-seq_len(rank)])
  }
  kept <- setdiff(seq_len(p), free)
  directions <- matrix(0, p, length(free))
  if (length(kept)) {
    directions[kept, ] <- -qr.coef(
      qr(rows[, kept, drop = FALSE], tol = .FB_FIXED_RANK_TOL),
      rows[, free, drop = FALSE]
    )
  }
  directions[cbind(free, seq_along(free))] <- 1
  structure(directions, free = free)
}

#' The fixed-effect columns that levels with no, or only, events set
#'
#' A cell of an interaction with no events, on levels that each have events,
#' is not found here (inst/KNOWN_ISSUES.md).
#'
#' @param fb An `fb_terms` object.
#' @param data The rows of the fit, before any aggregation, or an
#'   `fb_aggregated` object.
#' @param columns The fixed-effect design column names, all of them: which
#'   ones have a stated prior is the caller's to apply afterwards.
#' @returns The subset of `columns` that takes the event-family default.
#' @noRd
#' @keywords internal
.fb_event_free_columns <- function(fb, data, columns) {
  found <- .fb_event_free_levels(fb, data)
  intersect(columns, unlist(found$columns))
}

#' Whether a model's response is a yes/no outcome
#'
#' @param fb An `fb_terms` object.
#' @returns A single logical.
#' @noRd
#' @keywords internal
.fb_is_yes_no_family <- function(fb) {
  .fb_family_name(fb) %in% c("binomial", "binary")
}

#' Whether the priors stated in a call determine every fixed effect
#'
#' `prior_fixed_sd` puts a prior on each one, the intercept included. `b()`
#' rows of [fb_prior()] do when every row of the design is a combination of
#' the coefficients they name.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from, or an `fb_aggregated` object.
#' @returns A single logical.
#' @noRd
#' @keywords internal
.fb_priors_determine_model <- function(fb, data) {
  if (.fb_prior_scalar_supplied(fb, "fixed_sd")) {
    return(TRUE)
  }
  X <- if (inherits(data, "fb_aggregated")) {
    data$cell_design
  } else {
    .fb_checkable_fixed_design(fb, data)
  }
  X <- X[stats::complete.cases(X), , drop = FALSE]
  stated <- .fb_stated_columns(fb, X)
  any(stated) && !any(.fb_undetermined_rows(X, logical(nrow(X)), stated)$rows)
}

#' Check that the non-zero values determine a hurdle gamma mean
#'
#' The rows with a non-zero response, and the coefficients with a stated
#' prior, determine the mean of the non-zero values on some rows of the
#' design. A row outside their span has a mean nothing determines: a factor
#' level, or a cell of an interaction, whose every response is 0, with no
#' prior stated for it. Refuses such a model (`level_has_no_nonzero_values`),
#' and a response with no non-zero value at all
#' (`response_has_no_nonzero_values`). `prior_fixed_sd` in the call puts a
#' prior on every fixed effect, so nothing is refused then.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @param backend The engine the call asks for. INLA has no hurdle gamma and
#'   refuses the family itself, so nothing is checked there.
#' @returns `NULL`, invisibly.
#' @noRd
#' @keywords internal
.fb_check_nonzero_values <- function(fb, data, backend) {
  if (
    !identical(.fb_family_name(fb), "hurdle_gamma") ||
      identical(backend, "inla") ||
      .fb_prior_scalar_supplied(fb, "fixed_sd")
  ) {
    return(invisible(NULL))
  }
  y <- .fb_response_values(fb, data)
  if (!is.numeric(y)) {
    return(invisible(NULL))
  }
  X <- .fb_checkable_fixed_design(fb, data)
  used <- !is.na(y) & stats::complete.cases(X)
  nonzero <- y[used] > 0
  if (!length(nonzero) || all(nonzero)) {
    return(invisible(NULL))
  }
  X <- X[used, , drop = FALSE]
  open <- .fb_undetermined_rows(X, nonzero, .fb_stated_columns(fb, X))
  if (!any(open$rows)) {
    return(invisible(NULL))
  }

  # What a stated prior would have to cover --------------------------------
  needed <- open$columns
  if (identical(backend, "brms")) {
    needed <- .fb_brms_coef_name(needed)
  }
  needed[needed %in% c("(Intercept)", "Intercept")] <- "Intercept"

  # A response with no non-zero value --------------------------------------
  if (!any(nonzero)) {
    stop(.fb_refusal_condition(
      reason_code = "response_has_no_nonzero_values",
      message = paste0(
        "The response `",
        fb$response,
        "` has no non-zero value: all ",
        length(nonzero),
        " observed values are 0. In a hurdle gamma model the fixed effects ",
        "set the mean of the non-zero values, so the data say nothing about ",
        "them, and the call states no prior that determines them. Check that ",
        "`",
        fb$response,
        "` is the intended column. To fit it on the prior alone, state one ",
        "on every fixed effect with `prior_fixed_sd`, the intercept included."
      ),
      family_class = "flexybayes_response_refusal",
      column = fb$response
    ))
  }

  # Levels or cells with no non-zero value ----------------------------------
  found <- .fb_describe_undetermined(
    fb,
    data[used, , drop = FALSE],
    nonzero,
    open$rows
  )
  shown <- utils::head(found, 6L)
  stop(.fb_refusal_condition(
    reason_code = "level_has_no_nonzero_values",
    message = paste0(
      "Every response is 0 for ",
      paste(shown, collapse = "; "),
      if (length(found) > length(shown)) {
        paste0(" and ", length(found) - length(shown), " more")
      },
      ". In a hurdle gamma model the fixed effects set the mean of the ",
      "non-zero values, so the data do not determine that mean there, and ",
      "the call states no prior that does. State one with `prior = fb_prior(",
      paste0(
        "b(\"",
        utils::head(needed, 6L),
        "\") ~ normal(0, 2)",
        collapse = ", "
      ),
      if (length(needed) > 6L) ", ...",
      ")`, with a standard deviation you can defend on the link scale, or ",
      "leave those rows out and report them as all zero."
    ),
    family_class = "flexybayes_response_refusal",
    column = fb$response,
    levels = sub(" \\([0-9]+ rows\\)$", "", found),
    coefficients = needed
  ))
}

#' The fixed-effect design a rank check can read
#'
#' The terms whose columns `stats::model.matrix()` builds as the engines do
#' (`.FB_FIXED_ALIAS_TYPES`). A direction the data leave open on these
#' columns is open on the whole design, so a term left out can hide a gap
#' and cannot create one.
#'
#' @param fb An `fb_terms` object.
#' @param data The data the fit is built from.
#' @returns A design matrix with one row per row of `data`.
#' @noRd
#' @keywords internal
.fb_checkable_fixed_design <- function(fb, data) {
  fb_fixed_design(.fb_checkable_fixed_formula(fb), data)$X
}

# The formula of .fb_checkable_fixed_design().
.fb_checkable_fixed_formula <- function(fb) {
  keep <- vapply(
    fb$fixed_terms %||% list(),
    function(t) (t$type %||% "") %in% .FB_FIXED_ALIAS_TYPES,
    logical(1)
  )
  form <- .fb_inla_fixed_design_formula(list(
    fixed_terms = fb$fixed_terms[keep]
  ))
  form <- form %||% ~1
  if (!isTRUE(fb$intercept)) {
    form <- stats::update(form, ~ . + 0)
  }
  form
}

#' The design columns whose coefficient carries a stated prior
#'
#' @param fb An `fb_terms` object.
#' @param X The design matrix.
#' @returns A logical vector over the columns of `X`. A `b()` row may name
#'   its coefficient in the design's spelling, in brms's or in INLA's.
#' @noRd
#' @keywords internal
.fb_stated_columns <- function(fb, X) {
  named <- if (inherits(fb$priors, "fb_prior")) {
    unlist(lapply(fb$priors$specs, function(s) {
      if (identical(s$target$type, "b")) s$target$name
    }))
  }
  columns <- colnames(X)
  columns %in%
    named |
    .fb_brms_coef_name(columns) %in% named |
    make.names(columns) %in% named |
    .fb_inla_coef_name(columns) %in% named |
    (columns == "(Intercept)" & "Intercept" %in% named)
}

#' A design column's name in brms's spelling
#'
#' brms takes blanks, brackets and quotes out of a coefficient's name and
#' writes `+`, `-`, `*`, `/`, `^`, `=` and `$` as letters.
#'
#' @param x Design column names.
#' @returns The names brms gives them, the intercept as `"Intercept"`.
#' @noRd
#' @keywords internal
.fb_brms_coef_name <- function(x) {
  x <- gsub("[][ (),\"'?]", "", x)
  written <- c(
    "+" = "P",
    "-" = "M",
    "*" = "MU",
    "/" = "D",
    "^" = "E",
    "=" = "EQ",
    "$" = "USD"
  )
  for (mark in names(written)) {
    x <- gsub(mark, written[[mark]], x, fixed = TRUE)
  }
  x
}

#' A design column's name on the per-row INLA route
#'
#' That route runs each level name through `make.names()` and keeps the `:` of
#' an interaction. A level that holds a `:` itself is met by `make.names()` of
#' the whole name.
#'
#' @param x Design column names.
#' @returns The names INLA gives them.
#' @noRd
#' @keywords internal
.fb_inla_coef_name <- function(x) {
  vapply(
    strsplit(x, ":", fixed = TRUE),
    function(part) paste(make.names(part), collapse = ":"),
    character(1)
  )
}

#' The design rows whose linear predictor nothing determines
#'
#' A row is determined when it is a linear combination of the informative
#' rows and of the coefficients with a stated prior.
#'
#' @param X A design matrix with no missing value.
#' @param informative A logical vector over its rows.
#' @param stated A logical vector over its columns.
#' @returns A list: `rows`, a logical vector over the rows of `X`, and
#'   `columns`, the coefficients that would determine every row if each had
#'   a prior, as few as possible and the later ones in model order first.
#' @noRd
#' @keywords internal
.fb_undetermined_rows <- function(X, informative, stated) {
  p <- ncol(X)
  names <- colnames(X)
  known <- rbind(
    X[informative, , drop = FALSE],
    diag(p)[stated, , drop = FALSE]
  )

  # Covariates centred, by the same change of coordinates on both parts, so
  # that a covariate far from zero is not read as a multiple of the intercept.
  intercept <- match("(Intercept)", names)
  if (!is.na(intercept)) {
    centre <- diag(p)
    centre[intercept, -intercept] <- -colMeans(X[, -intercept, drop = FALSE])
    known <- known %*% centre
    X <- X %*% centre
  }

  if (nrow(known) == 0L) {
    return(list(rows = rowSums(X != 0) > 0, columns = names))
  }
  directions <- .fb_null_directions(known)
  free <- attr(directions, "free")
  if (!length(free)) {
    return(list(rows = logical(nrow(X)), columns = character(0)))
  }

  gap <- abs(X %*% directions) >
    .FB_FIXED_RANK_TOL * (1 + abs(X) %*% abs(directions))
  list(
    rows = rowSums(gap) > 0,
    columns = names[free[colSums(gap) > 0]]
  )
}

#' Name the levels or cells whose mean is undetermined
#'
#' @param fb An `fb_terms` object.
#' @param data The rows with an observed response.
#' @param nonzero A logical vector over them.
#' @param rows A logical vector over them, `TRUE` where the mean is
#'   undetermined.
#' @returns A character vector: the factor levels with no non-zero value,
#'   and for rows no such level covers, their combination of levels.
#' @noRd
#' @keywords internal
.fb_describe_undetermined <- function(fb, data, nonzero, rows) {
  vars <- intersect(
    all.vars(.fb_inla_fixed_design_formula(fb) %||% ~1),
    names(data)
  )
  is_group <- vapply(
    data[vars],
    function(x) is.factor(x) || is.character(x) || is.logical(x),
    logical(1)
  )
  label <- function(v, x) paste0("`", v, "` level \"", x, "\"")
  out <- character(0)
  covered <- logical(length(rows))
  for (v in vars[is_group]) {
    x <- as.character(data[[v]])
    for (lv in setdiff(unique(x[rows]), unique(x[nonzero]))) {
      out <- c(out, paste0(label(v, lv), " (", sum(x == lv), " rows)"))
      covered <- covered | x == lv
    }
  }
  left <- rows & !covered
  if (any(left)) {
    cells <- if (any(is_group)) {
      do.call(
        paste,
        c(
          lapply(vars[is_group], function(v) label(v, data[[v]][left])),
          sep = " with "
        )
      )
    } else {
      rep("the rows outside the span of the non-zero ones", sum(left))
    }
    n <- table(factor(cells, unique(cells)))
    out <- c(out, paste0(names(n), " (", as.integer(n), " rows)"))
  }
  out
}
