# helper-asreml-names.R, ASReml-R 4.2's variance-component names in
# flexyBayes's spelling, and ASReml's estimates on the scale flexyBayes
# reports them.
#
# ASReml names a component by its term and, inside a structured term, by
# the level or pair of levels it belongs to; it reports variances and
# covariances. flexyBayes reports standard deviations and correlations
# under the names the INLA, brms and native Stan routes share:
#
#   units!R                      sigma
#   <f>:<g>!<f>_<a>              sd_<g>__<f><a>    idh(), diag(), at(), corh()
#   <f>:<g>!<f>_<a>:<a>          sd_<g>__<f><a>    us() variance
#   <f>:<g>!<f>_<a>:<b>          cor_<g>__<f><b>__<f><a>    us() covariance
#   <f>:<g>!<f>!cor              cor_<g>__<f>      cor(), corh()
#   <f>:<g>!<f>!<a>:!<f>!<b>.cor cor_<g>__<f><b>__<f><a>    corgh() correlation
#   <f>_<a>!R                    sigma_<a>         dsum() section
#   vm(<g>, <K>)                 sd_vm_<g>         vm() known matrix
#   ide(<g>)                     sd_<g>            ide()
#   anything else, <t>           sd_<t>            id(), A:B, cor()'s one variance
#
# A separable residual ar1(f):ar1(g) is a block <f>:<g>!R, and the names in
# it are read by the block, not by their shape: <f>:<g>!<f>!cor has the
# shape of a cor() correlation and is the AR1 correlation along f.
#
#   <f>:<g>!<x>!cor              rho_<x>           AR1 correlation along x
#   <f>:<g>!<x>!var              sd_spatial        ar1v() field variance
#   <f>:<g>!R                    sd_spatial        field variance of ar1()
#   <f>:<g>!R beside !var or a per-level row   NA  the scale ASReml fixes
#                                                  at 1; flexyBayes has none
#
# ar1h()'s per-level rows <f>:<g>!<f>_<a> take the per-level rule.
#
# ASReml lists a us() covariance once, with the later level first
# (env_E2:E1), so the correlation takes the earlier level first, as the
# other routes name it. The names are those of the ASReml parity record
# (inst/extdata/asreml_parity.rds) and of the ASReml bank built for the
# native route, whose
# terms are recorded in test-stan-fit-names.R.

# The flexyBayes name of each ASReml component.
.ap_component_name <- function(term) {
  out <- paste0("sd_", term)
  out[term == "units!R"] <- "sigma"
  vm_term <- "^vm\\( *([^,() ]+) *,[^()]+\\)$"
  hit <- grepl(vm_term, term)
  out[hit] <- sub(vm_term, "sd_vm_\\1", term[hit])
  ide_term <- "^ide\\( *([^,() ]+) *\\)$"
  hit <- grepl(ide_term, term)
  out[hit] <- sub(ide_term, "sd_\\1", term[hit])
  per_level <- "^([^:!]+):([^:!]+)!\\1_([^:!]+)$"
  hit <- grepl(per_level, term)
  out[hit] <- sub(per_level, "sd_\\2__\\1\\3", term[hit])
  pair <- "^([^:!]+):([^:!]+)!\\1_([^:!]+):([^:!]+)$"
  hit <- grepl(pair, term)
  variance <- hit & sub(pair, "\\3", term) == sub(pair, "\\4", term)
  out[variance] <- sub(pair, "sd_\\2__\\1\\3", term[variance])
  covariance <- hit & !variance
  out[covariance] <- sub(
    pair,
    "cor_\\2__\\1\\4__\\1\\3",
    term[covariance]
  )
  corgh <- "^([^:!]+):([^:!]+)!\\1!([^:!]+):!\\1!([^:!]+)\\.cor$"
  hit <- grepl(corgh, term)
  out[hit] <- sub(corgh, "cor_\\2__\\1\\4__\\1\\3", term[hit])
  equicor <- "^([^:!]+):([^:!]+)!\\1!cor$"
  hit <- grepl(equicor, term)
  out[hit] <- sub(equicor, "cor_\\2__\\1", term[hit])
  section <- grepl("^[^:!]+_.+!R$", term)
  out[section] <- sub("^[^:!]+_(.+)!R$", "sigma_\\1", term[section])
  # The separable residual's blocks.
  block_r <- "^([^:!]+:[^:!]+)!R$"
  for (block in sub(block_r, "\\1", term[grepl(block_r, term)])) {
    inside <- startsWith(term, paste0(block, "!"))
    rest <- substring(term, nchar(block) + 2L)
    is_cor <- inside & grepl("^[^:!]+!cor$", rest)
    out[is_cor] <- paste0("rho_", sub("!cor$", "", rest[is_cor]))
    is_var <- inside & grepl("^[^:!]+!var$", rest)
    out[is_var] <- "sd_spatial"
    scaled <- any(is_var) || any(inside & grepl("^[^:!]+_", rest))
    out[term == paste0(block, "!R")] <- if (scaled) {
      NA_character_
    } else {
      "sd_spatial"
    }
  }
  out
}

# ASReml's estimate of each component on the scale flexyBayes reports it: a
# standard deviation for a variance, a correlation for a us() covariance
# (its covariance over the two variances' geometric mean), and a correlation
# as ASReml gives it.
.ap_component_value <- function(term, component) {
  name <- .ap_component_name(term)
  out <- sqrt(component)
  is_cor <- startsWith(name, "cor_") | startsWith(name, "rho_")
  out[is_cor] <- component[is_cor]
  pair <- "^([^:!]+):([^:!]+)!\\1_([^:!]+):([^:!]+)$"
  is_cor[is.na(is_cor)] <- FALSE
  cov <- is_cor & grepl(pair, term)
  for (k in which(cov)) {
    head <- sub(pair, "\\1:\\2!\\1_", term[[k]])
    a <- sub(pair, "\\3", term[[k]])
    b <- sub(pair, "\\4", term[[k]])
    v <- component[match(paste0(head, c(a, b), ":", c(a, b)), term)]
    out[[k]] <- component[[k]] / sqrt(v[[1L]] * v[[2L]])
  }
  stats::setNames(out, name)
}

# The flexyBayes name of each component of a chol(f):g fit. ASReml names
# them as it names us(f):g, `<f>:<g>!<f>_<a>:<b>` with a at or after b, and
# holds the Cholesky parameters of G = U D U' there: U[a, b] for a > b and
# D[a] for a = b. flexyBayes names them `U_<g>__<f><a>__<f><b>` and
# `D_<g>__<f><a>`, apart from us()'s SDs and correlations.
.ap_chol_component_name <- function(term) {
  out <- .ap_component_name(term)
  pair <- "^([^:!]+):([^:!]+)!\\1_([^:!]+):([^:!]+)$"
  hit <- grepl(pair, term)
  diagonal <- hit & sub(pair, "\\3", term) == sub(pair, "\\4", term)
  out[diagonal] <- sub(pair, "D_\\2__\\1\\3", term[diagonal])
  below <- hit & !diagonal
  out[below] <- sub(pair, "U_\\2__\\1\\3__\\1\\4", term[below])
  out
}
