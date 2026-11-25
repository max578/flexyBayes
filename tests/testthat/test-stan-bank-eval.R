# The bank-evaluation gate of the native Stan route, no sampling: each row's
# program, evaluated at ASReml's banked variance
# parameters with its latent block integrated out and the REML term
# computed in R, gives ASReml's restricted log-likelihood within 1e-4, on
# two banked data sets per row (chol(f, k): one simulated set, two orders). The machinery and the rows (spelling, data
# set, banked fit, parameter map, dense V) are in helper-stan-bank.R, with
# the referees and the verdict of the referee rule for the rows whose ASReml report
# lies off its own banked parameters. The live gate takes about ten minutes
# (one compile per row) and runs in the long tier.
#
# The banked values are transcribed here at 17 significant digits from
# `fit$varcomp$component` and `fit$loglik` of the ASReml-R 4.2.0.482 fits of
# the ASReml bank built for the native route, an earlier structures bank
# (33_d07_us, 35_metsim_us), the stored oracle scenarios 03, 04 and 05
# (inst/validation/asreml-4.2, ASReml-R 4.2.0.392) and the re-bank of
# chol(env, k):gen on a simulated set (chol1_cholsim at a tight criterion,
# chol2_cholsim at ASReml's own convergence, ASReml-R 4.2.0.482). Each frame
# the helper builds was checked against the digest its bank stored.
#
# Rows read through another spelling, as the native route lowers them:
# idv(rep) through id(rep); rep:block and env:rep through one pasted factor
# (the same iid model); diag() and at() through idh()'s banked fits as well
# as their own; the nugget-free ar1(colf):ar1(rowf) residual on nin at the
# ar1v() fit's values, ar1v() being that model with ASReml's scale R fixed
# at 1. str(), corgh() and the full-order chol() are not in the gate yet.

.be_bank <- list(
  `id_john` = list(
    loglik = 10.329742846285676,
    vc = c(
      `rep` = 0.11396119200237287,
      `rep:block` = 0.061951831542049453,
      `units!R` = 0.08523611933510665
    )
  ),
  `idv_john` = list(
    loglik = 10.329742846285676,
    vc = c(
      `rep!rep` = 0.11396119200237287,
      `rep:block` = 0.061951831542049453,
      `units!R` = 0.08523611933510665
    )
  ),
  `id_serp` = list(
    loglik = -1101.5841618272293,
    vc = c(
      `rep` = 7809.7103790408692,
      `colf:rowf!R` = 15577.061509633513,
      `colf:rowf!colf!cor` = 0.38722123528185393,
      `colf:rowf!rowf!cor` = 0.8815410719679454
    )
  ),
  `idv_serp` = list(
    loglik = -1101.5841618272293,
    vc = c(
      `rep!rep` = 7809.7103790408692,
      `colf:rowf!R` = 15577.061509633513,
      `colf:rowf!colf!cor` = 0.38722123528185393,
      `colf:rowf!rowf!cor` = 0.8815410719679454
    )
  ),
  `ar1v_serp` = list(
    loglik = -1101.5841881260449,
    vc = c(
      `rep` = 7819.9623468333793,
      `colf:rowf!R` = 1,
      `colf:rowf!colf!cor` = 0.38717905598064545,
      `colf:rowf!colf!var` = 15591.969544234043,
      `colf:rowf!rowf!cor` = 0.88152101406876138
    )
  ),
  `ar1v_nin` = list(
    loglik = -399.32379013656669,
    vc = c(
      `rep` = 1.279817875492785e-05,
      `colf:rowf!R` = 1,
      `colf:rowf!colf!cor` = 0.65546606017516018,
      `colf:rowf!colf!var` = 48.708834374906296,
      `colf:rowf!rowf!cor` = 0.43750410106537657
    )
  ),
  `ar1h_serp` = list(
    loglik = -1091.4963082702618,
    vc = c(
      `rep` = 0.0024271034406407703,
      `colf:rowf!R` = 1,
      `colf:rowf!colf!cor` = 0.45973393417652086,
      `colf:rowf!colf_1` = 12832.624813381055,
      `colf:rowf!colf_2` = 41165.255987444427,
      `colf:rowf!colf_3` = 6736.3402084588379,
      `colf:rowf!colf_4` = 21174.347450505644,
      `colf:rowf!colf_5` = 17078.610638100461,
      `colf:rowf!colf_6` = 35518.049659071788,
      `colf:rowf!colf_7` = 26450.460064753679,
      `colf:rowf!colf_8` = 20495.058458462729,
      `colf:rowf!colf_9` = 10614.496929109266,
      `colf:rowf!colf_10` = 20891.399952346521,
      `colf:rowf!colf_11` = 7969.4555407036751,
      `colf:rowf!colf_12` = 5427.1105039238701,
      `colf:rowf!colf_13` = 22196.114167023617,
      `colf:rowf!colf_14` = 10468.302068907687,
      `colf:rowf!colf_15` = 31606.380762639485,
      `colf:rowf!rowf!cor` = 0.89846205510642041
    )
  ),
  `ar1h_nin` = list(
    loglik = -378.17870587260938,
    vc = c(
      `rep` = 6.231940349260877e-06,
      `colf:rowf!R` = 1,
      `colf:rowf!colf!cor` = 0.66162510216526882,
      `colf:rowf!colf_1` = 59.900754352938606,
      `colf:rowf!colf_2` = 77.13259284851047,
      `colf:rowf!colf_3` = 82.270804977120719,
      `colf:rowf!colf_4` = 111.9654987497798,
      `colf:rowf!colf_5` = 66.722051248372395,
      `colf:rowf!colf_6` = 35.015211616187635,
      `colf:rowf!colf_7` = 71.048675538081028,
      `colf:rowf!colf_8` = 25.408218720964978,
      `colf:rowf!colf_9` = 35.191418635914665,
      `colf:rowf!colf_10` = 0.52025454004056215,
      `colf:rowf!colf_11` = 24.058131887710932,
      `colf:rowf!colf_12` = 16.256963293233721,
      `colf:rowf!colf_13` = 35.434624127148673,
      `colf:rowf!colf_14` = 72.134096575622593,
      `colf:rowf!colf_15` = 32.256328558747349,
      `colf:rowf!colf_16` = 17.417794083937927,
      `colf:rowf!colf_17` = 29.727947830073248,
      `colf:rowf!colf_18` = 88.156800927070407,
      `colf:rowf!colf_19` = 44.052076702708433,
      `colf:rowf!colf_20` = 46.422509577636085,
      `colf:rowf!colf_21` = 12.775388729740985,
      `colf:rowf!colf_22` = 41.311922894294206,
      `colf:rowf!rowf!cor` = 0.47360100696585528
    )
  ),
  `idh_d07` = list(
    loglik = -1967.4041753339491,
    vc = c(
      `env:gen!env_C1` = 6.2087035574849603,
      `env:gen!env_C2` = 20.768204198171237,
      `env:gen!env_C3` = 51.594549519911446,
      `units!R` = 320.69019357189399
    )
  ),
  `idh_das4` = list(
    loglik = -343.19929065656748,
    vc = c(
      `env:rep` = 0.015727361325235101,
      `env:gen!env_E1` = 0.53609680351477651,
      `env:gen!env_E2` = 0.049397198841573391,
      `env:gen!env_E3` = 0.15686918546100251,
      `env:gen!env_E4` = 0.76602983533431612,
      `units!R` = 0.7765115770308757
    )
  ),
  `us_das4` = list(
    loglik = -326.17998534321697,
    vc = c(
      `env:rep` = 0.016257515385850192,
      `env:gen!env_E1:E1` = 0.5585097178720787,
      `env:gen!env_E2:E1` = 0.24758326161717412,
      `env:gen!env_E2:E2` = 0.12215083115486448,
      `env:gen!env_E3:E1` = 0.21026095215044613,
      `env:gen!env_E3:E2` = 0.10092237178066088,
      `env:gen!env_E3:E3` = 0.16781951475845011,
      `env:gen!env_E4:E1` = 0.18553859430846401,
      `env:gen!env_E4:E2` = 0.16500461444758008,
      `env:gen!env_E4:E3` = 0.2071441643203602,
      `env:gen!env_E4:E4` = 0.77702137163769569,
      `units!R` = 0.7473386812226317
    )
  ),
  `cor_d07` = list(
    loglik = -1958.8387908119898,
    vc = c(
      `env:gen` = 41.702180544815242,
      `env:gen!env!cor` = 0.99876543209876545,
      `units!R` = 305.33423649930643
    )
  ),
  `cor_das4` = list(
    loglik = -343.73429165449068,
    vc = c(
      `env:rep` = 0.01572839001760586,
      `env:gen` = 0.37712287253449484,
      `env:gen!env!cor` = 0.50653125497423601,
      `units!R` = 0.77656236726261352
    )
  ),
  `corh_d07` = list(
    loglik = -1957.6652889827701,
    vc = c(
      `env:gen!env!cor` = 0.99876543209876545,
      `env:gen!env_C1` = 23.128969006134263,
      `env:gen!env_C2` = 41.21190530520267,
      `env:gen!env_C3` = 68.333941117054934,
      `units!R` = 302.83588737519403
    )
  ),
  `corh_das4` = list(
    loglik = -331.93245336810219,
    vc = c(
      `env:rep` = 0.016137437067443267,
      `env:gen!env!cor` = 0.52875881430740235,
      `env:gen!env_E1` = 0.54337207514045061,
      `env:gen!env_E2` = 0.10940528852170824,
      `env:gen!env_E3` = 0.17887419118760864,
      `env:gen!env_E4` = 0.78573186398300743,
      `units!R` = 0.75446147669451613
    )
  ),
  `vm_ide_vmsim` = list(
    loglik = -232.42070038976732,
    vc = c(
      `rep` = 0.16623404427704511,
      `vm(gen, Kinv)` = 1.1449307174303305,
      `ide(gen)` = 4.4741163798723502e-07,
      `units!R` = 1.056968558978977
    )
  ),
  `vm_ide_vmsim2` = list(
    loglik = -143.27757309118107,
    vc = c(
      `rep` = 0.036957523975707542,
      `vm(gen, Kinv)` = 0.47648888155686042,
      `ide(gen)` = 0.59329310911727251,
      `units!R` = 1.3392202691779578
    )
  ),
  `33_d07_us` = list(
    loglik = -1957.7333666790898,
    vc = c(
      `env:gen!env_C1:C1` = 23.84220361226965,
      `env:gen!env_C2:C1` = 30.659627084947164,
      `env:gen!env_C2:C2` = 41.664940158898972,
      `env:gen!env_C3:C1` = 39.561641502000739,
      `env:gen!env_C3:C2` = 52.936697878923994,
      `env:gen!env_C3:C3` = 68.670026525175516,
      `units!R` = 302.42197002265698
    )
  ),
  `35_metsim_us` = list(
    loglik = -367.67655950000335,
    vc = c(
      `env:gen!env_E1:E1` = 0.72330099774994971,
      `env:gen!env_E2:E1` = 0.99503243721400325,
      `env:gen!env_E2:E2` = 1.4172931255082717,
      `env:gen!env_E3:E1` = 0.47716674287751915,
      `env:gen!env_E3:E2` = 0.7745791298349729,
      `env:gen!env_E3:E3` = 0.82523316894525944,
      `units!R` = 2.1541439203202275
    )
  ),
  `03_diag_gxe` = list(
    loglik = -3998.1932981685759,
    vc = c(
      `env:gen!env_C1` = 1.5990738380858749e-05,
      `env:gen!env_C2` = 3.2843499423226685,
      `env:gen!env_C3` = 34.11066849922743,
      `env:gen!env_C4` = 1.7058620120399582e-05,
      `env:gen!env_C5` = 3.7726089718263687,
      `env:gen!env_C6` = 29.688220514627769,
      `units!R` = 373.14142379215127
    )
  ),
  `04_dsum_residual` = list(
    loglik = 56.230938717069336,
    vc = c(
      `gen` = 0.12829133639760937,
      `env_BH93!R` = 0.18830959273631698,
      `env_EA93!R` = 0.065253409198549245,
      `env_HW93!R` = 0.13263044607830149,
      `env_ID93!R` = 0.046104346384435647,
      `env_KE93!R` = 0.34270761930622673,
      `env_NN93!R` = 0.058800157874625704,
      `env_OA93!R` = 0.39459562198291154,
      `env_RN93!R` = 0.10735186398330022,
      `env_WP93!R` = 0.037451797290873244
    )
  ),
  `05_combined_met` = list(
    loglik = -3959.6016237026811,
    vc = c(
      `env:gen!env_C1` = 13.366167500482984,
      `env:gen!env_C2` = 22.609481409092581,
      `env:gen!env_C3` = 42.595740149029325,
      `env:gen!env_C4` = 26.133538254324275,
      `env:gen!env_C5` = 57.921080138198413,
      `env:gen!env_C6` = 0.00024650992996440307,
      `env_C1!R` = 299.2175071352878,
      `env_C2!R` = 315.16602940104195,
      `env_C3!R` = 347.68620885416601,
      `env_C4!R` = 266.15465715104165,
      `env_C5!R` = 210.69601030208861,
      `env_C6!R` = 709.11931441780189
    )
  ),
  `chol1_cholsim` = list(
    loglik = -432.84692026187184,
    vc = c(
      `env:gen!env_E1:E1` = 1.7460000455902873,
      `env:gen!env_E2:E1` = 0.76258154845230353,
      `env:gen!env_E2:E2` = 1.477237177701094,
      `env:gen!env_E3:E2` = -0.39733016006359562,
      `env:gen!env_E3:E3` = 1.8790713776102255,
      `env:gen!env_E4:E3` = 0.72310489212152695,
      `env:gen!env_E4:E4` = 0.69807752034811621,
      `env:gen!env_E5:E4` = 0.62364851824068701,
      `env:gen!env_E5:E5` = 1.5595405761653984,
      `units!R` = 0.52240112014356355
    )
  ),
  `chol2_cholsim` = list(
    loglik = -431.3315376062115,
    vc = c(
      `env:gen!env_E1:E1` = 1.7460000367018165,
      `env:gen!env_E2:E1` = 0.83592053770078545,
      `env:gen!env_E2:E2` = 1.425136618812834,
      `env:gen!env_E3:E1` = -0.212862634939083,
      `env:gen!env_E3:E2` = -0.39522403722419042,
      `env:gen!env_E3:E3` = 1.8775251050417052,
      `env:gen!env_E4:E2` = -0.07114787918347093,
      `env:gen!env_E4:E3` = 0.73958441240621964,
      `env:gen!env_E4:E4` = 0.6611418665146872,
      `env:gen!env_E5:E3` = 0.06072200192568733,
      `env:gen!env_E5:E4` = 0.59073296390982122,
      `env:gen!env_E5:E5` = 1.593410687092341,
      `units!R` = 0.52240187516130976
    )
  )
)

# The evaluations where ASReml's reported log-likelihood lies more than 1e-4
# below the REML value of its own banked parameters, by the program and by
# the dense formula alike (us: ASReml modified the update to keep G
# positive definite at every iteration; ar1h: the rep variance at its
# bound). The referee rule reads each of them against a referee once
# the pre-stated test has failed: .sb_referees() and .sb_verdict() in the
# helper hold the referees and the verdict.
.be_ruled <- names(.sb_referees())

# Every row's evaluation, with the planted defects of its parameter map and,
# for a row read against a second program, the program at that program's
# solution, is run once per session: each row compiles its program and its
# model methods.
.be_cache <- new.env()
.be_results <- function() {
  if (!is.null(.be_cache$results)) {
    return(.be_cache$results)
  }
  specs <- .sb_specs()
  plants <- .sb_plants(specs)
  referees <- .sb_referees()
  .be_cache$results <- lapply(specs, function(spec) {
    key <- .sb_key(spec)
    mine <- Filter(function(p) identical(p$key, key), plants)
    maps <- c(list(spec$native), lapply(mine, `[[`, "map"))
    bank <- .be_bank[[spec$fit]]
    vcs <- rep(list(bank$vc), length(maps))
    at_referee <- identical(referees[[key]]$route, "referee")
    if (at_referee) {
      vcs <- c(vcs, list(referees[[key]]$vc))
      maps <- c(maps, list(spec$native))
    }
    ev <- .sb_evaluate(spec, vcs, maps)
    list(
      key = key,
      row = spec$row,
      data = spec$data,
      fit = spec$fit,
      loglik = bank$loglik,
      main = ev[[1L]],
      plants = Map(
        function(p, e) list(class = p$class, reml_native = e$reml_native),
        mine,
        ev[1L + seq_along(mine)]
      ),
      referee = if (at_referee) ev[[length(ev)]]
    )
  })
  .be_cache$results
}

# The verdict of every evaluation, as the gate prints it.
.be_verdict <- function() {
  referees <- .sb_referees()
  out <- do.call(
    rbind,
    lapply(.be_results(), function(r) .sb_verdict(r, referees[[r$key]]))
  )
  rownames(out) <- NULL
  out
}


# Engine-free ------------------------------------------------------------------

test_that("each row of the gate reads a transcribed fit on two data sets", {
  specs <- .sb_specs()
  expect_true(all(vapply(specs, function(s) s$fit %in% names(.be_bank), TRUE)))
  rows <- vapply(specs, `[[`, "", "row")
  data_sets <- tapply(vapply(specs, `[[`, "", "data"), rows, function(x) {
    length(unique(x))
  })
  # chol(f, k) is read on one simulated data set at two orders, k = 1 and
  # k = 2 (cairn 2026-11-22 chol-k-bank-gate-on-cholsim): on the real sets
  # the banded REML maximum needs a negative D.
  one_set <- "chol(f,k)"
  expect_true(all(data_sets[setdiff(names(data_sets), one_set)] >= 2L))
  expect_identical(unname(data_sets[[one_set]]), 1L)
  expect_identical(sum(rows == one_set), 2L)
  plants <- .sb_plants(specs)
  expect_true(all(
    vapply(plants, function(p) p$key %in% vapply(specs, .sb_key, ""), TRUE)
  ))
})

test_that("the dense V at the banked values gives ASReml's REML log-likelihood", {
  skip_on_cran()
  skip_if_not_installed("agridat")
  # The R map alone, without the program: a wrong transcription or a wrong
  # dense V fails here first.
  for (spec in .sb_specs()) {
    frame <- .sb_frame(spec$data)
    d <- .sb_analysis_frame(frame, spec)
    bank <- .be_bank[[spec$fit]]
    dense <- .sb_dense_reml(spec, bank$vc, d, frame$K)
    gap <- dense$reml_dense - bank$loglik
    if (.sb_key(spec) %in% .be_ruled) {
      expect_gt(gap, 1e-4, label = .sb_key(spec))
      expect_lt(gap, 1e-3, label = .sb_key(spec))
    } else {
      expect_lt(abs(gap), 1e-4, label = .sb_key(spec))
    }
  }
})

test_that("each ruled row has a referee whose solution gives its reported value", {
  skip_if_not_installed("agridat")
  referees <- .sb_referees()
  specs <- .sb_specs()
  keys <- vapply(specs, .sb_key, "")
  rows <- vapply(specs, `[[`, "", "row")
  # The ruling covers every us and ar1h evaluation and no other.
  expect_setequal(names(referees), keys[rows %in% c("us", "ar1h")])
  expect_true(all(
    vapply(referees, `[[`, "", "route") ==
      ifelse(startsWith(names(referees), "us/"), "referee", "dense_oracle")
  ))
  # The dense formula at each transcribed solution: within R1's 1e-4 of the
  # referee's report on the referee route, and equal to the dense optimum's
  # own value on the dense-oracle route.
  for (key in names(referees)) {
    ref <- referees[[key]]
    spec <- specs[[match(key, keys)]]
    d <- .sb_analysis_frame(.sb_frame(spec$data), spec)
    gap <- .sb_dense_reml(spec, ref$vc, d)$reml_dense - ref$loglik
    tol <- if (identical(ref$route, "referee")) 1e-4 else 1e-8
    expect_lt(abs(gap), tol, label = paste(key, ref$referee))
  }
})


# The gate, long tier ----------------------------------------------------------

test_that("each row's program at ASReml's banked values gives its REML log-likelihood", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  for (r in .be_results()) {
    # The program and the dense formula agree far inside the gate, and the
    # Newton step reached the latent block's maximum, on every row.
    expect_lt(abs(r$main$reml_native - r$main$reml_dense), 1e-6, label = r$key)
    expect_lt(abs(r$main$newton_gap), 1e-6, label = r$key)
    # The pre-stated test. A ruled row that fails it is read in the two
    # tests that follow.
    if (!r$key %in% .be_ruled) {
      expect_lt(abs(r$main$reml_native - r$loglik), 1e-4, label = r$key)
    }
  }
})

test_that("us fits that fail the pre-stated test meet referee conditions R1 and R2", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  verdict <- .be_verdict()
  us <- verdict[verdict$row == "us", ]
  expect_identical(nrow(us), 3L)
  for (i in seq_len(nrow(us))) {
    v <- us[i, ]
    if (v$pre_stated) {
      next
    }
    label <- sprintf(
      "%s/%s/%s [%s, %s]",
      v$row,
      v$data,
      v$fit,
      v$evidence,
      v$referee
    )
    expect_identical(v$evidence, "referee conditions R1 and R2", label = label)
    # R1: the program at the referee's solution gives the referee's value.
    expect_lte(abs(v$r1_gap), 1e-4, label = paste(label, "R1"))
    # R2: ASReml's parameters are no better than the referee's solution.
    expect_lte(v$excess_over_referee, 1e-4, label = paste(label, "R2"))
    expect_lte(v$native_minus_dense, 1e-8, label = paste(label, "dense"))
  }
})

test_that("ar1h is accepted as a dense-oracle deviation, weaker evidence than a second program", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  verdict <- .be_verdict()
  ar1h <- verdict[verdict$row == "ar1h", ]
  expect_identical(nrow(ar1h), 2L)
  for (i in seq_len(nrow(ar1h))) {
    v <- ar1h[i, ]
    if (v$pre_stated) {
      next
    }
    label <- sprintf("%s/%s/%s [%s]", v$row, v$data, v$fit, v$evidence)
    expect_identical(
      v$evidence,
      "dense-oracle deviation, weaker evidence: no second program",
      label = label
    )
    # The program is the dense formula at ASReml's parameters, and the dense
    # REML maximised from ASReml's point is at or above it.
    expect_lte(v$native_minus_dense, 1e-8, label = paste(label, "dense"))
    expect_lte(v$excess_over_referee, 0, label = paste(label, "optimum"))
  }
})

test_that("each condition of the referee rule fails on its planted defect", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  referees <- .sb_referees()
  ruled <- Filter(function(r) r$key %in% .be_ruled, .be_results())
  expect_length(ruled, length(.be_ruled))
  caught <- list()
  for (r in ruled) {
    ref <- referees[[r$key]]
    expect_identical(.sb_verdict(r, ref)$verdict, "PASS", label = r$key)
    for (p in Filter(
      function(p) identical(p$route, ref$route),
      .sb_referee_plants()
    )) {
      planted <- p$apply(r, ref)
      v <- .sb_verdict(planted$r, planted$ref)
      label <- paste(r$key, p$class)
      expect_identical(v$verdict, "FAIL", label = label)
      expect_false(p$holds(v), label = label)
      caught[[length(caught) + 1L]] <- data.frame(
        plant = p$class,
        v[c("fit", "r1_gap", "excess_over_referee", "native_minus_dense")],
        verdict = v$verdict
      )
    }
  }
  withr::with_options(
    list(width = 250, digits = 6),
    print(do.call(rbind, caught))
  )
  # Two conditions per ruled fit, each with its own defect.
  expect_length(caught, 2L * length(.be_ruled))
})

test_that("the gate fails on a planted defect in each parameter map", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  results <- .be_results()
  n_plants <- 0L
  for (r in results) {
    for (p in r$plants) {
      n_plants <- n_plants + 1L
      expect_gt(
        abs(p$reml_native - r$loglik),
        1e-4,
        label = paste(r$key, p$class)
      )
    }
  }
  expect_identical(n_plants, length(.sb_plants(.sb_specs())))
})

test_that("the gate's verdict passes every row, ar1h as weaker evidence", {
  skip_on_cran()
  skip_if_not_long_tier()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  verdict <- .be_verdict()
  withr::with_options(list(width = 250, digits = 6), print(verdict))
  # FLEXYBAYES_BANK_VERDICT names a file for the table.
  path <- Sys.getenv("FLEXYBAYES_BANK_VERDICT")
  if (nzchar(path)) {
    utils::write.table(
      verdict,
      path,
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  expect_identical(nrow(verdict), length(.sb_specs()))
  label <- sprintf(
    "%s/%s/%s [%s]",
    verdict$row,
    verdict$data,
    verdict$fit,
    verdict$evidence
  )
  for (i in seq_len(nrow(verdict))) {
    expect_identical(verdict$verdict[[i]], "PASS", label = label[[i]])
  }
  expect_true(all(grepl(
    "weaker evidence",
    verdict$evidence[verdict$row == "ar1h" & !verdict$pre_stated],
    fixed = TRUE
  )))
})
