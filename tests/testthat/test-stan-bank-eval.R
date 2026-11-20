# The bank-evaluation gate of the native Stan route, no sampling (unit 2.3,
# design D6): each P2 row's program, evaluated at ASReml's banked variance
# parameters with its latent block integrated out and the REML term
# computed in R, gives ASReml's restricted log-likelihood within 1e-4, on
# two banked data sets per row. The machinery and the rows (spelling, data
# set, banked fit, parameter map, dense V) are in helper-stan-bank.R.
#
# The banked values are transcribed here at 17 significant digits from
# `fit$varcomp$component` and `fit$loglik` of the ASReml-R 4.2.0.482 fits of
# the unit 2.3 bank (run 20261119_131843), the 18 Nov structures bank
# (33_d07_us, 35_metsim_us) and the stored oracle scenarios 03, 04 and 05
# (inst/validation/asreml-4.2, ASReml-R 4.2.0.392). Each frame the helper
# builds was checked against the digest its bank stored.
#
# Rows read through another spelling, as the native route lowers them:
# idv(rep) through id(rep); rep:block and env:rep through one pasted factor
# (the same iid model); diag() and at() through idh()'s banked fits as well
# as their own; the nugget-free ar1(colf):ar1(rowf) residual on nin at the
# ar1v() fit's values, ar1v() being that model with ASReml's scale R fixed
# at 1. str(), corgh() and chol() are not in the gate yet.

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
  )
)

# The evaluations where ASReml's reported log-likelihood lies more than 1e-4
# below the REML value of its own banked parameters, by the program and by
# the dense formula alike (us: ASReml modified the update to keep G
# positive definite at every iteration; ar1h: the rep variance at its
# bound). They fail the gate as stated; which reference they are read
# against instead is for the gate's owner to rule, as unit 2.2's D5 was.
# Until then they are pinned as measured, so a change in the program, the
# map or the transcription still fails here.
.be_open <- c(
  "us/dasilva4/us_das4",
  "us/metsim/35_metsim_us",
  "us/d07/33_d07_us",
  "ar1h/serp/ar1h_serp",
  "ar1h/nin/ar1h_nin"
)

# Every row's evaluation, with the planted defects of its parameter map, is
# run once per session: each row compiles its program and its model methods.
.be_cache <- new.env()
.be_results <- function() {
  if (!is.null(.be_cache$results)) {
    return(.be_cache$results)
  }
  specs <- .sb_specs()
  plants <- .sb_plants(specs)
  .be_cache$results <- lapply(specs, function(spec) {
    mine <- Filter(function(p) identical(p$key, .sb_key(spec)), plants)
    maps <- c(list(spec$native), lapply(mine, `[[`, "map"))
    bank <- .be_bank[[spec$fit]]
    ev <- .sb_evaluate(spec, rep(list(bank$vc), length(maps)), maps)
    list(
      key = .sb_key(spec),
      loglik = bank$loglik,
      main = ev[[1L]],
      plants = Map(
        function(p, e) list(class = p$class, reml_native = e$reml_native),
        mine,
        ev[-1L]
      )
    )
  })
  .be_cache$results
}


# Engine-free ------------------------------------------------------------------

test_that("each row of the gate reads a transcribed fit on two data sets", {
  specs <- .sb_specs()
  expect_true(all(vapply(specs, function(s) s$fit %in% names(.be_bank), TRUE)))
  rows <- vapply(specs, `[[`, "", "row")
  data_sets <- tapply(vapply(specs, `[[`, "", "data"), rows, function(x) {
    length(unique(x))
  })
  expect_true(all(data_sets >= 2L))
  plants <- .sb_plants(specs)
  expect_true(all(
    vapply(plants, function(p) p$key %in% vapply(specs, .sb_key, ""), TRUE)
  ))
})

test_that("the dense V at the banked values gives ASReml's REML log-likelihood", {
  skip_if_not_installed("agridat")
  # The R map alone, without the program: a wrong transcription or a wrong
  # dense V fails here first.
  for (spec in .sb_specs()) {
    frame <- .sb_frame(spec$data)
    d <- .sb_analysis_frame(frame, spec)
    bank <- .be_bank[[spec$fit]]
    dense <- .sb_dense_reml(spec, bank$vc, d, frame$K)
    gap <- dense$reml_dense - bank$loglik
    if (.sb_key(spec) %in% .be_open) {
      expect_gt(gap, 1e-4, label = .sb_key(spec))
      expect_lt(gap, 1e-3, label = .sb_key(spec))
    } else {
      expect_lt(abs(gap), 1e-4, label = .sb_key(spec))
    }
  }
})


# The gate ---------------------------------------------------------------------

test_that("each row's program at ASReml's banked values gives its REML log-likelihood", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  for (r in .be_results()) {
    if (r$key %in% .be_open) {
      next
    }
    expect_lt(abs(r$main$reml_native - r$loglik), 1e-4, label = r$key)
    # The program and the dense formula agree far inside the gate, and the
    # Newton step reached the latent block's maximum.
    expect_lt(abs(r$main$reml_native - r$main$reml_dense), 1e-6, label = r$key)
    expect_lt(abs(r$main$newton_gap), 1e-6, label = r$key)
  }
})

test_that("the open rows sit above ASReml's report by the measured gap", {
  skip_on_cran()
  skip_if_no_native_stan()
  skip_if_not_installed("agridat")
  withr::local_options(flexyBayes.stan_cache_dir = withr::local_tempdir())
  results <- Filter(function(r) r$key %in% .be_open, .be_results())
  expect_length(results, length(.be_open))
  for (r in results) {
    # The program is the dense formula here too; the value of ASReml's own
    # parameters is above its report by 4e-4 to 1e-3, never below it.
    expect_lt(abs(r$main$reml_native - r$main$reml_dense), 1e-6, label = r$key)
    gap <- r$main$reml_native - r$loglik
    expect_gt(gap, 1e-4, label = r$key)
    expect_lt(gap, 1e-3, label = r$key)
  }
})

test_that("the gate fails on a planted defect in each parameter map", {
  skip_on_cran()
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
