# emmeans support: estimation basis (default method)

The bare `flexybayes` method: reached by any fit whose engine has no
more specific override, which today is the brms backend.

## Usage

``` r
# S3 method for class 'flexybayes'
emm_basis(object, trms, xlev, grid, ...)

# S3 method for class 'flexybayes_inla'
emm_basis(object, trms, xlev, grid, ...)
```

## Arguments

- object:

  A `flexybayes_inla` fit.

- trms:

  Fixed-effect terms supplied by emmeans.

- xlev:

  Factor levels supplied by emmeans.

- grid:

  Reference grid supplied by emmeans.

- ...:

  Ignored. Present for compatibility with the generic.

## Value

A list with `X`, `bhat`, `nbasis`, `V`, `dffun`, `dfargs`, `misc`.

## Details

The table is on the scale of the linear predictor unless
`type = "response"` asks for the mean response, as for a
[`stats::glm()`](https://rdrr.io/r/stats/glm.html). A contrast on a log
or logit link then becomes a ratio or an odds ratio.

The mean of a lognormal response is `exp(eta + sigma^2 / 2)`, as
[`predict()`](https://rdrr.io/r/stats/predict.html) gives it, and the
mean of a hurdle gamma response includes its zeros. Both take `sigma` or
the probability of a zero, `hu`, at its posterior mean, and the interval
leaves out the uncertainty in it. A note under the table says so.
Contrasts of these means stay on the link scale unless
[`emmeans::regrid()`](https://rvlenth.github.io/emmeans/reference/regrid.html)
is called first. A lognormal fit with one residual standard deviation
for each level of a factor has no single mean to give and is refused
(`emmeans_response_scale_unavailable`).
