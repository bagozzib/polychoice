# The battery of IIA tests

Runs
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)
(its difference and joint forms),
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md),
and
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
(Q1 in both its forms) on one fitted
[`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md) model
and collects the results in one table. See the individual tests for
definitions and caveats; in particular, with case-specific covariates
only, every test draws its power from the covariates' nonlinear
information, and the tests are not powerful against every departure from
IIA.

## Usage

``` r
iia_tests(
  object,
  drop = NULL,
  splits = 10L,
  seed = NULL,
  pairs = c("all", "base"),
  base = NULL
)
```

## Arguments

- object:

  A fitted
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md)
  model with at least three alternatives. A fit with diverging
  coefficients (separation) draws a warning. The Hausman-McFadden and
  Fok-Paap \\Q_1\\ rows leave the diverging directions out of their
  comparisons, with their degrees of freedom reduced, and the printed
  table says so (see
  [`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)
  and
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md));
  \\Q_2\\ is not computed, and the Small-Hsiao rows compare estimates
  that do not exist and can reject spuriously.

- drop:

  Alternatives for the Hausman-McFadden and Small-Hsiao tests; default
  all.

- splits:

  Number of Small-Hsiao half-splits (default 10; the battery reports the
  median statistic over splits with the chi-square p-value of that
  median, a descriptive figure).

- seed:

  Optional seed for the Small-Hsiao splits.

- pairs:

  Pairs for the Fok-Paap tests (`"all"` or `"base"`).

- base:

  For `pairs = "base"`, the base of the pairs (see
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md));
  default the most chosen alternative.

## Value

A data frame of class `"iia_battery"` with `test`, `alternative`
(dropped; blank for the pairwise tests), `statistic`, `df`, `p.value`,
`psd` (whether the Hausman-McFadden covariance difference is positive
semidefinite; `NA` where it does not apply), and `share_separated` (for
the Small-Hsiao rows, the share of half-sample splits with a separated
fit; `NA` otherwise). Its `"note"` attribute, printed with it, gives the
psd caveat, which rows a clustered fit makes cluster-robust, and the
bound on Q2. The Fok-Paap rows are Q1 in both its forms, Fok and Paap's
covariance difference (the default of
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md))
and the joint form, positive semi-definite by construction, and Q2 by
the continuously updated estimator; run
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
for the other GMM estimators. Vijverberg's fitted form of the
Hausman-McFadden test is not in the battery: with case-specific
covariates only it can be far from its chi-square reference (see
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)).

## See also

[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md),
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)

Other IIA tests:
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md),
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md),
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md),
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)

## Examples

``` r
set.seed(1)
d <- rmnl(1500, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
iia_tests(mnl(y ~ x1 + x2, data = d), seed = 1)
#> Tests of IIA / misspecification of the multinomial logit 
#>                                       test alternative statistic df p.value
#>              Hausman-McFadden (difference)           a     3.749  6  0.7106
#>              Hausman-McFadden (difference)           b     4.574  6  0.5995
#>              Hausman-McFadden (difference)           c    10.549  6  0.1033
#>              Hausman-McFadden (difference)           d     4.144  6  0.6573
#>                   Hausman-McFadden (joint)           a     6.888  6  0.3313
#>                   Hausman-McFadden (joint)           b     6.262  6  0.3945
#>                   Hausman-McFadden (joint)           c     5.407  6  0.4928
#>                   Hausman-McFadden (joint)           d     5.755  6  0.4512
#>           Small-Hsiao (median over splits)           a     4.604  6  0.5956
#>           Small-Hsiao (median over splits)           b     4.507  6  0.6084
#>           Small-Hsiao (median over splits)           c     5.409  6  0.4926
#>           Small-Hsiao (median over splits)           d     3.881  6  0.6927
#>       Fok-Paap CL Hausman (Q1, difference)                 5.970  9  0.7429
#>            Fok-Paap CL Hausman (Q1, joint)                 8.593  9  0.4757
#>  Fok-Paap GMM overidentification (Q2, cue)                15.441  9  0.0795
#>    psd share_separated
#>   TRUE              NA
#>   TRUE              NA
#>  FALSE              NA
#>  FALSE              NA
#>   TRUE              NA
#>   TRUE              NA
#>   TRUE              NA
#>   TRUE              NA
#>     NA               0
#>     NA               0
#>     NA               0
#>     NA               0
#>  FALSE              NA
#>   TRUE              NA
#>     NA              NA
#> Note: psd = FALSE: the covariance difference is not positive semi-definite. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap), though violations of IIA can also give negative values; a positive one is unreliable (the difference forms over-reject). 
#> Small-Hsiao (median over splits): descriptive, not a test at its level (under IIA the median of ten p-values is rarely below 0.05); for the test, run one split with its seed fixed in advance (small_hsiao(m, seed = ), or iia_tests(m, splits = 1, seed = )).
```
