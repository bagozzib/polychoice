# Fok-Paap tests of multinomial logit misspecification

The two tests of Fok and Paap (2025), built on the property that under
the multinomial logit the choice between any two alternatives \\j, m\\,
given that one of them is chosen, is a binary logit in the utility
difference \\V_j - V_m\\. Pairs are the \\J - 1\\ base pairs or all
\\J(J-1)/2\\ pairs.

## Usage

``` r
fp_tests(
  object,
  pairs = c("all", "base"),
  tests = c("cl", "gmm"),
  gmm = c("cue", "two-step", "iterated", "projected"),
  vcov = c("difference", "joint"),
  maxit = 200L,
  base = NULL
)
```

## Arguments

- object:

  A fitted
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md)
  model with at least three alternatives. A fit with diverging
  coefficients (separation) draws a warning. Along a diverging direction
  neither estimator has an estimate, so \\Q_1\\ leaves those directions
  out: the composite-likelihood estimator keeps the fit's values along
  them, the two estimators are compared on the other directions, and the
  degrees of freedom are reduced by their number
  (`attr(, "details")$q1_left_out` names the coefficients that move
  along them and `$q1_left_out_rank` counts the directions; a separated
  reference cell is one direction through an intercept and a dummy,
  whose sum stays in the comparison). The statistic then does not depend
  on where the optimizer stopped. \\Q_2\\ is not computed (`NA`): its
  moment conditions have no finite solution along a diverging direction,
  and the moments at the point where the optimizer stopped depend on
  that point. In
  [`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
  a replicate that separates has fewer degrees of freedom than the
  observed statistic it is compared with.

- pairs:

  `"all"` (default) or `"base"`; see Details.

- tests:

  Which tests to compute: `"cl"`, `"gmm"`, or both (default).

- gmm:

  `"cue"` (default), `"two-step"`, `"iterated"`, or `"projected"`; see
  Details.

- vcov:

  The covariance in \\Q_1\\: `"difference"` (default, Fok and Paap's) or
  `"joint"`; see Details.

- maxit:

  Maximum number of weight-matrix updates for `gmm = "iterated"`.

- base:

  For `pairs = "base"`, the alternative every pair includes (a label, or
  a position in the order of the alternatives); default the most chosen.
  Ignored, with a warning, for all pairs.

## Value

A data frame of class `"iia_test"` with one row per test: `test`,
`statistic`, `df`, `p.value`, `psd`, and `pairs`. The attribute
`"details"` holds the CL estimate `theta_cl` and its covariance
`vcov_cl` (with eq. 9's sensitivity for `vcov = "difference"`, the
analytic one for `"joint"`), the GMM estimate `theta_gmm`, whether the
GMM estimator reached its minimum (`gmm_converged`), `gmm_iterations`
(the Gauss-Newton steps of the CUE run kept, the weight-matrix updates
of the two-step and iterated estimators, 0 for projected), the base of
the pairs (`base`), for CUE the value of the objective where the search
from each start ended (`cue_minima`) and whether it reached a minimum
there (`cue_converged`), and the rank and reciprocal condition number of
the moment covariance; on a separated fit also `q1_left_out` and
`q1_left_out_rank`, and `theta_cl` then equals the fit along the
directions left out, where `vcov_cl` has no variance.

## Details

**Composite-likelihood Hausman test (Q1).** The pairwise composite
likelihood estimator \\\hat\theta\_{CL}\\ maximizes the sum over pairs
and cases of the binary logit log-likelihoods. Under correct
specification the MLE and the CL estimator are both consistent and only
the MLE is efficient, so \\Q_1 = (\hat\theta\_{ML} -
\hat\theta\_{CL})'(V\_{CL} - V\_{ML})^{-1}(\hat\theta\_{ML} -
\hat\theta\_{CL})\\ is chi-square on \\\dim\theta\\ degrees of freedom
(F&P eq. 18). `vcov = "difference"` (default) is Fok and Paap's
statistic: \\V\_{ML}\\ is the inverse information and \\V\_{CL} = H^{-1}
J H^{-1}\\ the Godambe sandwich with \\J\\ the outer product of the
case-level scores and \\H\\ the sum over pairs and cases of the outer
products of the pair-level scores (F&P eqs. 8-10), all sums over the
cases, the form that reproduces their Table 5. The composite-likelihood
estimator is nearly efficient under the multinomial logit, so
\\V\_{CL} - V\_{ML}\\ is a small difference of two separately estimated
matrices and is often indefinite. Negative statistics are common: `psd`
reports whether the difference was positive semi-definite, and the
p-value refers `max(statistic, 0)` to the chi-square, so a negative
statistic gets p-value 1, as in Fok and Paap (2025, Section 3.3). They
find the test oversized: at the 5 percent level it rejected a correct
model 7 to 14 percent of the time with all pairs and 8 to 11 percent
with base pairs, more often in larger samples (their Table 3).
`vcov = "joint"` instead estimates the covariance of
\\\hat\theta\_{ML} - \hat\theta\_{CL}\\ directly, from the stacked
influence functions \\V\_{ML} s^{ML}\_i - H\_{CL}^{-1} s^{CL}\_i\\ of
the two estimators, with \\H\_{CL}\\ the analytic Hessian of the
composite likelihood, as the joint form of
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)
does. It is positive semi-definite by construction, cluster-robust when
the fit's covariance is clustered (the difference form takes the cases
as independent), and conservative in the package's simulations.

**GMM overidentification test (Q2).** With moment conditions \\E\[(1\\y
= j\\ - \Lambda(V_j - V_m))\\ 1\\y \in \\j, m\\\\\\ \zeta\] = 0\\ for
every pair, instruments \\\zeta = (x, w_j - w_m)\\, the parameters are
overidentified and Hansen's J statistic at the efficient GMM estimate is
chi-square on (number of moments \\-\\ number of parameters) degrees of
freedom (F&P eq. 19). `gmm = "cue"` (default) is the continuously
updated estimator (Hansen, Heaton and Yaron 1996): the weight matrix is
the inverse empirical covariance of the moments (F&P eq. 15) at the
parameters themselves, and \\Q_2\\ is the minimum of the objective. It
reproduces the GMM estimates and \\Q_2\\ statistics of Fok and Paap's
Table 5 to every printed digit; their text describes the iterated
estimator below, which does not. The search starts from the MLE and from
the two-step estimate and keeps the lower minimum. Where the two reach
different minima, a warning gives both. Where neither reaches a minimum,
\\Q_2\\ is `NA`, with a warning: the search can run toward extreme
estimates, at which the moments of most cases vanish, as with base pairs
against an alternative that is almost never chosen, or end where the
moment covariance is nearly singular, as in 2 to 4 percent of samples
drawn from the multinomial logit fitted to `pa2006`. Where one does not
converge and gets lower than the other's minimum, a warning says so. The
objective can have several minima, some where the moment covariance is
nearly singular; a search from two starts does not guarantee the lowest.
A run counts as converged only where the exact Hessian, differenced from
the exact gradient, is positive definite by more than its error from the
differencing; that does not exclude minima where the moment covariance
is nearly singular. `gmm = "two-step"` is Hansen's two-step estimator:
the weight matrix is evaluated at the MLE, the parameters are
re-estimated under it, and the statistic is evaluated at that estimate
with its own weight matrix. That statistic is the continuously updated
objective at an estimate that does not minimize it, so it is at least
that objective's minimum, and it rejects more often: in the package's
checks (four alternatives, 1,000 cases, 9 degrees of freedom, a correct
model), 12.2 percent of the time at the 5 percent level against 3.6
percent for the continuously updated statistic and 1.4 percent for the
projected form below. `gmm = "iterated"` repeats that update until the
estimate stops moving, at most `maxit` times, as Fok and Paap's text
describes. The iteration need not settle: it can cycle among a few
points even under a correct model (in the package's size study on Fok
and Paap's first design, in 3,752 of 10,000 samples of 400 cases and 568
of 10,000 of 10,000 cases), and more so with thinly chosen pairs or a
misspecified model. A warning is then issued and the last iterate is
used. `gmm = "projected"` evaluates the moments at the MLE and projects
out the estimated directions (Newey's conditional-moment / C form),
which has the same asymptotic distribution without a GMM optimization.
The two-step and iterated estimators minimize each objective by damped
Newton steps, the continuously updated one by damped Gauss-Newton steps
(then BFGS); each reports in `details$gmm_converged` whether it reached
the minimum; a warning says when it did not. All four have the same
degrees of freedom. With case-specific covariates only, the
overidentifying restrictions come from using more than \\J - 1\\ pairs
and carry information only through the covariates (with intercepts alone
the model is saturated): with few or weak covariates the moment
covariance is near singular and the test has little power; its
reciprocal condition number is reported. Where the moments are linearly
dependent (one binary covariate, say) the moment covariance is singular:
the statistic is then computed on its column space, its degrees of
freedom are the rank of the moment covariance minus the number of
parameters, and a warning says so.

**Pairs.** All pairs (default) avoids a choice among them. Base pairs
are the \\J - 1\\ pairs of every alternative with one base, by default
the most chosen alternative (the largest weighted count of choices; the
first in the order of the alternatives on a tie), as in Fok and Paap's
simulations and application (they derive it as a heuristic, Appendix
A.1). A pair's cases are those with both alternatives available, so
where choice sets vary the default is the most chosen of the
alternatives available in every case, if there is one. `base` names
another, by label or by position in the order of the alternatives. The
estimates are reported in the model's own parametrization, whatever the
base of the pairs. Fok and Paap assume a fixed choice set; with varying
ones each pair uses the cases where both its alternatives are available.

**Clustered data.** Fok and Paap take the cases as independent, as Q1's
difference form does. On a fit whose covariance is clustered
(`se = "cluster"`), the package's joint form of Q1 sums the influence
functions by cluster, and Q2's moment covariance is that of the cluster
sums of the moments (uncentered, as in F&P eq. 15). Their chi-square
references hold as the number of clusters \\G\\ grows. Q1's joint
covariance has rank at most \\G - 1\\ (the influence functions sum to
zero), so where \\G\\ is not larger than the number of coefficients
compared, Q1 is `NA`, with a warning. With \\G\\ only a few times that
number it rejects well above the nominal level: in the package's checks,
with 7 coefficients compared and the cases independent, 33 percent of
the time at the 5 percent level with 20 clusters and 11 percent with 60.
\\Q_2\\ cannot exceed \\G\\, since it is \\1'P1\\ with \\1\\ a vector of
\\G\\ ones and \\P\\ the projection onto the span of the moments'
cluster sums (each a vector over the clusters). It is `NA`, with a
warning, where the cluster sums do not span the moments: where \\G\\ is
not larger than the number of linearly independent moments, or some
moments vary in few clusters. A note gives the smallest p-value it can
reach when that is above 0.001. The uncentered covariance reproduces Fok
and Paap's statistic when every case is its own cluster. Centering it at
the mean of the cluster sums would turn the statistic at a given
estimate into \\Q_2 G / (G - Q_2)\\, which has no ceiling; the
continuously updated estimate is the same either way. With few clusters
the chi-square reference of the uncentered \\Q_2\\ is conservative, and
that of the centered value rejects too often. In a linear Gaussian
benchmark, where \\Q_2 / G\\ has the Beta(df/2, (G - df)/2)
distribution, the chi-square test at the 5 percent level with 9 degrees
of freedom rejects 0.2 percent of the time with 20 clusters and 3.5
percent with 60, and the centered value 47 and 14 percent.

**Units of the covariates.** Where they are computed, neither statistic
depends on the units of the covariates, on their centering, or on a
factor's reference level. The instruments of \\Q_2\\ are put on a
canonical scale before the moments are formed, and the contrast of
\\Q_1\\ is whitened by the covariance of the maximum-likelihood
estimator, so that the directions a generalized inverse drops are the
same in any parametrization.

**When the tests are not computed.** Both tests compare estimators at
the fit. Where the fit's information matrix is ill-conditioned on the
directions compared (reciprocal condition number of its normalized form
below 1e-9, the rule of the fit's `ill_conditioned` flag), the estimates
are determined to few digits along some direction and the statistics
would depend on where the optimizer stopped: both are `NA`, with a
warning. That condition number does not depend on the covariates' units,
but a covariate far from its origin (a calendar year) is nearly
collinear with the constant and can bring it below the bound; centering
it helps. \\Q_1\\ is also `NA` when the composite-likelihood estimator
does not exist (its sensitivity matrix is singular).

## References

Fok, D. and Paap, R. (2025). New misspecification tests for multinomial
logit models. *Journal of Choice Modelling*, 54, 100531.
[doi:10.1016/j.jocm.2024.100531](https://doi.org/10.1016/j.jocm.2024.100531)

Varin, C., Reid, N. and Firth, D. (2011). An overview of composite
likelihood methods. *Statistica Sinica*, 21, 5-42.

Hansen, L.P. (1982). Large sample properties of generalized method of
moments estimators. *Econometrica*, 50, 1029-1054.
[doi:10.2307/1912775](https://doi.org/10.2307/1912775)

Hansen, L.P., Heaton, J. and Yaron, A. (1996). Finite-sample properties
of some alternative GMM estimators. *Journal of Business and Economic
Statistics*, 14, 262-280.
[doi:10.1080/07350015.1996.10524656](https://doi.org/10.1080/07350015.1996.10524656)

## See also

[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md),
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)

Other IIA tests:
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md),
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md),
[`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md),
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)

## Examples

``` r
set.seed(1)
d <- rmnl(1500, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
m <- mnl(y ~ x1 + x2, data = d)
fp_tests(m)
#> Fok-Paap (2025) misspecification tests, all pairs 
#>                                       test statistic df p.value   psd pairs
#>       Fok-Paap CL Hausman (Q1, difference)     5.970  9  0.7429 FALSE   all
#>  Fok-Paap GMM overidentification (Q2, cue)    15.441  9  0.0795    NA   all
#> psd = FALSE: the covariance difference was not positive semi-definite for that row. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap); a positive one from a variance-difference form is unreliable (see the test's help).
fp_tests(m, tests = "cl", vcov = "joint")
#> Fok-Paap (2025) misspecification tests, all pairs 
#>                             test statistic df p.value  psd pairs
#>  Fok-Paap CL Hausman (Q1, joint)     8.593  9   0.476 TRUE   all
fp_tests(m, tests = "gmm", gmm = "two-step")
#> Fok-Paap (2025) misspecification tests, all pairs 
#>                                            test statistic df p.value psd pairs
#>  Fok-Paap GMM overidentification (Q2, two-step)      18.1  9   0.034  NA   all
```
