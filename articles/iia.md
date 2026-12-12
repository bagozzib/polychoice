# Testing IIA and specification

The multinomial logit’s independence of irrelevant alternatives (IIA) is
a testable restriction, and the tests of it have a troubled history: the
most cited one, in its classic form, often yields a covariance
difference that is not positive semidefinite and a negative statistic,
and implementations of the others differ in details that change the
answer (which half of the sample is used, which weights, which
covariance). `polychoice` implements the existing tests with their
definitions fixed in the package’s design document, checks them by
simulation, and reports what the simulation found. This vignette walks
through the battery on the Pennsylvania vote data and then through the
further specification tests.

``` r

library(polychoice)
data(pa2006)
m <- mnl(vote ~ canvass + phone + democrat + republican + age + female + voted2004,
         data = pa2006)
```

## The IIA battery

### Hausman and McFadden (1984)

Under IIA, dropping an alternative and refitting on the remaining cases
leaves the common coefficients consistent, so the full-sample and
restricted estimates should agree. The classic statistic uses the
*difference* of the two covariance matrices,
$`q = (\hat\beta_r - \hat\beta_f)'(V_r - V_f)^{-1}(\hat\beta_r - \hat\beta_f)`$,
which need not be positive semidefinite in finite samples; a negative
statistic is reported with a p-value of 1 and a flag. The *joint* form
estimates the covariance of $`\hat\beta_r - \hat\beta_f`$ from the
stacked scores of the two fits (a seemingly-unrelated-estimation
sandwich), which is always positive semidefinite. Dropping the base
alternative re-bases the model exactly, so every alternative can be
dropped. A third form, Vijverberg’s (2011) `vcov = "fitted"`, evaluates
both covariances at the full-model estimate. It is not in the battery:
with case-specific covariates only, as here, it can be far from its
chi-square reference. Dropping abstention it gives 367.5 on 16 degrees
of freedom, and in samples simulated from the fitted model, where IIA
holds, it rejected 64 percent of the time at the 5 percent level
([`?hausman_mcfadden`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)).

``` r

hausman_mcfadden(m)
#> Hausman-McFadden test of IIA (variance difference) 
#>       alternative statistic df p.value   psd n_restricted
#>           abstain    -1.027 16       1 FALSE         1267
#>          democrat     1.586 16       1 FALSE         1419
#>  republican_other   -56.438 16       1 FALSE         1435
#>       nonresponse    -1.394 16       1 FALSE         1873
#> Note: psd = FALSE: the covariance difference is not positive semi-definite. A negative statistic gets p-value 1 (Hausman and McFadden's convention), though violations of IIA can also give negative values; a positive one is unreliable (the difference form over-rejects). Use vcov = "joint".
hausman_mcfadden(m, vcov = "joint")
#> Hausman-McFadden test of IIA (joint (suest) covariance) 
#>       alternative statistic df p.value  psd n_restricted
#>           abstain    26.165 16  0.0517 TRUE         1267
#>          democrat    14.386 16  0.5700 TRUE         1419
#>  republican_other    11.353 16  0.7872 TRUE         1435
#>       nonresponse    11.398 16  0.7843 TRUE         1873
```

### Small and Hsiao (1985)

The sample is split in half at random. The full model is fit on both
halves and the two estimates are combined with the weights
$`\sqrt{1/2}`$ and $`1 - \sqrt{1/2}`$; the model without the dropped
alternative is fit on the second half; the statistic is minus twice the
difference between the second-half restricted log-likelihood evaluated
at the combined estimates and at its own maximum. It depends on the
split, so `splits` repeats it over several random splits and `seed`
makes the result reproducible.

``` r

small_hsiao(m, splits = 10, seed = 1)
#> Small-Hsiao test of IIA (random half-split, sqrt(1/2) weighting) 
#>  split      alternative statistic df p.value separated draws
#>      1          abstain    23.118 16  0.1106     FALSE     1
#>      1         democrat    18.198 16  0.3124     FALSE     1
#>      1 republican_other    15.771 16  0.4690     FALSE     1
#>      1      nonresponse    15.858 16  0.4629     FALSE     1
#>      2          abstain    11.948 16  0.7476     FALSE     2
#>      2         democrat    14.167 16  0.5862     FALSE     2
#>      2 republican_other    23.301 16  0.1059     FALSE     2
#>      2      nonresponse    18.257 16  0.3091     FALSE     2
#>      3          abstain    22.396 16  0.1309     FALSE     6
#>      3         democrat    27.129 16  0.0401     FALSE     6
#>      3 republican_other    12.064 16  0.7396     FALSE     6
#>      3      nonresponse    23.017 16  0.1133     FALSE     6
#>      4          abstain    18.176 16  0.3137     FALSE     3
#>      4         democrat    23.616 16  0.0982     FALSE     3
#>      4 republican_other    28.965 16  0.0242     FALSE     3
#>      4      nonresponse    24.534 16  0.0785     FALSE     3
#>      5          abstain    18.561 16  0.2921     FALSE     1
#>      5         democrat    15.993 16  0.4534     FALSE     1
#>      5 republican_other    21.275 16  0.1682     FALSE     1
#>      5      nonresponse    26.172 16  0.0517     FALSE     1
#>      6          abstain    24.241 16  0.0844     FALSE     1
#>      6         democrat    18.965 16  0.2705     FALSE     1
#>      6 republican_other    20.655 16  0.1922     FALSE     1
#>      6      nonresponse    27.829 16  0.0331     FALSE     1
#>      7          abstain    19.894 16  0.2250     FALSE     5
#>      7         democrat    18.976 16  0.2699     FALSE     5
#>      7 republican_other    11.301 16  0.7906     FALSE     5
#>      7      nonresponse    17.808 16  0.3352     FALSE     5
#>      8          abstain    15.766 16  0.4694     FALSE     1
#>      8         democrat    11.630 16  0.7690     FALSE     1
#>      8 republican_other    18.628 16  0.2884     FALSE     1
#>      8      nonresponse    23.167 16  0.1094     FALSE     1
#>      9          abstain     5.297 16  0.9941     FALSE     1
#>      9         democrat     7.147 16  0.9703     FALSE     1
#>      9 republican_other     8.286 16  0.9399     FALSE     1
#>      9      nonresponse     8.571 16  0.9300     FALSE     1
#>     10          abstain    20.459 16  0.2002     FALSE     1
#>     10         democrat    12.252 16  0.7264     FALSE     1
#>     10 republican_other    19.470 16  0.2450     FALSE     1
#>     10      nonresponse    25.900 16  0.0555     FALSE     1
#> 
#> Across splits:
#>       alternative median_statistic df median_p share_reject_05 share_separated
#>           abstain           19.228 16    0.257             0.0               0
#>          democrat           17.096 16    0.379             0.1               0
#>  republican_other           19.049 16    0.266             0.1               0
#>       nonresponse           23.092 16    0.111             0.1               0
```

On these data a split can fail for a reason that has nothing to do with
IIA. Only two of the 125 nonresponders did not vote in 2004, and a
random split puts both in the same half about half the time. The half
without them separates: its nonresponse equation diverges on
`voted2004`, and the statistic then reflects the separation rather than
IIA.
[`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)
therefore draws a split again while a half-sample fit has a diverging
coefficient that the full fit does not have, and the `draws` column
counts the splits drawn: here splits 2, 3, 4 and 7 were drawn again,
split 3 six times, and no row is marked `separated`. Three of the 40
statistics reject at the 5 percent level, one each in splits 3, 4 and 6,
against the two that chance would give under IIA. In samples simulated
from the fitted model, where IIA holds, one split rejected 4.7 to 6.0
percent of the time at the 5 percent level. In 27 percent of those
samples an alternative was chosen by a single case with some value of a
binary covariate; every split then separates, and the statistics that
use that alternative’s equation are `NA`, with a warning
([`?small_hsiao`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)).
The test is the split fixed before the data are seen
(`small_hsiao(m, seed = )`): report it. Here the first split gives
p-values of 0.11, 0.31, 0.47 and 0.46. A seed chosen after seeing a
result is not a test. The splits and their summary (the median, the
share of splits rejecting, and the share separated) describe how much
the statistic varies. The summary’s `median_p` is the chi-square p-value
of the median statistic, a descriptive figure: the median of several
split statistics is not itself chi-square distributed, and under IIA it
almost never rejects (in the simulated samples above and in the size
study below, the median of ten rejected in at most 0.02 percent of
samples), so it is conservative by construction. When the decision
matters, calibrate the median by the parametric bootstrap: give
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
a function that returns the median statistic as a one-row data frame,
with a fixed seed so that every replicate draws its splits from the same
random stream (slow: ten splits refit the model thirty times per
replicate, so this is not run here).

``` r

sh_median <- function(object, drop) {
  s <- attr(small_hsiao(object, drop = drop, splits = 10, seed = 1), "summary")
  data.frame(test = "Small-Hsiao median", statistic = s$median_statistic)
}
boot_pvalue(m, sh_median, B = 99, drop = "abstain")
```

### Fok and Paap (2025)

Fok and Paap (2025) take the pairwise conditional likelihoods of the
multinomial logit and build two tests: $`Q_1`$, a Hausman contrast
between the maximum-likelihood and the composite-likelihood estimates
(the latter with a Godambe sandwich covariance), and $`Q_2`$, a GMM
overidentification test on the stacked pairwise scores. By default
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
computes both so that Fok and Paap’s published statistics are
reproduced: $`Q_1`$ with the difference of the two estimators’
separately estimated covariance matrices (their eq. 18), and $`Q_2`$ by
the continuously updated GMM estimator, which gives the values of their
Table 5 (their text describes an iterated estimator, available as
`gmm = "iterated"`). With the pairs that involve the base alternative
only and case-specific covariates alone there is no overidentification,
and only $`Q_1`$ is reported. Fok and Paap find that the
composite-likelihood estimator loses little efficiency against the
maximum-likelihood one, so the covariance difference in $`Q_1`$ is a
small difference of noisy matrices and is indefinite in most samples: in
the package’s simulations of their first design, a quarter to nearly
half of these statistics were negative. They report that $`Q_1`$
over-rejects (their Table 3) and recommend the GMM test for applied
work. `vcov = "joint"` estimates the covariance of the contrast
directly, from the two estimators’ stacked influence functions, as the
joint Hausman-McFadden form does, and it is positive semidefinite by
construction.

``` r

fp_tests(m)
#> Fok-Paap (2025) misspecification tests, all pairs 
#>                                       test statistic df p.value   psd pairs
#>       Fok-Paap CL Hausman (Q1, difference)     0.641 24   1.000 FALSE   all
#>  Fok-Paap GMM overidentification (Q2, cue)    36.782 24   0.046    NA   all
#> psd = FALSE: the covariance difference was not positive semi-definite for that row. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap); a positive one from a variance-difference form is unreliable (see the test's help).
fp_tests(m, vcov = "joint", tests = "cl")
#> Fok-Paap (2025) misspecification tests, all pairs 
#>                             test statistic df p.value  psd pairs
#>  Fok-Paap CL Hausman (Q1, joint)    42.692 24  0.0108 TRUE   all
```

Here Fok and Paap’s covariance difference is not positive semidefinite
(`psd = FALSE`), and $`Q_1`$ in their form, 0.64 on 24 degrees of
freedom, does not reject. $`Q_2`$, the test they recommend, rejects
narrowly (p = 0.046), and $`Q_1`$ in the package’s joint form rejects (p
= 0.011).

### The battery

[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)
runs all of the above with one call, with ten Small-Hsiao splits
reported by their median (the row’s p-value is the chi-square p-value of
the median statistic, a descriptive figure).

``` r

iia_tests(m, seed = 1)
#> Tests of IIA / misspecification of the multinomial logit 
#>                                       test      alternative statistic df
#>              Hausman-McFadden (difference)          abstain    -1.027 16
#>              Hausman-McFadden (difference)         democrat     1.586 16
#>              Hausman-McFadden (difference) republican_other   -56.438 16
#>              Hausman-McFadden (difference)      nonresponse    -1.394 16
#>                   Hausman-McFadden (joint)          abstain    26.165 16
#>                   Hausman-McFadden (joint)         democrat    14.386 16
#>                   Hausman-McFadden (joint) republican_other    11.353 16
#>                   Hausman-McFadden (joint)      nonresponse    11.398 16
#>           Small-Hsiao (median over splits)          abstain    19.228 16
#>           Small-Hsiao (median over splits)         democrat    17.096 16
#>           Small-Hsiao (median over splits) republican_other    19.049 16
#>           Small-Hsiao (median over splits)      nonresponse    23.092 16
#>       Fok-Paap CL Hausman (Q1, difference)                      0.641 24
#>            Fok-Paap CL Hausman (Q1, joint)                     42.692 24
#>  Fok-Paap GMM overidentification (Q2, cue)                     36.782 24
#>  p.value   psd share_separated
#>   1.0000 FALSE              NA
#>   1.0000 FALSE              NA
#>   1.0000 FALSE              NA
#>   1.0000 FALSE              NA
#>   0.0517  TRUE              NA
#>   0.5700  TRUE              NA
#>   0.7872  TRUE              NA
#>   0.7843  TRUE              NA
#>   0.2570    NA               0
#>   0.3794    NA               0
#>   0.2661    NA               0
#>   0.1113    NA               0
#>   1.0000 FALSE              NA
#>   0.0108  TRUE              NA
#>   0.0460    NA              NA
#> Note: psd = FALSE: the covariance difference is not positive semi-definite. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap), though violations of IIA can also give negative values; a positive one is unreliable (the difference forms over-reject). 
#> Small-Hsiao (median over splits): descriptive, not a test at its level (under IIA the median of ten p-values is rarely below 0.05); for the test, run one split with its seed fixed in advance (small_hsiao(m, seed = ), or iia_tests(m, splits = 1, seed = )).
```

How to read this table for these data: the joint Hausman-McFadden rows
do not reject at the 5 percent level (the abstention row only narrowly).
Of the Fok-Paap rows, $`Q_2`$ rejects narrowly and $`Q_1`$ in the
package’s joint form rejects; $`Q_1`$ in Fok and Paap’s form does not
reject, and its covariance difference is not positive semidefinite. The
Small-Hsiao medians are descriptive (the note under the table), and
their p-values are 0.11 to 0.38. The difference-form Hausman-McFadden
rows rest on covariance differences that are not positive semidefinite
(`psd = FALSE`); one rule covers every such row: a negative statistic is
no evidence against IIA (its p-value is 1), and a positive one is
unreliable, because the difference form over-rejects (next section), so
those rows are descriptive. The tests look at different departures, so
disagreement is informative rather than contradictory: the Fok-Paap
tests use all pairwise comparisons at once, while the drop tests look at
one alternative at a time. A reasonable report states the battery, notes
which rows had an indefinite covariance difference, and, when the
decision matters, calibrates the decisive statistic by the parametric
bootstrap (next section) or fits the alternative model directly (nested
logit, HEV, random intercepts; the *Beyond IIA* vignette) and compares
by likelihood ratio.

### What the size study found

The package’s verification scripts measure the battery’s size on data
generated from the multinomial logit, where IIA holds. On Fok and Paap’s
(2025) first design, 10,000 samples at each sample size gave these
rejection rates at the nominal 5 percent level, in percent (Monte Carlo
standard error 0.2; dropping a non-base alternative; all pairs for the
Fok-Paap tests), with Fok and Paap’s figures from their Table 3 in
brackets:

| Test                              | 400 cases | 1,000    | 4,000     | 10,000    |
|-----------------------------------|-----------|----------|-----------|-----------|
| Hausman-McFadden, difference      | 8.6 (10)  | 9.6 (10) | 10.4 (10) | 8.5 (8)   |
| Hausman-McFadden, joint           | 2.4       | 2.9      | 4.5       | 4.0       |
| Small-Hsiao, one split            | 6.5 (7)   | 5.6 (5)  | 5.3 (5)   | 5.1 (5)   |
| Small-Hsiao, median of ten splits | 0.0       | 0.0      | 0.0       | 0.0       |
| $`Q_1`$, Fok and Paap’s form      | 5.5 (7)   | 8.3 (10) | 13.9 (14) | 13.8 (14) |
| $`Q_1`$, joint form               | 3.8       | 3.6      | 4.3       | 4.3       |
| $`Q_2`$, continuously updated     | 3.9 (4)   | 4.4 (4)  | 4.8 (5)   | 5.0 (5)   |
| $`Q_2`$, two-step                 | 7.2       | 6.6      | 5.6       | 5.7       |

The difference forms rest on covariance differences that are often not
positive semidefinite: Hausman-McFadden’s in 59 percent of the samples
of 400 cases and 26 percent of those of 10,000; Fok and Paap’s $`Q_1`$’s
in nearly all samples of 400 and 1,000 cases and half of those of
10,000, with 17 to 46 percent of its statistics negative. How far their
rates stray from the nominal level depends on the design: on the
package’s own design (three alternatives, ten parameters, 1,000 cases;
1,000 samples), $`Q_1`$ in Fok and Paap’s form rejected 3.6 percent of
the time, its covariance difference never positive semidefinite and 42
percent of its statistics negative, while the joint form rejected 6.2
percent. An indefinite covariance difference can give a statistic of
either sign: every form refers $`\max(\text{statistic}, 0)`$ to the
chi-square, so a negative statistic has a p-value of 1. The practical
recommendations that follow are:

- read the difference forms of Hausman-McFadden and of $`Q_1`$ as
  descriptive and rely on the joint Hausman-McFadden form, a single
  Small-Hsiao split with its seed fixed in advance
  (`small_hsiao(m, seed = )`; the median over several splits, which
  [`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)
  reports, is descriptive: in the size study it almost never rejected),
  $`Q_2`$ in its default continuously updated form, and $`Q_1`$ in its
  joint form;
- calibrate any of them with the parametric bootstrap when the decision
  matters (below);
- remember that these are tests of IIA against unspecified alternatives;
  the score test against a nested logit (below) and the likelihood-ratio
  tests against the fitted nested logit, HEV, or random-intercept model
  (vignette *Beyond IIA*) are the sharper instruments when the
  alternative is known.

## Parametric bootstrap calibration

[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
takes a test function whose null hypothesis is the fitted model (the IIA
tests,
[`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md),
[`captivity_test()`](https://bagozzib.github.io/polychoice/reference/captivity_test.md))
and returns a data frame with a `statistic` column, with its arguments,
simulates `B` data sets from the fitted model, refits, recomputes the
statistic, and reports the bootstrap p-value $`(1 + k) / (B' + 1)`$,
with $`B'`$ the replicates that succeeded and $`k`$ the number of their
statistics at least as large as the observed one, next to the asymptotic
p-value. Replicates whose refit fails or loses an alternative are
dropped and counted (`n_failed`); replicates whose refit raises a
warning (diverging coefficients, a boundary, an ill-conditioned
information matrix) are kept and counted (`n_flagged`, with the warnings
tabulated in the attribute `flag_reasons`); the method line reports each
count that is not zero. It is the remedy for a test whose finite-sample
distribution is in doubt. Here it calibrates the two Fok-Paap rows of
the battery that reject, $`Q_1`$ in its joint form and $`Q_2`$:

``` r

set.seed(2)
bf <- boot_pvalue(m, fp_tests, B = 399, vcov = "joint")
bf
#> Fok-Paap (2025) misspecification tests, all pairs -- parametric bootstrap, 399 replicates, 47 with a warning in the refit (attribute "flag_reasons"), up to 60 with an NA statistic left out of a row (attribute "n_na") 
#>                                       test statistic df p.value  psd pairs
#>            Fok-Paap CL Hausman (Q1, joint)    42.692 24  0.0108 TRUE   all
#>  Fok-Paap GMM overidentification (Q2, cue)    36.782 24  0.0460   NA   all
#>  p.boot
#>  0.0075
#>  0.0206
attr(bf, "flag_reasons")
#> The data are quasi-completely separated (see separation()) 
#>                                                         47
attr(bf, "p.boot_unflagged")
#> [1] 0.008498584 0.020588235
```

Calibrated, both still reject. Two of the 399 replicate statistics reach
the observed $`Q_1`$, so its `p.boot` is 0.0075. The 47 flagged
replicates are simulated samples in which the nonresponse equation
separates on `voted2004`, the same mechanism as in the Small-Hsiao
splits above: its intercept falls and its `voted2004` coefficient rises
without bound, their sum staying finite. Along that one direction
neither estimator has an estimate, so $`Q_1`$ leaves it out and compares
the two estimators on the other 23, and $`Q_2`$ is not computed in those
samples
([`?fp_tests`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)).
In 13 more the continuously updated search did not converge from either
start, so $`Q_2`$ is not computed there either. Six of the remaining 339
replicate statistics reach the observed $`Q_2`$, and its `p.boot` is
0.021. The observed data do not separate, and over the unflagged
replicates the two p-values are 0.0085 and 0.021.

## The score test against a nested logit

McFadden’s (1987) Lagrange-multiplier test asks whether the
inclusive-value parameters of a specified nest structure differ from 1
(the multinomial logit) without fitting the nested model;
[`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md)
computes it from the multinomial-logit scores (the outer-product
information by default, the form of McFadden’s regression test). Here
the nests group the two forms of non-participation against the two forms
of voting.

``` r

nests <- list(out = c("abstain", "nonresponse"), vote = c("democrat", "republican_other"))
nested_lm_test(m, nests)
#> Lagrange-multiplier test of IIA against a nested logit 
#>                        test statistic df p.value
#>  Nested-logit LM test (opg)     2.299  2   0.317
```

## Further specification tests

[`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md)
asks whether two alternatives can be pooled (Cramer and Ridder 1991):
the Wald form tests the equality of their slope coefficients (the
constants stay free), the likelihood-ratio form compares the pooled fit
with a binomial split term.
[`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md)
tests every covariate jointly across equations (Wald or LR).
[`hl_test()`](https://bagozzib.github.io/polychoice/reference/hl_test.md)
is the Hosmer-Lemeshow-type goodness-of-fit test for multinomial models
of Fagerland, Hosmer, and Bofin (2008), with the observed and expected
counts by decile of risk.

``` r

combine_test(m, c("democrat", "republican_other"))
#> Test of combining alternatives (Wald) 
#>                         pair statistic df p.value
#>  democrat & republican_other    318.28  7  <2e-16
term_test(m)
#> Joint tests of each term across equations (Wald) 
#>        term statistic df  p.value
#>     canvass     3.469  3  0.32486
#>       phone     0.557  3  0.90616
#>    democrat    98.148  3  < 2e-16
#>  republican   134.614  3  < 2e-16
#>         age    70.603  3 3.17e-15
#>      female    17.997  3  0.00044
#>   voted2004   129.610  3  < 2e-16
hl_test(m)
#> Fagerland-Hosmer-Bofin goodness-of-fit test (10 groups by the base alternative's fitted probability)
#>   statistic = 69.950 on 24 df, p = 2.22e-06
#>   1 expected count(s) below 5.
```

On these data the Hosmer-Lemeshow-type test rejects clearly: the fitted
probabilities of the multinomial logit are miscalibrated in some deciles
of risk, a sign of misspecification that the IIA tests above do not
locate.

The IIA tests, the score test,
[`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md),
and
[`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md)
return data frames of class `"iia_test"` with a `statistic` column, so
their results can be bound and filtered.
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
calibrates those whose null is the fitted model;
[`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md)
and
[`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md)
test a restriction of it and are refused (for a term, fit the model
without it and use
[`boot_lr_test()`](https://bagozzib.github.io/polychoice/reference/boot_lr_test.md)).
[`hl_test()`](https://bagozzib.github.io/polychoice/reference/hl_test.md)
returns a list with the observed and expected tables, and
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)
a data frame of class `"iia_battery"`.

## References

Cramer, J.S. and Ridder, G. (1991). Pooling states in the multinomial
logit model. *Journal of Econometrics*, 47, 267-272.

Fagerland, M.W., Hosmer, D.W. and Bofin, A.M. (2008). Multinomial
goodness-of-fit tests for logistic regression models. *Statistics in
Medicine*, 27, 4238-4253.

Fok, D. and Paap, R. (2025). New misspecification tests for multinomial
logit models. *Journal of Choice Modelling*, 54, 100531.
<doi:10.1016/j.jocm.2024.100531>.

Hausman, J.A. and McFadden, D. (1984). Specification tests for the
multinomial logit model. *Econometrica*, 52, 1219-1240.

McFadden, D. (1987). Regression-based specification tests for the
multinomial logit model. *Journal of Econometrics*, 34, 63-82.

Small, K.A. and Hsiao, C. (1985). Multinomial logit specification tests.
*International Economic Review*, 26, 619-627.
