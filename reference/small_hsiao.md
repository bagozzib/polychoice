# Small-Hsiao test of IIA

The likelihood-ratio form of the IIA test with a random half-split of
the cases (Small and Hsiao 1985). The full model is estimated on both
halves, \\\hat\theta_1\\ and \\\hat\theta_2\\, and combined as
\\\hat\theta\_{12} = \sqrt{1/2}\\\hat\theta_1 + (1 -
\sqrt{1/2})\\\hat\theta_2\\; the restricted model (alternative \\d\\
dropped) is estimated on the second half, \\\hat\theta_r\\, and the
statistic is \\-2\[\ell_2^r(\hat\theta\_{12}) -
\ell_2^r(\hat\theta_r)\]\\ with the second-half restricted
log-likelihood \\\ell_2^r\\, chi-square on as many degrees of freedom as
restricted parameters under IIA. The weights \\\sqrt{1/2}\\ and \\1 -
\sqrt{1/2}\\ are what make the statistic chi-square; the variant that
drops them and also estimates the restricted model on both halves (as in
some earlier implementations) is twice a chi-square and rejects far too
often.

## Usage

``` r
small_hsiao(object, drop = NULL, splits = 1L, seed = NULL)
```

## Arguments

- object:

  A fitted
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md)
  model with at least three alternatives. A fit with diverging
  coefficients (separation) draws a warning: the contrasts then compare
  estimates that do not exist and can reject spuriously.

- drop:

  Alternatives to drop, one at a time; default all.

- splits:

  Number of independent half-splits (default 1, the test; more describe
  how the statistic varies across splits, see Details).

- seed:

  Optional seed for the splits; the caller's random-number stream is
  restored afterwards.

## Value

A data frame of class `"iia_test"` with one row per split and dropped
alternative: `split`, `alternative`, `statistic`, `df`, `p.value`,
`separated` (a fit behind that row has diverging coefficients in an
equation the statistic uses: the full fit's divergence, which the halves
share, or the restricted fit's, after which the statistic may reflect
the separation rather than IIA; or no split without a further separated
half was found, and the statistic is `NA`; a divergence confined to the
dropped alternative's own equation does not mark the row), and `draws`
(the number of random splits drawn for that split); with `splits > 1`
the attribute `"summary"` holds per alternative, over the splits with a
statistic, the median statistic, `median_p` (the chi-square p-value of
that median, as
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)
reports it; descriptive, since the median of split statistics is not
chi-square, and with an even number of splits not the median of the
split p-values), the share of splits rejecting at 5 percent, and the
share of separated splits.
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
calibrates the median (see the IIA vignette).

## Details

The cases are split at random, as in Small and Hsiao (1985), whose
result needs the two halves to be independent samples; with
alternative-specific coefficients the split is drawn again until every
alternative is chosen in both halves. A split stratified by the chosen
alternative would fix each half's choice shares, so that the halves'
estimates of the alternative-specific constants move together and the
statistic falls short of its chi-square reference, by about one degree
of freedom for each constant.

A half-sample fit whose coefficients diverge where the full fit's do not
(quasi-separation: a half that gets none of the cases of a rare
alternative with some value of a binary covariate) gives a statistic
that reflects the separation rather than IIA, so the split is drawn
again until neither half separates beyond the full fit; `draws` counts
the splits drawn. A divergence that the full fit has too is common to
every fit and is kept. Once 100 draws in a row have separated, as when
an alternative is chosen by a single case with some value of a binary
covariate, so that one half always lacks it, a split that separates is
not drawn again and the statistics that use the diverging equations are
`NA`, with a warning.

Results can depend heavily on the random split: one split may give a
large statistic that the next does not. The test is one split chosen
before the data are seen: fix `seed` in advance
(`small_hsiao(m, seed = )`) and report that split. A seed chosen after
seeing a result is not a test. In the package's size study on Fok and
Paap's (2025) first design, one split rejected a correct model 5.1 to
6.5 percent of the time at the 5 percent level (10,000 samples at each
of 400 to 10,000 cases), and on samples simulated from the multinomial
logit fitted to `pa2006`, 4.7 to 6.0 percent. The median over several
splits is not a test at its level: under IIA the median of ten p-values
is rarely below 0.05 (in the same studies the median rejected at most
0.02 percent of the time). `splits > 1` repeats the statistic on
independent splits and reports every one together with the median and
the share of splits rejecting at the 5 percent level, a description of
how much the statistic varies (Long and Freese 2014 recommend inspecting
this variability;
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)
reports the median over ten splits);
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
can calibrate the median. Dropping the base alternative is handled by
re-basing, as in
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md).
The test is not frequency-weight exact: the halves are balanced in
cases, not in weight. The cases are taken as independent: a fit's
`cluster` does not enter the statistic. Not for fixed-effects fits.

## References

Fok, D. and Paap, R. (2025). New misspecification tests for multinomial
logit models. *Journal of Choice Modelling*, 54, 100531.
[doi:10.1016/j.jocm.2024.100531](https://doi.org/10.1016/j.jocm.2024.100531)

Long, J.S. and Freese, J. (2014). *Regression Models for Categorical
Dependent Variables Using Stata*, 3rd ed. College Station, TX: Stata
Press.

Small, K.A. and Hsiao, C. (1985). Multinomial logit specification tests.
*International Economic Review*, 26, 619-627.
[doi:10.2307/2526707](https://doi.org/10.2307/2526707)

## See also

[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md),
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md)

Other IIA tests:
[`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md),
[`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md),
[`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
[`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md),
[`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md)

## Examples

``` r
set.seed(1)
d <- rmnl(1200, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
m <- mnl(y ~ x1 + x2, data = d)
small_hsiao(m, seed = 1)
#> Small-Hsiao test of IIA (random half-split, sqrt(1/2) weighting) 
#>  split alternative statistic df p.value separated draws
#>      1           a     2.218  6   0.899     FALSE     1
#>      1           b     3.336  6   0.766     FALSE     1
#>      1           c     3.999  6   0.677     FALSE     1
#>      1           d     4.029  6   0.673     FALSE     1
small_hsiao(m, drop = "c", splits = 5, seed = 1)
#> Small-Hsiao test of IIA (random half-split, sqrt(1/2) weighting) 
#>  split alternative statistic df p.value separated draws
#>      1           c     3.999  6   0.677     FALSE     1
#>      2           c     5.812  6   0.445     FALSE     1
#>      3           c     3.793  6   0.705     FALSE     1
#>      4           c     3.794  6   0.705     FALSE     1
#>      5           c     2.828  6   0.830     FALSE     1
#> 
#> Across splits:
#>  alternative median_statistic df median_p share_reject_05 share_separated
#>            c            3.794  6    0.705               0               0
```
