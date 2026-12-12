# Changelog

## polychoice 0.1.1

### Changes to the tests of IIA

- [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  now computes Fok and Paap’s (2025) tests in the form that reproduces
  their Table 5 (the Toronto-Montreal data, mlogit’s `ModeCanada` with
  four alternatives). The GMM estimates and Q2 statistics match every
  printed digit. The composite-likelihood estimates and their standard
  errors match to the second decimal, with three estimates off by 0.01,
  and Q1 is 34.04 and -4.86 against their 34.07 and -4.89.
  - Q2 uses the continuously updated GMM estimator by default
    (`gmm = "cue"`; Hansen, Heaton and Yaron 1996), which reproduces
    their GMM columns; the iterated estimator their text describes does
    not, and stays available as `gmm = "iterated"`. The search starts
    from the MLE and from the two-step estimate and keeps the lower
    minimum. Where neither start reaches a minimum, Q2 is `NA`, with a
    warning.
  - Q1’s `vcov = "difference"` is now their covariance (eqs. 8-10), with
    the sensitivity estimated by the outer products of the pair-level
    scores; 0.1.0 used the analytic Hessian of the composite likelihood.
    It is now the default (0.1.0’s default was `vcov = "joint"`, which
    is unchanged). On a clustered fit the difference form takes the
    cases as independent; `vcov = "joint"` is cluster-robust.
  - Base pairs are taken against the most chosen alternative, as in
    their simulations and application, and no longer against the model’s
    reference alternative. Where choice sets vary, the default is the
    most chosen of the alternatives available in every case. The new
    argument `base` (also in
    [`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md))
    names another.
  - 0.1.0’s choices are
    `fp_tests(m, vcov = "joint", gmm = "two-step", base = <the reference alternative>)`.
    Its two-step values can differ slightly from 0.1.0’s, which did not
    always reach the minimum (next item).
- The GMM estimators of
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  reach the minimum of their objective or say they did not. In 0.1.0 the
  two-step and iterated estimators stopped after 20 Gauss-Newton steps
  without step control, short of the minimum in some data sets and
  without a warning. They now take damped Newton steps on the
  objective’s exact Hessian, `details$gmm_converged` reports whether the
  minimum was reached, and a warning says when it was not. `maxit`
  (iterated estimator) defaults to 200, and the iterated estimator
  counts as settled when the distance left to its fixed point, judged
  from the rate at which its updates contract, is small, measured in
  standard errors of the MLE. The help of
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  gives the two-step statistic’s over-rejection and the iterated
  estimator’s failures to settle.
- `hausman_mcfadden(vcov = "fitted")`: Vijverberg’s (2011) form of the
  test, with both covariances evaluated at the full-model estimate;
  positive semi-definite by construction. It is not in the battery of
  [`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md):
  with case-specific covariates only it can be far from its chi-square
  reference, and its help gives figures. Use
  [`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
  to calibrate it.
- The battery’s Fok-Paap rows are now Q1 in both forms, “(Q1,
  difference)” and “(Q1, joint)”, and “(Q2, cue)”, so the battery has
  one row more than in 0.1.0, and its components’ notes are printed with
  it.
- [`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)
  decides which directions of the contrast have no variance after
  whitening it by the full fit’s covariance, as
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  does. 0.1.0 scaled it by the standard deviations alone, so the
  directions dropped, and with them the degrees of freedom, could depend
  on a covariate’s units or centering.
- On a fit with diverging coefficients (separation),
  [`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md)
  leaves the diverging directions out of its comparisons, with its
  degrees of freedom reduced, as Q1 of
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  already did. It also leaves out the directions along which only the
  restricted fit diverges, which can happen once the cases that chose
  the dropped alternative are removed, and a warning names them. 0.1.0
  compared the two fits through these directions unless its rule for
  directions without variance happened to drop them, so the statistic
  depended on where the optimizers stopped. The attribute `hm_left_out`
  and the printed table, also that of
  [`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md),
  say which directions were left out.
- [`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)
  splits the cases at random, as Small and Hsiao (1985) do, and with
  alternative-specific coefficients draws the split again until every
  alternative is chosen in both halves. 0.1.0 stratified the split by
  the chosen alternative, which fixes each half’s choice shares, makes
  the halves’ estimates of the alternative-specific constants move
  together, and shrinks the statistic by about one degree of freedom for
  each constant: on Fok and Paap’s (2025) first design the stratified
  split rejected 1.3 to 1.9 percent of the time at the 5 percent level,
  and the random split 5.1 to 6.5 percent (Fok and Paap report 5 to 7).
  Results under a given `seed` differ from 0.1.0’s.
- [`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md)
  draws the split again while a half-sample fit has diverging
  coefficients that the full fit does not have (quasi-separation: a half
  that gets none of the cases of a rare alternative with some value of a
  binary covariate), since the statistic of such a split reflects the
  separation rather than IIA; a new column `draws` counts the splits
  drawn. Once 100 draws in a row have separated, as when an alternative
  is chosen by a single case with some value of a binary covariate, a
  split that separates is not drawn again and the statistics that use
  the diverging equations are `NA`, with a warning. 0.1.0 reported such
  splits, marked `separated`.
- On a fit whose covariance is clustered, Q2 of
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  uses the covariance of the cluster sums of the moments, as Q1’s joint
  form and the joint Hausman-McFadden test already did. Q2 then cannot
  exceed the number of clusters: it is `NA`, with a warning, where the
  cluster sums do not span the moments, and a note gives the smallest
  p-value it can reach.
- The tests of IIA use the fit’s cluster only where its covariance does
  (`se = "cluster"`, or `"bootstrap"` with cluster blocks). In 0.1.0 the
  joint forms used it also on a fit with `se = "robust"`, for which the
  fit had said the cluster was ignored.
- Tests on a cluster-robust covariance with too few clusters are not
  computed. Q1’s joint form and the joint Hausman-McFadden test are
  `NA`, with a warning, when the statistic has as many dimensions as
  there are clusters or more; 0.1.0 computed them on a generalized
  inverse with reduced degrees of freedom, without a warning. The Wald
  forms of
  [`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md),
  [`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md)
  and
  [`rank_test()`](https://bagozzib.github.io/polychoice/reference/rank_test.md)
  were already `NA` there; their warning now gives the reason. Just
  above that number of clusters the Wald-type cluster-robust tests still
  reject too often, while the clustered Q2 is conservative; the help
  pages give figures.
- [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md)
  names the pair of alternatives without cases when it cannot compute
  the pairwise tests, and checks `maxit` and `base`.

### Documentation

- The help of
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md) and
  the applications vignette no longer say that `firth = TRUE` shrinks
  the fitted probabilities towards equal probabilities. The penalty
  pulls towards the coefficients with the largest information, which
  need not give equal probabilities. As before, the penalized fitted
  probabilities no longer average to the observed shares (Puhr et
  al. 2017).

## polychoice 0.1.0

Initial CRAN release. Features:

- Estimators
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md)
  (multinomial / conditional logit),
  [`imnl()`](https://bagozzib.github.io/polychoice/reference/imnl.md)
  (baseline-inflated multinomial logit of Bagozzi and Marchetti 2017;
  with several inflated alternatives the parametrized logit captivity
  model of Swait and Ben-Akiva 1987),
  [`nlogit()`](https://bagozzib.github.io/polychoice/reference/nlogit.md)
  (two-level nested logit),
  [`hev()`](https://bagozzib.github.io/polychoice/reference/hev.md)
  (heteroskedastic extreme value),
  [`mnprobit()`](https://bagozzib.github.io/polychoice/reference/mnprobit.md)
  (multinomial probit),
  [`remnl()`](https://bagozzib.github.io/polychoice/reference/remnl.md)
  (random alternative-specific intercepts, adaptive Gauss-Hermite
  quadrature),
  [`rologit()`](https://bagozzib.github.io/polychoice/reference/rologit.md)
  (rank-ordered logit for complete, partial, and tied rankings, with the
  exact tie likelihood of Allison and Christakis 1994).
- Firth’s penalized likelihood for
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md) and
  [`rologit()`](https://bagozzib.github.io/polychoice/reference/rologit.md)
  (`firth = TRUE`): finite estimates under separation, with tied
  rankings through the information of the exact tie probability; profile
  penalized-likelihood intervals
  ([`confint()`](https://rdrr.io/r/stats/confint.html)) and penalized
  likelihood-ratio tests
  ([`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md),
  [`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md),
  [`lr_test()`](https://bagozzib.github.io/polychoice/reference/lr_test.md),
  [`rank_test()`](https://bagozzib.github.io/polychoice/reference/rank_test.md)).
  The penalized likelihood can have more than one local maximum, so a
  penalized fit also runs from the maximum-likelihood estimate and keeps
  the higher.
- Priors for
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md) and
  [`rologit()`](https://bagozzib.github.io/polychoice/reference/rologit.md)
  (`prior = coef_prior(...)`): normal, Cauchy or t priors centred at
  zero on coefficients scaled to their columns (Gelman et al. 2008),
  fitted as the posterior mode, with the same penalized machinery as
  `firth = TRUE`; fits under several priors show how much of a separated
  estimate comes from the prior.
- [`separation()`](https://bagozzib.github.io/polychoice/reference/separation.md):
  an exact check of separation for
  [`mnl()`](https://bagozzib.github.io/polychoice/reference/mnl.md) and
  [`rologit()`](https://bagozzib.github.io/polychoice/reference/rologit.md)
  data (a linear program on the comparisons the choices or rankings
  report, ties included, through lpSolveAPI), which their
  maximum-likelihood fits use to name diverging coefficients. Under
  separation the maximum-likelihood forms of
  [`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md),
  [`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md),
  [`lr_test()`](https://bagozzib.github.io/polychoice/reference/lr_test.md)
  and
  [`boot_lr_test()`](https://bagozzib.github.io/polychoice/reference/boot_lr_test.md)
  compare the suprema of the log-likelihoods, not where the optimizer
  stopped.
- [`boot_lr_test()`](https://bagozzib.github.io/polychoice/reference/boot_lr_test.md)
  also calibrates the comparison of two nested
  [`rologit()`](https://bagozzib.github.io/polychoice/reference/rologit.md)
  fits, drawing rankings with each case’s observed rank groups.
- Wide and long data layouts, varying choice sets, frequency weights,
  offsets, unit fixed effects with the never-chosen rule and the
  split-panel jackknife (`bias_correct = "jackknife"`), analytic /
  outer-product / robust / cluster / bootstrap standard errors.
- Quantities of interest:
  [`predict()`](https://rdrr.io/r/stats/predict.html) (probabilities,
  classes, utilities, outcome-stage and regime probabilities, posterior
  regime probabilities),
  [`first_difference()`](https://bagozzib.github.io/polychoice/reference/first_difference.md),
  [`rrr()`](https://bagozzib.github.io/polychoice/reference/rrr.md).
- Fit and comparison:
  [`fit_stats()`](https://bagozzib.github.io/polychoice/reference/fit_stats.md),
  [`classification()`](https://bagozzib.github.io/polychoice/reference/classification.md),
  [`lr_test()`](https://bagozzib.github.io/polychoice/reference/lr_test.md),
  [`vuong()`](https://bagozzib.github.io/polychoice/reference/vuong.md),
  [`boot_lr_test()`](https://bagozzib.github.io/polychoice/reference/boot_lr_test.md),
  [`compare_models()`](https://bagozzib.github.io/polychoice/reference/compare_models.md);
  broom, texreg, and modelsummary support.
- IIA and specification tests:
  [`hausman_mcfadden()`](https://bagozzib.github.io/polychoice/reference/hausman_mcfadden.md),
  [`small_hsiao()`](https://bagozzib.github.io/polychoice/reference/small_hsiao.md),
  [`fp_tests()`](https://bagozzib.github.io/polychoice/reference/fp_tests.md),
  [`iia_tests()`](https://bagozzib.github.io/polychoice/reference/iia_tests.md),
  [`nested_lm_test()`](https://bagozzib.github.io/polychoice/reference/nested_lm_test.md),
  [`combine_test()`](https://bagozzib.github.io/polychoice/reference/combine_test.md),
  [`term_test()`](https://bagozzib.github.io/polychoice/reference/term_test.md),
  [`hl_test()`](https://bagozzib.github.io/polychoice/reference/hl_test.md),
  [`boot_pvalue()`](https://bagozzib.github.io/polychoice/reference/boot_pvalue.md)
  (the parametric bootstrap of the tests whose null is the fitted
  model);
  [`rank_test()`](https://bagozzib.github.io/polychoice/reference/rank_test.md)
  (stability of preferences across ranking stages);
  [`captivity_test()`](https://bagozzib.github.io/polychoice/reference/captivity_test.md)
  (score test of the multinomial logit against captive choosers, the
  dogit of Gaudry and Dagenais 1979, and with `type = "lr"` the
  likelihood ratio against a constant captive share, which
  [`lr_test()`](https://bagozzib.github.io/polychoice/reference/lr_test.md)
  also takes).
- Simulators
  [`rmnl()`](https://bagozzib.github.io/polychoice/reference/rmnl.md),
  [`rnlogit()`](https://bagozzib.github.io/polychoice/reference/rnlogit.md),
  [`rhev()`](https://bagozzib.github.io/polychoice/reference/rhev.md),
  [`rmnp()`](https://bagozzib.github.io/polychoice/reference/rmnp.md),
  [`rrologit()`](https://bagozzib.github.io/polychoice/reference/rrologit.md);
  [`mundlak()`](https://bagozzib.github.io/polychoice/reference/mundlak.md).
- Data sets `pa2006` and `pres2004` (Bagozzi and Marchetti 2017), and
  `sanctions`, `fluvax`, `bes1987`, `defection`, `bes2010`, `cabinets`,
  `afghan_leaders` from published replication archives, with the
  vignette *Seven published analyses*.
