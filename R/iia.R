## ---------------------------------------------------------------------------
## Tests of the independence of irrelevant alternatives (IIA) / misspecification
## of the multinomial logit: Hausman-McFadden (1984), Small-Hsiao (1985), and
## the composite-likelihood Hausman and GMM overidentification tests of Fok and
## Paap (2025). Every test takes a fitted mnl() object, so a test is always on
## the model the user reports. Definitions are fixed in DESIGN.md, section 5.
## ---------------------------------------------------------------------------

.pc_check_mnl <- function(object, what) {
  if (!inherits(object, "choicemodel")) stop("'object' must be a fitted polychoice model.", call. = FALSE)
  if (object$inflated) stop(what, " is a test of the multinomial logit; it does not apply to an inflated fit. Test the mnl() fit of the same specification.", call. = FALSE)
  if (!identical(object$family, "mnl")) stop(what, " is a test of the multinomial logit; it does not apply to a ", object$family, " fit. Test the mnl() fit of the same specification.", call. = FALSE)
  if (!is.null(object$fe)) stop(what, " does not apply to a fixed-effects fit: the unit constants would enter the contrast and the half-sample or resampled fits. Fit the specification without 'fe' or with mundlak(); cluster = unit with se = \"cluster\" then makes the joint covariance forms and Q2 cluster-robust (the difference and fitted forms, Small-Hsiao and the likelihood-ratio statistics take the cases as independent).", call. = FALSE)
  if (object$design$J < 3L) stop(what, " needs at least three alternatives.", call. = FALSE)
  invisible(TRUE)
}

## the design re-expressed with another base alternative (same data), with the
## parameter names / blocks of that parameterization
.pc_set_base <- function(D, newbase) {
  D$base <- newbase
  nonbase <- setdiff(seq_len(D$J), newbase)
  beta_names <- if (D$p) as.vector(vapply(nonbase, function(j) paste0(D$levels[j], ":", colnames(D$X)), character(D$p))) else character(0)
  D$par_names <- c(beta_names, colnames(D$W), if (D$r) paste0("infl_", colnames(D$Z)))
  D$idx$beta <- if (D$p) matrix(seq_len(D$p * (D$J - 1L)), nrow = D$p, dimnames = list(colnames(D$X), D$levels[nonbase])) else matrix(integer(0), 0L, D$J - 1L)
  D
}

## the exact linear map from the parameters under base b to those under base c:
## beta_j^(c) = beta_j - beta_c (j not in {b, c}), beta_b^(c) = -beta_c, gamma unchanged
.pc_rebase_matrix <- function(D, newbase) {
  K <- D$p * (D$J - 1L) + D$q
  A <- matrix(0, K, K)
  old_nb <- setdiff(seq_len(D$J), D$base); new_nb <- setdiff(seq_len(D$J), newbase)
  blk <- function(nb, j) { m <- match(j, nb); (m - 1L) * D$p + seq_len(D$p) }
  for (j in new_nb) {
    rows <- blk(new_nb, j)
    if (j != D$base) A[rows, blk(old_nb, j)] <- diag(D$p)
    A[rows, blk(old_nb, newbase)] <- A[rows, blk(old_nb, newbase)] - diag(D$p)
  }
  if (D$q) { g <- D$p * (D$J - 1L) + seq_len(D$q); A[g, g] <- diag(D$q) }
  A
}

## full-model estimate, covariance and scores expressed under base `newbase`
.pc_rebase_fit <- function(object, newbase, V, S) {
  D <- object$design
  if (newbase == D$base) return(list(theta = object$theta, vcov = V, scores = S, D = D))
  A <- .pc_rebase_matrix(D, newbase)
  Dn <- .pc_set_base(D, newbase)
  theta <- as.vector(A %*% object$theta); names(theta) <- Dn$par_names
  Vn <- A %*% V %*% t(A); dimnames(Vn) <- list(Dn$par_names, Dn$par_names)
  ## scores transform with the inverse transpose: s' = A^{-T} s (theta' = A theta)
  Sn <- if (is.null(S)) NULL else S %*% solve(A)
  list(theta = theta, vcov = Vn, scores = Sn, D = Dn)
}

## resolve `drop` to alternative indices
.pc_resolve_drop <- function(object, drop) {
  lev <- object$levels
  if (is.null(drop)) return(seq_along(lev))
  idx <- if (is.numeric(drop)) as.integer(drop) else match(as.character(drop), lev)
  if (anyNA(idx) || any(idx < 1L | idx > length(lev))) stop("'drop' must name alternatives among: ", paste(lev, collapse = ", "), ".", call. = FALSE)
  unique(idx)
}

## a quadratic form with the usual safeguards: returns the statistic, whether
## the matrix was positive semi-definite, and whether a generalized inverse was used
.pc_quad_form <- function(delta, Vd, ref = NULL) {
  ## with ref, the diagonal of the efficient estimator's covariance, the
  ## contrast is first scaled by the estimators' own standard deviations (the
  ## statistic is unchanged), so that a direction in which the contrast has no
  ## variance relative to the estimators can be recognized: when the two
  ## estimators are the same function of the data (a saturated model, every
  ## estimator reproducing the cell shares) the contrast and its covariance are
  ## both zero up to rounding, and judged against its own largest eigenvalue
  ## that rounding would pass for information. Such directions are dropped
  ## (degrees of freedom reduced); with none left the test is undefined (NA)
  ## `ref` can be that covariance itself: the contrast is then whitened by its
  ## Cholesky factor, and the eigenvalues, the directions dropped and the
  ## statistic are the same under any linear reparametrization of the model
  ## (a covariate's units, its centering, a factor's reference level), which
  ## scaling by the standard deviations alone is not
  white <- NULL
  if (is.matrix(ref) && nrow(ref) == length(delta) && all(is.finite(ref))) {
    Rc <- tryCatch(chol((ref + t(ref)) / 2), error = function(e) { .pc_pass_limit(e); NULL })
    if (!is.null(Rc)) white <- list(delta = backsolve(Rc, delta, transpose = TRUE), Vd = backsolve(Rc, t(backsolve(Rc, Vd, transpose = TRUE)), transpose = TRUE))
    ref <- diag(ref)
  }
  if (!is.null(white) && all(is.finite(white$delta)) && all(is.finite(white$Vd)) ||
      !is.null(ref) && length(ref) == length(delta) && all(is.finite(ref) & ref > 0)) {
    if (!is.null(white) && all(is.finite(white$delta)) && all(is.finite(white$Vd))) { delta <- white$delta; Vd <- white$Vd }
    else { sr <- sqrt(ref); delta <- delta / sr; Vd <- Vd / tcrossprod(sr) }
    es <- eigen((Vd + t(Vd)) / 2, symmetric = TRUE)
    keep <- abs(es$values) > sqrt(.Machine$double.eps)
    psd0 <- all(es$values >= -sqrt(.Machine$double.eps))
    if (!any(keep)) return(list(stat = NA_real_, psd = psd0, ginv = TRUE, df = 0L, degenerate = TRUE))
    if (!all(keep)) {
      z <- crossprod(es$vectors[, keep, drop = FALSE], delta)
      return(list(stat = sum(z^2 / es$values[keep]), psd = psd0, ginv = TRUE, df = sum(keep), degenerate = FALSE))
    }
  }
  ev <- eigen((Vd + t(Vd)) / 2, symmetric = TRUE, only.values = TRUE)$values
  psd <- all(ev >= -sqrt(.Machine$double.eps) * max(abs(ev), 1))
  ## singular by the rule of .pc_inverse() (the reciprocal condition number of
  ## the normalized matrix below .pc_singular_tol, the same on every platform):
  ## a generalized inverse that drops the directions below sqrt(eps) of the
  ## largest, and the statistic then lives in the column space of Vd, with
  ## its rank as the degrees of freedom (a cluster sandwich with fewer
  ## clusters than parameters has rank below the dimension)
  iv <- .pc_inverse(Vd, gtol = sqrt(.Machine$double.eps))
  inv <- iv$inv; ginv_used <- iv$ginv
  rk <- if (ginv_used) iv$rank else length(delta)
  list(stat = as.numeric(t(delta) %*% inv %*% delta), psd = psd, ginv = ginv_used, df = rk, degenerate = FALSE)
}
## the IIA contrasts compare estimators of the same coefficients; a coefficient
## that diverges (quasi-complete separation) has no estimate, and contrasts
## through it can reject at any size (Kardasheva 2013 in the replication
## stress test: Q1 776 on 19 df with the separating terms, 123 on 54 without)
.pc_separation_warning <- function(object, what,
                                   why = "so the contrasts compare estimates that do not exist and can reject spuriously; drop or merge the separating terms before testing IIA") {
  dv <- tryCatch(.pc_diverging(object$theta, object$design, object$scale), error = function(e) { .pc_pass_limit(e); logical(0) })
  nm <- object$design$par_names[dv %in% TRUE]
  if (length(nm)) warning(what, ": the fit has diverging coefficients (", paste(utils::head(nm, 6), collapse = ", "), if (length(nm) > 6) ", ..." else "",
                          "; quasi-complete separation), ", why, ".", call. = FALSE)
}
## The diverging directions of a fit, for a test that leaves them out: an
## orthonormal basis N of their span and the coefficients that move along
## them, or NULL when nothing diverges. Within the scope of the exact check
## the span is that of the cone of separating directions (.pc_separation());
## outside it, the coordinates of the coefficients the size-and-Wald rule flags.
## A separated reference cell is one direction through several coefficients
## (an intercept falling and a dummy rising, their sum estimable): only that
## direction is left out, not the coefficients.
.pc_diverging_span <- function(theta, D, scale) {
  if (.pc_sep_scope(D)) {
    s <- tryCatch(.pc_separation(D, theta), error = function(e) { .pc_pass_limit(e); NULL })
    if (!is.null(s)) return(if (isTRUE(s$separated) && !is.null(s$span) && ncol(s$span) > 0L) list(N = s$span, terms = s$terms) else NULL)
  }
  dv <- tryCatch(.pc_diverge(theta, D, scale, se = .pc_info_se(theta, D, scale)), error = function(e) { .pc_pass_limit(e); NULL })
  dv <- length(dv) == D$K & dv %in% TRUE
  if (any(dv)) list(N = diag(D$K)[, dv, drop = FALSE], terms = D$par_names[dv]) else NULL
}
## The covariance of a fit with diverging directions N (columns, theta
## coordinates): the inverse of its information H on the other directions,
## the complement of N in the standardized coordinates theta * scale, and no
## variance along N. Along N the information vanishes as the fit runs off, so
## this is the limit of the covariance of every quantity that does not move
## along N; inverting H itself would divide by that vanishing information.
## Q1 of fp_tests() uses the same covariance (V_b there).
.pc_cond_vcov <- function(H, N, scale) {
  K <- nrow(H); r <- ncol(N)
  if (r >= K) return(matrix(0, K, K))
  B <- qr.Q(qr(N * scale), complete = TRUE)[, (r + 1L):K, drop = FALSE] / scale
  B %*% .pc_inverse(crossprod(B, H %*% B))$inv %*% t(B)
}
## the score tests' form of the warning
.pc_score_sep_why <- "so the score statistic is evaluated where the optimizer stopped, at estimates that do not exist, and its value depends on that point (fitted probabilities near zero weigh heavily); drop or merge the separating terms first"
.pc_degenerate_warning <- function(what) {
  if (length(what)) warning(what, ": the contrast has no variance relative to the estimators (the two estimators coincide, as in a saturated model ",
                            "where every one reproduces the cell shares), so there is nothing to test and the statistic is NA.", call. = FALSE)
}

#' Hausman-McFadden test of IIA
#'
#' For each dropped alternative, compares the multinomial logit estimated on the
#' cases that did not choose it (restricted choice set) with the full-sample
#' estimate of the same parameters: under IIA both are consistent and the
#' restricted one is less efficient, so
#' \eqn{(\hat\beta_r - \hat\beta_f)'(V_r - V_f)^{-1}(\hat\beta_r - \hat\beta_f)}
#' is asymptotically chi-square with as many degrees of freedom as restricted
#' parameters (Hausman and McFadden 1984).
#'
#' @details
#' Dropping the base alternative is handled exactly: the full model is
#' re-expressed with the first remaining alternative as the base through the
#' linear map \eqn{\beta_j^{(c)} = \beta_j - \beta_c}, and the restricted model
#' is estimated with that base, so the compared parameters coincide (the
#' misalignment that produces spurious rejections for the base-drop row in some
#' implementations does not arise).
#'
#' `vcov = "difference"` is the classic form, with both covariances the inverse
#' observed information (the form the Hausman lemma requires; the fit's own
#' robust or cluster covariance is not used here). The difference of covariance
#' matrices need not be positive semi-definite in finite samples; the result
#' then reports `psd = FALSE`, a negative statistic is shown as computed, and
#' its p-value is 1, the convention of Hausman and McFadden (1984, p. 1226)
#' and Long and Freese (2014). Vijverberg (2011) shows that violations of IIA
#' can also produce large negative values, so a negative statistic is not
#' evidence for IIA either. A positive statistic with `psd = FALSE` is
#' unreliable: in the package's size study the difference form rejected well
#' above the nominal level. It stays the default because it is the form the
#' literature and Stata's `hausman` report, so that published values can be
#' reproduced.
#' `vcov = "fitted"` is Vijverberg's (2011) \eqn{\hat H}, the alternative
#' Hausman and McFadden (1984, p. 1226) mention: the contrast is the same, and
#' the restricted estimator's covariance is the inverse of its expected
#' information at the full-model estimate, with every case counted with the
#' full model's fitted probabilities of the alternatives kept (in place of the
#' cases that chose them). Both covariances are then evaluated at the same
#' estimate, and their difference is positive semi-definite by construction.
#' Vijverberg finds its small-sample distribution close to the chi-square in
#' his designs, which have continuous covariates, where the difference
#' form's is not. It can be far from the chi-square where the full model adds
#' little information over the restricted one in some directions, so that
#' the covariance difference is nearly singular relative to the full model's
#' covariance; with case-specific covariates only, binary ones in
#' particular, that information comes only from the curvature of the logit.
#' On the `pa2006` data of the IIA vignette, with the choices simulated from
#' the fitted model so that IIA holds, it rejected 64 percent of the time at
#' the 5 percent level when abstention was dropped (median 37 on 16 degrees
#' of freedom), against 0.5 percent for the joint form and 3.2 percent for
#' the difference form. Small and Hsiao (1985, Table 1 and p. 625) report
#' values of 1,583 and 1,436 from it, "sometimes ridiculous results" where
#' the covariance difference is nearly singular, and Vijverberg (2011,
#' Appendix E) shows that changes in the seventh digit of the estimates can
#' then move it drastically. [boot_pvalue()] calibrates it. Like the
#' difference form, it takes the cases as independent.
#' `vcov = "joint"` instead estimates the covariance of the difference from the
#' stacked per-case scores of the two fits (the seemingly-unrelated-estimation
#' device of Weesie 1999; Stata's `mlogtest, suest`): \eqn{V_r + V_f - C - C'}
#' with the sandwich covariances and cross-covariance, positive semi-definite
#' by construction and valid with heteroskedasticity. Vijverberg (2011) finds
#' it very conservative in small samples and, after size correction, less
#' powerful than \eqn{\hat H}. On a fit whose covariance is clustered
#' (`se = "cluster"`) its scores are summed by cluster, and its chi-square
#' reference holds as the number of clusters \eqn{G} grows. The covariance
#' then has rank at most \eqn{G - 1} (the scores sum to zero at the
#' estimates), so where \eqn{G} is not larger than the number of restricted
#' parameters the statistic is `NA`, with a warning. With \eqn{G} only a few
#' times that number it rejects well above the nominal level: in the
#' package's checks, with 5 restricted parameters and the cases independent,
#' 18 percent of the time at the 5 percent level with 20 clusters and 10
#' percent with 60.
#'
#' On a fit with diverging coefficients (quasi-complete separation) the
#' estimates do not exist along the diverging directions, and a contrast
#' through them compares the points where the two optimizers stopped. Each
#' row then leaves out the directions along which either fit diverges: the
#' full fit's, as far as they involve the restricted parameters, and the
#' restricted fit's own, which can arise when the cases that chose the
#' dropped alternative are removed. The contrast is compared on the other
#' directions, with each fit's covariance the inverse of its information
#' there, and the degrees of freedom are reduced by the number of directions
#' left out. This is how [fp_tests()] treats \eqn{Q_1}. A row whose every
#' direction is left out is `NA`. The statistic does not depend on how far
#' out the optimizers stopped.
#'
#' @param object A fitted [mnl()] model with at least three alternatives.
#'   A fit with diverging coefficients (separation) draws a warning, and the
#'   test leaves the diverging directions out of its comparisons (see
#'   Details).
#' @param drop Alternatives to drop, one at a time (labels or indices); default
#'   all of them.
#' @param vcov `"difference"` (default), `"fitted"`, or `"joint"`; see Details.
#' @return A data frame of class `"iia_test"` with one row per dropped
#'   alternative: `alternative`, `statistic`, `df`, `p.value`, `psd` (was the
#'   covariance of the difference positive semi-definite), and `n_restricted`.
#'   Where diverging directions were left out, the attribute `"hm_left_out"`
#'   holds, for each such row's alternative, their number (`rank`) and the
#'   coefficients that move along them (`terms`).
#' @references
#' Hausman, J.A. and McFadden, D. (1984). Specification tests for the
#' multinomial logit model. \emph{Econometrica}, 52, 1219-1240.
#' \doi{10.2307/1910997}
#'
#' Weesie, J. (1999). Seemingly unrelated estimation and the cluster-adjusted
#' sandwich estimator. \emph{Stata Technical Bulletin}, 52, 34-47.
#'
#' Long, J.S. and Freese, J. (2014). \emph{Regression Models for Categorical
#' Dependent Variables Using Stata}, 3rd ed. Stata Press.
#'
#' Small, K.A. and Hsiao, C. (1985). Multinomial logit specification tests.
#' \emph{International Economic Review}, 26, 619-627. \doi{10.2307/2526707}
#'
#' Vijverberg, W.P.M. (2011). Testing for IIA with the Hausman-McFadden test.
#' IZA Discussion Paper 5826, Institute for the Study of Labor, Bonn.
#' @examples
#' set.seed(1)
#' d <- rmnl(1200, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
#' m <- mnl(y ~ x1 + x2, data = d)
#' hausman_mcfadden(m)
#' hausman_mcfadden(m, vcov = "fitted")
#' hausman_mcfadden(m, drop = "b", vcov = "joint")
#' @seealso [small_hsiao()], [fp_tests()], [iia_tests()]
#' @family IIA tests
#' @export
hausman_mcfadden <- function(object, drop = NULL, vcov = c("difference", "joint", "fitted")) {
  .pc_check_mnl(object, "The Hausman-McFadden test")
  .pc_no_firth(object, "The Hausman-McFadden test")
  .pc_separation_warning(object, "The Hausman-McFadden test", why = paste0("along which there are no estimates. The test leaves the diverging directions out of its comparisons, ",
                                                                         "with its degrees of freedom reduced. Drop or merge the separating terms to test IIA on every coefficient"))
  vcov <- match.arg(vcov)
  D <- object$design
  ## the cluster only where the fit's covariance uses it (as term_test() does)
  if (!isTRUE(object$se %in% c("cluster", "bootstrap"))) D$cluster <- NULL
  fn <- .pc_fns(D)
  theta_f <- object$theta
  ## A fit with diverging directions (separation; DESIGN.md Phase 5, item 10):
  ## along them neither fit has an estimate, so the test compares the two on
  ## the other directions, as Q1 of fp_tests() does. The contrast leaves out
  ## every direction along which either fit diverges, and each fit's
  ## covariance is the inverse of its information on the directions along
  ## which it does not (.pc_cond_vcov). A fit without such directions is
  ## compared on every coefficient, as before.
  sp_f <- .pc_diverging_span(theta_f, D, object$scale)
  ## information-based covariance of the full fit (recomputed: the fit's own may be robust)
  Vf_info <- if (is.null(sp_f)) .pc_strip_vcov(.pc_vcov(theta_f, fn, "analytic", NULL, object$scale, D$w)) else .pc_cond_vcov(fn$hess(theta_f), sp_f$N, object$scale)
  Sf <- fn$scores(theta_f)
  pf <- if (vcov == "fitted") fn$probs(theta_f)$prob else NULL
  G_cl <- if (is.null(D$cluster)) NULL else length(unique(D$cluster))
  few <- character(0); none <- character(0); r_sep <- character(0); left <- list()
  drops <- .pc_resolve_drop(object, drop)
  rows <- lapply(drops, function(d) {
    newbase <- if (d == D$base) setdiff(seq_len(D$J), d)[1L] else D$base
    Dr <- .pc_drop_alternative(D, d, newbase)
    ## the restricted fit's warnings (no convergence, a singular information)
    ## are passed on unless it diverges, which the test handles below
    wr <- character(0)
    fit_r <- withCallingHandlers(.pc_refit(Dr, vcov = TRUE), warning = function(w) { wr <<- c(wr, conditionMessage(w)); invokeRestart("muffleWarning") })
    theta_r <- fit_r$coefficients
    sp_r <- .pc_diverging_span(theta_r, Dr, fit_r$scale)
    if (is.null(sp_r)) for (m in wr) warning(m, call. = FALSE)
    rb <- .pc_rebase_fit(object, newbase, Vf_info, Sf)
    sel <- match(names(theta_r), names(rb$theta))
    if (anyNA(sel)) stop("internal: restricted parameters do not match the full model.")
    delta <- theta_r - rb$theta[sel]
    Kr <- length(theta_r)
    Vr_info <- if (is.null(sp_r)) fit_r$vcov else .pc_cond_vcov(fit_r$fn$hess(theta_r), sp_r$N, fit_r$scale)
    ## the directions left out, in the restricted parameters' standardized
    ## coordinates (scale s_r): the restricted part of the full fit's diverging
    ## span (none when it lies in the dropped alternative's own coefficients)
    ## and the restricted fit's own; F' delta are the contrasts that do not
    ## move along any of them
    Fm <- NULL; n_out <- 0L; Uf <- NULL
    if (!is.null(sp_f) || !is.null(sp_r)) {
      s_r <- object$scale[sel]                                       # the full fit's scales, in the restricted parameters' order
      if (!is.null(sp_f)) {
        A <- if (newbase == D$base) diag(D$K) else .pc_rebase_matrix(D, newbase)
        sf <- svd(qr.Q(qr((A %*% sp_f$N) * object$scale))[sel, , drop = FALSE], nv = 0L)
        Uf <- sf$u[, sf$d > 1e-8, drop = FALSE]
      }
      U <- cbind(Uf, if (!is.null(sp_r)) qr.Q(qr(sp_r$N * s_r)))
      su <- if (NCOL(U) > 0L) svd(U, nv = 0L) else list(d = numeric(0))
      n_out <- sum(su$d > 1e-8)
      if (n_out > 0L) {
        out_u <- su$u[, seq_len(n_out), drop = FALSE]
        left[[D$levels[d]]] <<- list(rank = n_out, terms = names(theta_r)[rowSums(out_u^2) > 1e-10])
        if (n_out > NCOL(Uf)) r_sep <<- c(r_sep, paste0(D$levels[d], " (", paste(utils::head(sp_r$terms, 6L), collapse = ", "), if (length(sp_r$terms) > 6L) ", ..." else "", ")"))
        if (n_out < Kr) Fm <- qr.Q(qr(out_u), complete = TRUE)[, (n_out + 1L):Kr, drop = FALSE] * s_r
      }
    }
    if (vcov == "difference") {
      Vd <- Vr_info - rb$vcov[sel, sel, drop = FALSE]
    } else if (vcov == "fitted") {
      ## Vijverberg's (2011) H-hat (DESIGN.md Phase 5, item 6): the restricted
      ## estimator's covariance is the inverse of its expected information at
      ## the full-model estimate, every case counted with the fitted
      ## probabilities of the alternatives kept, sum_i w_i sum_j p_ij
      ## (z_ij - zbar_i)(z_ij - zbar_i)'. Under the multinomial logit V_ij of a
      ## kept alternative depends only on the restricted parameters, so z_ij
      ## is the derivative of the re-based full model's V_ij, columns sel
      nb <- setdiff(seq_len(D$J), newbase); keep <- setdiff(seq_len(D$J), d)
      Zj <- function(j) {
        Z <- matrix(0, D$n, D$K)
        if (D$p && j != newbase) Z[, (match(j, nb) - 1L) * D$p + seq_len(D$p)] <- D$X
        if (D$q) Z[, D$p * (D$J - 1L) + seq_len(D$q)] <- D$W[(seq_len(D$n) - 1L) * D$J + j, , drop = FALSE]
        Z[, sel, drop = FALSE]
      }
      Zs <- lapply(keep, Zj)
      pD <- rowSums(pf[, keep, drop = FALSE])
      zbar <- Reduce(`+`, Map(function(Z, j) Z * pf[, j], Zs, keep)) / ifelse(pD > 0, pD, 1)
      I_D <- Reduce(`+`, Map(function(Z, j) crossprod((Z - zbar) * sqrt(D$w * pf[, j])), Zs, keep))
      ## at a separated full fit, I_D has no information along the restricted
      ## part of its diverging span (Uf, standardized coordinates)
      Vd <- (if (NCOL(Uf) > 0L) .pc_cond_vcov(I_D, Uf / s_r, s_r) else .pc_inverse(I_D)$inv) - rb$vcov[sel, sel, drop = FALSE]
    } else {
      ## suest: joint sandwich of the two M-estimators over the full set of cases
      Sr_full <- matrix(0, D$n, length(theta_r))
      kept <- which(D$y != d)
      Sr_full[kept, ] <- fit_r$fn$scores(theta_r)
      Hr_inv <- if (is.null(sp_r)) .pc_strip_vcov(.pc_vcov(theta_r, fit_r$fn, "analytic", NULL, fit_r$scale, Dr$w)) else Vr_info   # bread of the restricted fit
      Hf_inv <- rb$vcov                                                                  # bread of the (re-based) full fit
      ## Hf_inv[sel, sel] is not the bread of the sub-vector; use the full bread and select after
      wS_r <- Sr_full * D$w; wS_f <- rb$scores * D$w
      if (!is.null(D$cluster)) { wS_r <- as.matrix(rowsum(wS_r, D$cluster)); wS_f <- as.matrix(rowsum(wS_f, D$cluster)); Sr_u <- wS_r; Sf_u <- wS_f }
      else { Sr_u <- Sr_full * sqrt(D$w); Sf_u <- rb$scores * sqrt(D$w) }
      Vr <- Hr_inv %*% crossprod(Sr_u) %*% Hr_inv
      Vf <- (Hf_inv %*% crossprod(Sf_u) %*% Hf_inv)[sel, sel, drop = FALSE]
      C <- (Hr_inv %*% crossprod(Sr_u, Sf_u) %*% Hf_inv)[, sel, drop = FALSE]
      Vd <- Vr + Vf - C - t(C)
    }
    Vf_sel <- rb$vcov[sel, sel, drop = FALSE]
    if (!is.null(Fm)) { delta <- as.vector(crossprod(Fm, delta)); Vd <- crossprod(Fm, Vd %*% Fm); Vf_sel <- crossprod(Fm, Vf_sel %*% Fm) }
    qf <- if (n_out >= Kr) { none <<- c(none, D$levels[d]); list(stat = NA_real_, df = 0L, psd = NA) }
          else if (vcov == "joint" && .pc_few_clusters(Kr - n_out, G_cl)) { few <<- c(few, D$levels[d]); list(stat = NA_real_, df = 0L, psd = NA) }
          else .pc_quad_form(delta, Vd, ref = Vf_sel)
    data.frame(alternative = D$levels[d], statistic = qf$stat, df = qf$df,
               p.value = stats::pchisq(max(qf$stat, 0), qf$df, lower.tail = FALSE),
               psd = qf$psd, n_restricted = Dr$n, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  dg <- is.na(out$statistic) & out$df == 0 & !(out$alternative %in% c(few, none))
  if (length(few)) .pc_few_clusters_warning(paste0("The joint Hausman-McFadden test, dropping ", paste(few, collapse = ", "), ","),
                                            max(vapply(few, function(a) D$p * (D$J - 2L) + D$q - (if (is.null(left[[a]])) 0L else left[[a]]$rank), numeric(1))), G_cl)
  .pc_degenerate_warning(if (any(dg)) paste0("Hausman-McFadden, dropping ", paste(out$alternative[dg], collapse = ", ")))
  if (length(r_sep)) warning("The Hausman-McFadden test, dropping ", paste(r_sep, collapse = "; "), ": the restricted fit has diverging coefficients (separation among the cases kept), ",
                             "along which it has no estimates; the comparison leaves those directions out, with its degrees of freedom reduced.", call. = FALSE)
  if (length(none)) warning("The Hausman-McFadden test, dropping ", paste(none, collapse = ", "), ", is not computed (NA): every coefficient it compares moves along a diverging direction of one of the fits.", call. = FALSE)
  attr(out, "method") <- paste0("Hausman-McFadden test of IIA (", switch(vcov, difference = "variance difference", joint = "joint (suest) covariance", fitted = "covariance at the full-model estimates, Vijverberg's H-hat"), ")")
  attr(out, "note") <- if (vcov == "difference" && any(!out$psd, na.rm = TRUE)) "psd = FALSE: the covariance difference is not positive semi-definite. A negative statistic gets p-value 1 (Hausman and McFadden's convention), though violations of IIA can also give negative values; a positive one is unreliable (the difference form over-rejects). Use vcov = \"joint\"." else NULL
  if (vcov != "joint" && !is.null(D$cluster))
    attr(out, "note") <- paste(c(attr(out, "note"), paste0("The ", vcov, " form takes the cases as independent; with the fit's cluster, vcov = \"joint\" is cluster-robust.")), collapse = " ")
  if (length(left)) attr(out, "hm_left_out") <- left
  class(out) <- c("iia_test", "data.frame")
  out
}

## a random half-split of the cases: Small and Hsiao's result needs the halves
## to be independent samples. A split stratified by the chosen alternative would
## fix each half's choice shares, so that the halves' estimates of the
## alternative-specific constants move together and the statistic falls short
## of its chi-square reference. With `need_all` (alternative-specific
## coefficients) every alternative must be chosen in both halves, and the split
## is drawn again until it is; NULL when no split can have that (an alternative
## chosen by fewer than two cases) or none of `tries` draws had it
.pc_half_split <- function(y, J, need_all = TRUE, tries = 1000L) {
  n <- length(y); nj <- tabulate(y, nbins = J)
  if (need_all && any(nj < 2L)) return(NULL)
  for (i in seq_len(tries)) {
    A <- sort(sample.int(n, n %/% 2L))
    if (!need_all) break
    nA <- tabulate(y[A], nbins = J)
    if (all(nA > 0L & nj - nA > 0L)) break
    if (i == tries) return(NULL)
  }
  list(A = A, B = setdiff(seq_len(n), A))
}

#' Small-Hsiao test of IIA
#'
#' The likelihood-ratio form of the IIA test with a random half-split of the
#' cases (Small and Hsiao 1985). The full model is estimated on both halves,
#' \eqn{\hat\theta_1} and \eqn{\hat\theta_2}, and combined as
#' \eqn{\hat\theta_{12} = \sqrt{1/2}\,\hat\theta_1 + (1 - \sqrt{1/2})\,\hat\theta_2};
#' the restricted model (alternative \eqn{d} dropped) is estimated on the second
#' half, \eqn{\hat\theta_r}, and the statistic is
#' \eqn{-2[\ell_2^r(\hat\theta_{12}) - \ell_2^r(\hat\theta_r)]} with the
#' second-half restricted log-likelihood \eqn{\ell_2^r}, chi-square on as many
#' degrees of freedom as restricted parameters under IIA. The weights
#' \eqn{\sqrt{1/2}} and \eqn{1 - \sqrt{1/2}} are what make the statistic
#' chi-square; the variant that drops them and also estimates the restricted
#' model on both halves (as in some earlier implementations) is twice a
#' chi-square and rejects far too often.
#'
#' The cases are split at random, as in Small and Hsiao (1985), whose result
#' needs the two halves to be independent samples; with alternative-specific
#' coefficients the split is drawn again until every alternative is chosen in
#' both halves. A split stratified by the chosen alternative would fix each
#' half's choice shares, so that the halves' estimates of the
#' alternative-specific constants move together and the statistic falls short
#' of its chi-square reference, by about one degree of freedom for each
#' constant.
#'
#' A half-sample fit whose coefficients diverge where the full fit's do not
#' (quasi-separation: a half that gets none of the cases of a rare alternative
#' with some value of a binary covariate) gives a statistic that reflects the
#' separation rather than IIA, so the split is drawn again until neither half
#' separates beyond the full fit; `draws` counts the splits drawn. A
#' divergence that the full fit has too is common to every fit and is kept.
#' Once 100 draws in a row have separated, as when an alternative is chosen by
#' a single case with some value of a binary covariate, so that one half
#' always lacks it, a split that separates is not drawn again and the
#' statistics that use the diverging equations are `NA`, with a warning.
#'
#' Results can depend heavily on
#' the random split: one split may give a large statistic that the next does
#' not. The test is one split chosen before the data are seen: fix `seed` in
#' advance (`small_hsiao(m, seed = )`) and report that split. A seed chosen
#' after seeing a result is not a test. In the package's size study on Fok
#' and Paap's (2025) first design, one split rejected a correct model 5.1 to
#' 6.5 percent of the time at the 5 percent level (10,000 samples at each of
#' 400 to 10,000 cases), and on samples simulated from the multinomial logit
#' fitted to `pa2006`, 4.7 to 6.0 percent. The median over
#' several splits is not a test at its level: under IIA the median of ten
#' p-values is rarely below 0.05 (in the same studies the median rejected at
#' most 0.02 percent of the time). `splits > 1` repeats the statistic on
#' independent splits and reports every one together with the median and the
#' share of splits rejecting at the 5 percent level, a description of how much
#' the statistic varies (Long and Freese 2014 recommend inspecting this
#' variability; [iia_tests()] reports the median over ten splits);
#' [boot_pvalue()] can calibrate the median. Dropping the base alternative is
#' handled by re-basing, as in [hausman_mcfadden()]. The test is not
#' frequency-weight exact: the halves are balanced in cases, not in weight. The
#' cases are taken as independent: a fit's `cluster` does not enter the
#' statistic. Not for fixed-effects fits.
#'
#' @param object A fitted [mnl()] model with at least three alternatives.
#'   A fit with diverging coefficients (separation) draws a warning: the
#'   contrasts then compare estimates that do not exist and can reject
#'   spuriously.
#' @param drop Alternatives to drop, one at a time; default all.
#' @param splits Number of independent half-splits (default 1, the test;
#'   more describe how the statistic varies across splits, see Details).
#' @param seed Optional seed for the splits; the caller's random-number stream
#'   is restored afterwards.
#' @return A data frame of class `"iia_test"` with one row per split and
#'   dropped alternative: `split`, `alternative`, `statistic`, `df`, `p.value`,
#'   `separated` (a fit behind that row has diverging coefficients in an
#'   equation the statistic uses: the full fit's divergence, which the halves
#'   share, or the restricted fit's, after which the statistic may reflect the
#'   separation rather than IIA; or no split without a further separated half
#'   was found, and the statistic is `NA`; a divergence confined to the
#'   dropped alternative's own equation does not mark the row), and `draws`
#'   (the number of random splits drawn for that split);
#'   with `splits > 1` the attribute `"summary"` holds per alternative, over
#'   the splits with a statistic, the
#'   median statistic, `median_p` (the chi-square p-value of
#'   that median, as [iia_tests()] reports it; descriptive, since the median of
#'   split statistics is not chi-square, and with an even number of splits not
#'   the median of the split p-values), the share of splits rejecting at
#'   5 percent, and the share of separated splits. [boot_pvalue()] calibrates the median (see the IIA vignette).
#' @references
#' Fok, D. and Paap, R. (2025). New misspecification tests for multinomial
#' logit models. \emph{Journal of Choice Modelling}, 54, 100531.
#' \doi{10.1016/j.jocm.2024.100531}
#'
#' Long, J.S. and Freese, J. (2014). \emph{Regression Models for Categorical
#' Dependent Variables Using Stata}, 3rd ed. College Station, TX: Stata Press.
#'
#' Small, K.A. and Hsiao, C. (1985). Multinomial logit specification tests.
#' \emph{International Economic Review}, 26, 619-627. \doi{10.2307/2526707}
#' @examples
#' set.seed(1)
#' d <- rmnl(1200, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
#' m <- mnl(y ~ x1 + x2, data = d)
#' small_hsiao(m, seed = 1)
#' small_hsiao(m, drop = "c", splits = 5, seed = 1)
#' @seealso [hausman_mcfadden()], [fp_tests()], [iia_tests()]
#' @family IIA tests
#' @export
small_hsiao <- function(object, drop = NULL, splits = 1L, seed = NULL) {
  .pc_check_mnl(object, "The Small-Hsiao test")
  .pc_no_firth(object, "The Small-Hsiao test")
  .pc_separation_warning(object, "The Small-Hsiao test")
  splits <- .pc_check_whole(splits, "splits")
  if (!is.null(seed)) {
    ## seed the splits without disturbing the caller's random-number stream
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    old <- get(".Random.seed", envir = globalenv()); on.exit(assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
  }
  D <- object$design
  if (any(D$w != 1)) warning("The Small-Hsiao halves are balanced in cases, not in weight; with frequency weights the sqrt(1/2) combination is only approximate.", call. = FALSE)
  drops <- .pc_resolve_drop(object, drop)
  wgt <- sqrt(0.5)
  ## the full fit's own diverging coefficients, which the halves then share: a
  ## divergence common to every fit does not disturb the statistic, one that
  ## only a half has does (DESIGN.md Phase 5, item 12)
  dv_full <- tryCatch(.pc_diverging(object$theta, D, object$scale), error = function(e) { .pc_pass_limit(e); NULL })
  dv_full <- length(dv_full) == D$K & dv_full %in% TRUE
  ## the alternatives whose equations diverge (0 for a generic coefficient,
  ## which enters every equation)
  div_alts <- function(dv) {
    nb <- setdiff(seq_len(D$J), D$base); a <- integer(0)
    if (D$p && any(dv[as.vector(D$idx$beta)]))
      a <- nb[unique(which(matrix(dv[as.vector(D$idx$beta)], nrow = D$p), arr.ind = TRUE)[, 2L])]
    if (length(D$idx$gamma) && any(dv[D$idx$gamma])) a <- c(a, 0L)
    unique(a)
  }
  ## a row uses a diverging equation unless every diverging equation is the
  ## dropped alternative's own (dropping the base re-bases every other
  ## equation on a new base, so then any divergence matters)
  uses <- function(a, d) length(a) > 0L && !(d != D$base && all(a == d))
  rows <- list(); capped <- list()
  ## a half-sample fit that diverges where the full fit does not (quasi-
  ## separation: a half that gets none of the cases of a rare alternative with
  ## some value of a binary covariate) makes the statistic reflect the
  ## separation rather than IIA, so the split is drawn again; once 100 draws in
  ## a row have separated, a split that separates is not drawn again (`fails`
  ## counts the draws in a row, across splits)
  fails <- 0L
  for (s in seq_len(splits)) {
    k <- 0L
    repeat {
      k <- k + 1L
      sp <- .pc_half_split(D$y, D$J, need_all = .pc_own_coef(D))
      if (is.null(sp)) {
        few <- D$levels[tabulate(D$y, nbins = D$J) < 2L]
        stop("The Small-Hsiao test needs every alternative chosen in both halves of its split, ",
             if (length(few)) paste0("and ", paste(few, collapse = ", "), if (length(few) > 1L) " are" else " is", " chosen by fewer than two cases.")
             else "and none of 1,000 random splits had that.", call. = FALSE)
      }
      DA <- .pc_subset_design(D, sp$A); DB <- .pc_subset_design(D, sp$B)
      r1 <- .pc_refit(DA, start = object$theta); r2 <- .pc_refit(DB, start = object$theta)
      dv_half <- (.pc_diverging(r1$coefficients, DA, r1$scale) | .pc_diverging(r2$coefficients, DB, r2$scale)) %in% TRUE
      if (!any(dv_half & !dv_full)) { fails <- 0L; break }
      fails <- fails + 1L
      if (fails >= 100L) break
    }
    new_alts <- div_alts(dv_half & !dv_full)
    if (length(new_alts)) capped[[length(capped) + 1L]] <- list(split = s, terms = D$par_names[dv_half & !dv_full])
    th12 <- wgt * r1$coefficients + (1 - wgt) * r2$coefficients
    sep_alts <- div_alts(dv_half)
    for (d in drops) {
      newbase <- if (d == D$base) setdiff(seq_len(D$J), d)[1L] else D$base
      DrB <- .pc_drop_alternative(DB, d, newbase)
      ## no split without a half that separates further: no statistic
      if (uses(new_alts, d)) {
        rows[[length(rows) + 1L]] <- data.frame(split = s, alternative = D$levels[d], statistic = NA_real_, df = DrB$K, p.value = NA_real_,
                                                separated = TRUE, draws = k, stringsAsFactors = FALSE)
        next
      }
      fit_r <- .pc_refit(DrB)
      ## theta_12 in the restricted parameterization (re-based when d is the base)
      th12_c <- if (newbase == D$base) th12 else { A <- .pc_rebase_matrix(D, newbase); v <- as.vector(A %*% th12); names(v) <- .pc_set_base(D, newbase)$par_names; v }
      sel <- match(DrB$par_names, names(th12_c))
      if (anyNA(sel)) stop("internal: restricted parameters do not match the full model.")
      ll12 <- -fit_r$fn$nll(unname(th12_c[sel]))
      stat <- -2 * (ll12 - fit_r$loglik)
      ## the row rests on a separated fit where an equation it uses diverges
      ## in the halves (as in the full fit) or in the restricted fit
      sep <- uses(sep_alts, d) || any(.pc_diverging(fit_r$coefficients, DrB, fit_r$scale))
      rows[[length(rows) + 1L]] <- data.frame(split = s, alternative = D$levels[d], statistic = stat, df = DrB$K,
                                              p.value = stats::pchisq(max(stat, 0), DrB$K, lower.tail = FALSE), separated = sep, draws = k, stringsAsFactors = FALSE)
    }
  }
  if (length(capped)) {
    tm <- unique(unlist(lapply(capped, `[[`, "terms"))); ss <- vapply(capped, `[[`, integer(1), "split")
    warning("The Small-Hsiao test: 100 random splits in a row gave half-sample fits with diverging coefficients beyond the full fit's (",
            paste(utils::head(tm, 6L), collapse = ", "), if (length(tm) > 6L) ", ..." else "",
            if (splits > 1L) paste0("; split", if (length(ss) > 1L) "s " else " ", paste(ss, collapse = ", ")) else "",
            "), so the statistics that use those equations are NA. A half separates when it gets none of the cases of a rare combination, ",
            "as when an alternative is chosen by a single case with some value of a binary covariate.", call. = FALSE)
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  attr(out, "method") <- "Small-Hsiao test of IIA (random half-split, sqrt(1/2) weighting)"
  if (splits > 1L) {
    ## over the splits with a statistic
    sm <- do.call(rbind, lapply(split(out, out$alternative), function(g) {
      ok <- !is.na(g$statistic); med <- if (any(ok)) stats::median(g$statistic[ok]) else NA_real_
      data.frame(alternative = g$alternative[1L], median_statistic = med, df = g$df[1L],
                 median_p = stats::pchisq(med, g$df[1L], lower.tail = FALSE), share_reject_05 = if (any(ok)) mean(g$p.value[ok] < 0.05) else NA_real_,
                 share_separated = mean(g$separated), stringsAsFactors = FALSE) }))
    rownames(sm) <- NULL
    attr(out, "summary") <- sm[match(D$levels[drops], sm$alternative), ]
  }
  class(out) <- c("iia_test", "data.frame")
  out
}

## the pairwise machinery of Fok and Paap: for each pair (j, m) the cases with
## both alternatives available and y in {j, m}, the difference design
## Delta = D_j - D_m (so V_j - V_m = Delta' theta + o_j - o_m), the binary
## outcome 1{y = j}, and the instruments zeta = (x, w_j - w_m)
##
## The instruments are put on a canonical scale (DESIGN.md Phase 4g): x is
## replaced by sqrt(n) Q of its QR decomposition over all cases, and the
## differences w_j - w_m by the same for their rows stacked over the pairs.
## The moment conditions are the same ones (a fixed invertible transformation
## of each pair's block), and Q does not change when a covariate is rescaled
## or, with the constant first, centered, so neither do the moment covariance,
## its condition number, the directions a generalized inverse drops, and Q2.
## A design matrix that qr() finds rank-deficient is left as it is.
## the pairs of alternatives: all of them, or those of every alternative with
## `pbase` (base pairs). The parameters stay in the model's parametrization
## (base D$base), whatever the base of the pairs
.pc_pairs <- function(D, pairs, pbase = D$base) {
  J <- D$J; n <- D$n; p <- D$p; q <- D$q; K <- p * (J - 1L) + q
  nonbase <- setdiff(seq_len(J), D$base)
  blk <- function(j) if (j == D$base || p == 0L) integer(0) else (match(j, nonbase) - 1L) * p + seq_len(p)
  pl <- if (pairs == "base") lapply(setdiff(seq_len(J), pbase), function(j) c(j, pbase)) else utils::combn(J, 2L, simplify = FALSE)
  P <- lapply(pl, function(pr) {
    j <- pr[1L]; m <- pr[2L]
    cases <- which(D$avail[, j] == 1L & D$avail[, m] == 1L & (D$y == j | D$y == m))
    nc <- length(cases)
    Delta <- matrix(0, nc, K)
    if (p) { if (j != D$base) Delta[, blk(j)] <- D$X[cases, , drop = FALSE]; if (m != D$base) Delta[, blk(m)] <- Delta[, blk(m)] - D$X[cases, , drop = FALSE] }
    Wd <- if (q) D$W[(cases - 1L) * J + j, , drop = FALSE] - D$W[(cases - 1L) * J + m, , drop = FALSE] else matrix(0, nc, 0L)
    if (q) Delta[, p * (J - 1L) + seq_len(q)] <- Wd
    list(j = j, m = m, cases = cases, Delta = Delta, odiff = D$off[cases, j] - D$off[cases, m],
         yj = as.numeric(D$y[cases] == j), zeta = cbind(D$X[cases, , drop = FALSE], Wd), w = D$w[cases])
  })
  ## the columns are first scaled to unit length, so that the decomposition
  ## is as accurate in the data's units as in any other
  canon <- function(Z) {
    if (!ncol(Z) || nrow(Z) < ncol(Z)) return(NULL)
    cs <- sqrt(colSums(Z^2))
    if (!all(is.finite(cs)) || any(cs == 0)) return(NULL)
    qrz <- qr(Z / rep(cs, each = nrow(Z)), tol = 1e-13)        # the design has passed the fit's identification check
    if (qrz$rank < ncol(Z)) return(NULL)
    Ri <- tryCatch(backsolve(qr.R(qrz), diag(ncol(Z))), error = function(e) { .pc_pass_limit(e); NULL })
    if (is.null(Ri) || !all(is.finite(Ri))) NULL else (Ri / cs) * sqrt(nrow(Z))
  }
  Tx <- if (p) canon(D$X) else NULL
  Tw <- if (q) canon(do.call(rbind, lapply(P, function(pr) pr$zeta[, p + seq_len(q), drop = FALSE]))) else NULL
  lapply(P, function(pr) {
    if (!is.null(Tx)) pr$zeta[, seq_len(p)] <- pr$zeta[, seq_len(p), drop = FALSE] %*% Tx
    if (!is.null(Tw)) pr$zeta[, p + seq_len(q)] <- pr$zeta[, p + seq_len(q), drop = FALSE] %*% Tw
    pr
  })
}

## composite-likelihood estimator over the pairs by Newton (the pairwise logit
## log-likelihood is concave); returns the estimate, the sensitivity H (sum of
## weighted Lambda(1-Lambda) Delta Delta'), and the per-case summed scores
.pc_cl_fit <- function(P, theta0, n, K, B = NULL) {
  theta <- theta0
  ## the composite log-likelihood, its gradient and its sensitivity at theta
  at <- function(theta) {
    ll <- 0; g <- numeric(K); H <- matrix(0, K, K)
    for (pr in P) {
      eta <- as.vector(pr$Delta %*% theta) + pr$odiff; lam <- stats::plogis(eta)
      ll <- ll + sum(pr$w * (pr$yj * stats::plogis(eta, log.p = TRUE) + (1 - pr$yj) * stats::plogis(-eta, log.p = TRUE)))
      g <- g + colSums(pr$w * (pr$yj - lam) * pr$Delta)
      H <- H + crossprod(pr$Delta * sqrt(pr$w * lam * (1 - lam)))
    }
    list(ll = ll, g = g, H = H)
  }
  ## Newton over every coefficient, or, for a fit with diverging directions,
  ## over the coordinates of a basis B of the other directions: theta moves
  ## in the span of B and keeps theta0's component along the rest (fp_tests()).
  ## A step is halved until the composite log-likelihood does not fall (it is
  ## concave, but a full step from a point with fitted probabilities near 0
  ## or 1 can overshoot by orders of magnitude). The fit has failed, and Q1
  ## is not computed, when the sensitivity is singular in the coordinates of
  ## the search (the pairwise likelihoods do not identify them: more
  ## directions diverge than the ones left out) or an iterate is not finite;
  ## it has converged when a full step is taken from a Newton decrement g' H^-1 g below 1e-8
  cur <- at(theta); failed <- FALSE; done <- FALSE
  for (it in seq_len(100L)) {
    Hb <- if (is.null(B)) cur$H else crossprod(B, cur$H %*% B); gb <- if (is.null(B)) cur$g else as.vector(crossprod(B, cur$g))
    iv <- .pc_inverse(Hb)
    if (isTRUE(iv$ginv) || !all(is.finite(iv$inv))) { failed <- TRUE; break }
    step <- as.vector(iv$inv %*% gb); dec <- sum(gb * step)
    if (!all(is.finite(step))) { failed <- TRUE; break }
    for (h in 0:30) {
      tn <- theta + (if (is.null(B)) step else as.vector(B %*% step)) / 2^h
      nx <- at(tn)
      if (is.finite(nx$ll) && nx$ll >= cur$ll - 1e-10 * max(1, abs(cur$ll))) break
    }
    if (!is.finite(nx$ll) || nx$ll < cur$ll - 1e-10 * max(1, abs(cur$ll))) break
    theta <- tn; cur <- nx
    if (dec < 1e-8 && h == 0L) { done <- TRUE; break }               # the full step from a decrement below 1e-8 is taken, then the search ends
  }
  ## the per-case scores summed over pairs, and Fok and Paap's (2025, eq. 9)
  ## estimate of the sensitivity: the sum over pairs and cases of the outer
  ## products of the pair-level scores (under the null each pair's
  ## information equality makes it an estimate of H)
  S <- matrix(0, n, K); H_opg <- matrix(0, K, K)
  for (pr in P) {
    eta <- as.vector(pr$Delta %*% theta) + pr$odiff; lam <- stats::plogis(eta)
    S[pr$cases, ] <- S[pr$cases, ] + (pr$yj - lam) * pr$Delta
    H_opg <- H_opg + crossprod(pr$Delta * ((pr$yj - lam) * sqrt(pr$w)))
  }
  list(theta = theta, H = cur$H, H_opg = H_opg, scores = S, converged = !failed && done, failed = failed || !all(is.finite(theta)))
}

## per-case moment matrix (n x M) and the Jacobian of the mean moment (M x K)
.pc_gmm_moments <- function(P, theta, n, K, nz, w, cl = NULL, omega = TRUE) {
  ## G holds the UNWEIGHTED per-case moments; the weights enter once, in the
  ## mean sum(w g) / N_w and in the covariance sum(w g g') / N_w (the duplicated-
  ## rows forms), never squared. With a cluster the covariance is that of the
  ## cluster sums, sum_c (sum_{i in c} w_i g_i)(...)' / N_w, the convention of
  ## the package's cluster sandwich (DESIGN.md Phase 5, item 7)
  M <- length(P) * nz; nw <- sum(w)
  G <- matrix(0, n, M); Dm <- matrix(0, M, K)
  for (b in seq_along(P)) {
    pr <- P[[b]]
    eta <- as.vector(pr$Delta %*% theta) + pr$odiff; lam <- stats::plogis(eta)
    cols <- (b - 1L) * nz + seq_len(nz)
    G[pr$cases, cols] <- (pr$yj - lam) * pr$zeta
    Dm[cols, ] <- -crossprod(pr$zeta, pr$w * lam * (1 - lam) * pr$Delta) / nw
  }
  Om <- if (!omega) NULL else if (is.null(cl)) crossprod(G * sqrt(w)) / nw else crossprod(as.matrix(rowsum(G * w, cl))) / nw
  list(G = G, D = Dm, gbar = colSums(G * w) / nw, Omega = Om, nw = nw)
}

## The GMM estimator with the weight matrix W held fixed (DESIGN.md Phase 5,
## item 1): Newton steps on Q_W = N_w gbar' W gbar with its exact Hessian,
## 2 N_w (D'W D + S), where S = sum_m (W gbar)_m d2 gbar_m / dtheta dtheta'
## (for the pairwise logit moments, -sum_i w_i lam (1 - lam) (1 - 2 lam)
## (zeta_i' v_b) Delta_i Delta_i' / N_w, with v_b pair b's block of W gbar).
## Where D'W D + S is not positive definite the Gauss-Newton step (S
## dropped) is taken instead. Gauss-Newton alone converges only linearly
## when the overidentified residual is large: on audit data sets at N = 400
## it lost 2 percent of the gap per step and stopped 1e-5 short after 100
## steps. Each step is halved (up to 30 times) until Q_W falls. The minimum
## is reached when the decrement N_w r' step (r = D'W gbar), the fall in Q_W
## the local model predicts, is below 1e-14 max(1, Q_W), about the rounding
## level of Q_W (below it the halving would act on rounding noise), or below
## 1e-8 of Q_W where no halving makes Q_W fall (the full step is then taken);
## at most 100 steps. The tolerance is tight because the reported J is
## evaluated with the weight matrix at the estimate, so it inherits the
## estimate's error at first order. Where D'W D is singular the step is
## taken on its generalized inverse (`ginv`).
.pc_gmm_fixed_w <- function(P, th, W, n, K, nz, w) {
  mm <- .pc_gmm_moments(P, th, n, K, nz, w, omega = FALSE); nw <- mm$nw
  Qf <- function(gb) nw * as.numeric(crossprod(gb, W %*% gb))
  Q <- Qf(mm$gbar); ginv <- FALSE; failed <- FALSE; done <- FALSE; steps <- 0L
  curv <- function(theta, v) {
    S <- matrix(0, K, K)
    for (b in seq_along(P)) {
      pr <- P[[b]]
      lam <- stats::plogis(as.vector(pr$Delta %*% theta) + pr$odiff)
      zv <- as.vector(pr$zeta %*% v[(b - 1L) * nz + seq_len(nz)])
      S <- S - crossprod(pr$Delta, (pr$w * lam * (1 - lam) * (1 - 2 * lam) * zv) * pr$Delta)
    }
    S / nw
  }
  for (it in seq_len(100L)) {
    v <- as.vector(W %*% mm$gbar)
    A <- crossprod(mm$D, W %*% mm$D); r <- as.vector(crossprod(mm$D, v))
    Hn <- A + curv(th, v); Hn <- (Hn + t(Hn)) / 2
    sc <- .pc_unit_diag(Hn)
    Rn <- if (all(is.finite(sc)) && all(sc > 0)) tryCatch(chol(Hn / tcrossprod(sc)), error = function(e) { .pc_pass_limit(e); NULL }) else NULL
    if (!is.null(Rn) && min(diag(Rn))^2 > 1e-10 * max(diag(Rn))^2) {
      step <- backsolve(Rn, forwardsolve(t(Rn), r / sc)) / sc
    } else {
      iv <- .pc_inverse(A); if (isTRUE(iv$ginv)) ginv <- TRUE
      step <- as.vector(iv$inv %*% r)
    }
    if (!all(is.finite(step)) || !is.finite(Q)) { failed <- TRUE; break }
    dec <- nw * sum(r * step)
    if (dec < 1e-14 * max(1, Q)) { done <- TRUE; break }
    ok <- FALSE
    for (h in 0:30) {
      tn <- th - step / 2^h
      mn <- .pc_gmm_moments(P, tn, n, K, nz, w, omega = FALSE); Qn <- Qf(mn$gbar)
      if (is.finite(Qn) && Qn < Q) { ok <- TRUE; break }
    }
    if (!ok) {
      ## the predicted fall is below what rounding of Q_W can show: the full
      ## step is taken and the minimum is reached
      if (dec < 1e-8 * max(1, Q)) { th <- th - step; Q <- Qf(.pc_gmm_moments(P, th, n, K, nz, w, omega = FALSE)$gbar); steps <- it; done <- TRUE }
      break
    }
    th <- tn; mm <- mn; Q <- Qn; steps <- it
  }
  list(theta = th, Q = Q, converged = done, ginv = ginv, failed = failed, steps = steps)
}

## the CUE objective at theta, with its exact gradient and its approximate
## Hessian (see .pc_gmm_cue()); Q = Inf where the reduced moment covariance
## is not positive definite
.pc_cue_objective <- function(P, theta, n, K, nz, w, cl, E, dsc, grad = TRUE) {
  nwt <- sum(w)
  mm <- .pc_gmm_moments(P, theta, n, K, nz, w, cl)
  Er <- E / dsc
  Om <- crossprod(Er, mm$Omega %*% Er); gr <- as.vector(crossprod(Er, mm$gbar))
  Rc <- tryCatch(chol((Om + t(Om)) / 2), error = function(e) { .pc_pass_limit(e); NULL })
  if (is.null(Rc) || !all(is.finite(gr))) return(list(Q = Inf))
  lam <- backsolve(Rc, forwardsolve(t(Rc), gr))
  Q <- nwt * sum(gr * lam)
  if (!grad) return(list(Q = Q))
  eta <- as.vector(Er %*% lam)
  a <- as.vector(mm$G %*% eta)
  if (!is.null(cl)) { gi <- match(cl, unique(cl)); a <- as.vector(rowsum(w * a, gi))[gi] }
  g <- numeric(K)
  for (b in seq_along(P)) {
    pr <- P[[b]]
    lamp <- stats::plogis(as.vector(pr$Delta %*% theta) + pr$odiff)
    zb <- as.vector(pr$zeta %*% eta[(b - 1L) * nz + seq_len(nz)])
    g <- g - 2 * colSums((pr$w * (1 - a[pr$cases]) * lamp * (1 - lamp) * zb) * pr$Delta)
  }
  Dr <- crossprod(Er, mm$D)
  RD <- forwardsolve(t(Rc), Dr)
  list(Q = Q, grad = g, H = 2 * nwt * crossprod(RD), Omega = mm$Omega)
}

## The continuously updated GMM estimator (Hansen, Heaton and Yaron 1996;
## DESIGN.md Phase 5, item 2) from one start: Q(theta) = N_w gbar' Omega^-1
## gbar with Omega the moment covariance at theta, the moments reduced to the
## basis E (M x r) of the column space of the normalized covariance at the
## MLE (dsc its normalizing scale), so that the objective stays smooth where
## moments are linearly dependent. The gradient is exact:
## dQ = 2 sum_i w_i (1 - a_i) eta' dg_i, eta = E Omega_r^-1 gbar_r / dsc and
## a_i = g_i' eta (with a cluster, the cluster sum's sum_{i in c} w_i g_i' eta).
## Gauss-Newton steps on the approximate Hessian 2 N_w D_r' Omega_r^-1 D_r,
## halved until Q does not rise; converged when half the decrement is below
## 1e-8. A run not converged after 100 steps is continued by BFGS in the
## coordinates whitened by that Hessian, and the test applied at its end.
.pc_gmm_cue <- function(P, th, n, K, nz, w, cl, E, dsc) {
  at <- function(theta, grad = TRUE) .pc_cue_objective(P, theta, n, K, nz, w, cl, E, dsc, grad)
  cur <- at(th); steps <- 0L; done <- FALSE
  if (!is.finite(cur$Q)) return(list(theta = th, Q = Inf, converged = FALSE, steps = 0L))
  for (it in seq_len(100L)) {
    iv <- .pc_inverse(cur$H); step <- as.vector(iv$inv %*% cur$grad)
    if (!all(is.finite(step))) break
    if (0.5 * sum(cur$grad * step) < 1e-8) { done <- TRUE; break }
    ok <- FALSE
    for (h in 0:30) {
      tn <- th - step / 2^h; nx <- at(tn)
      if (is.finite(nx$Q) && nx$Q <= cur$Q) { ok <- TRUE; break }
    }
    if (!ok) break
    th <- tn; cur <- nx; steps <- it
  }
  ## one BFGS pass in whitened coordinates u (theta = th0 + L u, L L' = H^-1
  ## at th0). Not restarted: a persistent search from here reaches minima in
  ## degenerate regions, where the moment covariance is nearly singular or
  ## the moments of most cases vanish at extreme estimates (DESIGN.md Phase
  ## 5, item 9); a run that ends lower without converging is warned about
  if (!done) {
    iv <- .pc_inverse(cur$H); L <- tryCatch(t(chol((iv$inv + t(iv$inv)) / 2)), error = function(e) { .pc_pass_limit(e); diag(K) })
    th0 <- th
    o <- tryCatch(stats::optim(numeric(K), function(u) { v <- at(th0 + as.vector(L %*% u), grad = FALSE)$Q; if (is.finite(v)) v else 1e300 },
                               function(u) { v <- at(th0 + as.vector(L %*% u)); if (is.finite(v$Q)) as.vector(crossprod(L, v$grad)) else rep(0, K) },
                               method = "BFGS", control = list(maxit = 1000L, reltol = 1e-15)),
                  error = function(e) { .pc_pass_limit(e); NULL })
    if (!is.null(o)) {
      tn <- th0 + as.vector(L %*% o$par); nx <- at(tn)
      if (is.finite(nx$Q) && nx$Q <= cur$Q) { th <- tn; cur <- nx }
      iv <- .pc_inverse(cur$H); step <- as.vector(iv$inv %*% cur$grad)
      done <- all(is.finite(step)) && 0.5 * sum(cur$grad * step) < 1e-8
    }
  }
  if (done) {
    ## the minimum is confirmed on the exact Hessian, differenced from the
    ## exact gradient in the coordinates u whitened by the Gauss-Newton
    ## Hessian (theta = th + L u). The Gauss-Newton decrement above can be
    ## small where the exact Hessian is indefinite, on a ridge of the
    ## objective where the moment covariance is nearly singular (DESIGN.md
    ## Phase 5, item 9): the run counts as converged only where the exact
    ## Hessian is positive definite and the exact Newton decrement is below
    ## 1e-8. Newton steps on it then polish theta, which the test above
    ## leaves up to 4e-4 off along weakly identified directions while Q is
    ## accurate to 1e-8; a step is kept only if Q does not rise beyond rounding
    done <- FALSE
    iv <- .pc_inverse(cur$H); L <- tryCatch(t(chol((iv$inv + t(iv$inv)) / 2)), error = function(e) { .pc_pass_limit(e); NULL })
    if (!is.null(L)) for (k in 1:4) {
      h <- 1e-4
      Hu <- vapply(seq_len(K), function(j) {
        gp <- at(th + h * L[, j]); gm <- at(th - h * L[, j])
        if (!is.finite(gp$Q) || !is.finite(gm$Q)) return(rep(NA_real_, K))
        as.vector(crossprod(L, gp$grad - gm$grad)) / (2 * h)
      }, numeric(K))
      if (anyNA(Hu)) { done <- FALSE; break }
      ## the differenced Hessian is accurate to about its asymmetry: where its
      ## smallest eigenvalue is not above that, as near a singular moment
      ## covariance, it cannot tell a minimum from a saddle, and the run does
      ## not count as converged
      Hs <- (Hu + t(Hu)) / 2
      ev1 <- min(eigen(Hs, symmetric = TRUE, only.values = TRUE)$values)
      if (!is.finite(ev1) || ev1 <= max(abs(Hu - t(Hu)))) { done <- FALSE; break }
      Ru <- tryCatch(chol(Hs), error = function(e) { .pc_pass_limit(e); NULL })
      if (is.null(Ru)) { done <- FALSE; break }
      gu <- as.vector(crossprod(L, cur$grad))
      su <- backsolve(Ru, forwardsolve(t(Ru), gu))
      done <- 0.5 * sum(gu * su) < 1e-8
      if (max(abs(su)) < 1e-10) break
      tn <- th - as.vector(L %*% su); nx <- at(tn)
      if (!is.finite(nx$Q) || nx$Q > cur$Q + 1e-12 * max(1, cur$Q)) break
      th <- tn; cur <- nx
    }
  }
  list(theta = th, Q = cur$Q, converged = done, steps = steps, Omega = cur$Omega)
}

## the few-clusters rule (DESIGN.md Phase 5, item 7): a cluster-robust
## sandwich from G clusters, whose scores sum to zero at the estimates, has
## rank at most G - 1, so a test of dimension d >= G is not computed (Q2's
## moments do not sum to zero; its rule is in fp_tests())
.pc_few_clusters <- function(d, G) !is.null(G) && d >= G
.pc_few_clusters_warning <- function(what, d, G) {
  warning(what, " is not computed (NA): its covariance is cluster-robust with ", G, " clusters, and a statistic of ", d,
          " dimensions needs at least ", d + 1L, " clusters (a cluster covariance from G clusters has rank at most G - 1).", call. = FALSE)
}

#' Fok-Paap tests of multinomial logit misspecification
#'
#' The two tests of Fok and Paap (2025), built on the property that under the
#' multinomial logit the choice between any two alternatives \eqn{j, m}, given
#' that one of them is chosen, is a binary logit in the utility difference
#' \eqn{V_j - V_m}. Pairs are the \eqn{J - 1} base pairs or all
#' \eqn{J(J-1)/2} pairs.
#'
#' **Composite-likelihood Hausman test (Q1).** The pairwise composite
#' likelihood estimator \eqn{\hat\theta_{CL}} maximizes the sum over pairs and
#' cases of the binary logit log-likelihoods. Under correct specification the
#' MLE and the CL estimator are both consistent and only the MLE is
#' efficient, so
#' \eqn{Q_1 = (\hat\theta_{ML} - \hat\theta_{CL})'(V_{CL} - V_{ML})^{-1}(\hat\theta_{ML} - \hat\theta_{CL})}
#' is chi-square on \eqn{\dim\theta} degrees of freedom (F&P eq. 18).
#' `vcov = "difference"` (default) is Fok and Paap's statistic: \eqn{V_{ML}}
#' is the inverse information and \eqn{V_{CL} = H^{-1} J H^{-1}} the Godambe
#' sandwich with \eqn{J} the outer product of the case-level scores and
#' \eqn{H} the sum over pairs and cases of the outer products of the
#' pair-level scores (F&P eqs. 8-10), all sums over the cases, the form that
#' reproduces their Table 5. The composite-likelihood estimator is
#' nearly efficient under the multinomial logit, so \eqn{V_{CL} - V_{ML}} is a
#' small difference of two separately estimated matrices and is often
#' indefinite. Negative statistics are common: `psd` reports whether the
#' difference was positive semi-definite, and the p-value refers
#' `max(statistic, 0)` to the chi-square, so a negative statistic gets
#' p-value 1, as in Fok and Paap (2025, Section 3.3). They find the test
#' oversized: at the 5 percent level it rejected a correct model 7 to 14
#' percent of the time with all pairs and 8 to 11 percent with base pairs,
#' more often in larger samples (their Table 3). `vcov = "joint"` instead
#' estimates the covariance of \eqn{\hat\theta_{ML} - \hat\theta_{CL}}
#' directly, from the stacked influence functions
#' \eqn{V_{ML} s^{ML}_i - H_{CL}^{-1} s^{CL}_i} of the two estimators, with
#' \eqn{H_{CL}} the analytic Hessian of the composite likelihood, as the joint
#' form of [hausman_mcfadden()] does. It is positive semi-definite by
#' construction, cluster-robust when the fit's covariance is clustered (the
#' difference form takes the cases as independent), and conservative in the
#' package's simulations.
#'
#' **GMM overidentification test (Q2).** With moment conditions
#' \eqn{E[(1\{y = j\} - \Lambda(V_j - V_m))\, 1\{y \in \{j, m\}\}\, \zeta] = 0}
#' for every pair, instruments \eqn{\zeta = (x, w_j - w_m)}, the parameters are
#' overidentified and Hansen's J statistic at the efficient GMM estimate is
#' chi-square on (number of moments \eqn{-} number of parameters) degrees of
#' freedom (F&P eq. 19). `gmm = "cue"` (default) is the continuously updated
#' estimator (Hansen, Heaton and Yaron 1996): the weight matrix is the
#' inverse empirical covariance of the moments (F&P eq. 15) at the parameters
#' themselves, and \eqn{Q_2} is the minimum of the objective. It reproduces
#' the GMM estimates and \eqn{Q_2} statistics of Fok and Paap's Table 5 to
#' every printed digit; their text describes the iterated estimator below,
#' which does not. The search starts from the MLE and from the two-step
#' estimate and keeps the lower minimum. Where the two reach different
#' minima, a warning gives both. Where neither reaches a minimum, \eqn{Q_2}
#' is `NA`, with a warning: the search can run toward extreme
#' estimates, at which the moments of most cases vanish, as with base pairs
#' against an alternative that is almost never chosen, or end where the
#' moment covariance is nearly singular, as in 2 to 4 percent of samples
#' drawn from the multinomial logit fitted to `pa2006`. Where one
#' does not converge and gets lower than the other's minimum, a warning says
#' so. The objective can have several minima, some where the moment
#' covariance is nearly singular; a search from two starts does not
#' guarantee the lowest. A run counts as converged only where the exact
#' Hessian, differenced from the exact gradient, is positive definite by
#' more than its error from the differencing; that does not exclude minima
#' where the moment covariance is nearly singular. `gmm = "two-step"` is
#' Hansen's two-step estimator: the weight matrix is evaluated at the MLE, the
#' parameters are re-estimated under it, and the statistic is evaluated at
#' that estimate with its own weight matrix. That statistic is the
#' continuously updated objective at an estimate that does not minimize it,
#' so it is at least that objective's minimum, and it rejects more often: in
#' the package's checks (four alternatives, 1,000 cases, 9 degrees of
#' freedom, a correct model), 12.2 percent of the time at the 5 percent level
#' against 3.6 percent for the continuously updated statistic and 1.4 percent
#' for the projected form below. `gmm = "iterated"` repeats that
#' update until the estimate stops moving, at most `maxit` times, as Fok and
#' Paap's text describes. The iteration need not settle: it can cycle among
#' a few points even under a correct model (in the package's size study on
#' Fok and Paap's first design, in 3,752 of 10,000 samples of 400 cases and
#' 568 of 10,000 of 10,000 cases), and more
#' so with thinly chosen pairs or a misspecified model. A warning is then
#' issued and the last iterate is used.
#' `gmm = "projected"` evaluates the moments at the MLE and projects out the
#' estimated directions (Newey's conditional-moment / C form), which has the
#' same asymptotic distribution without a GMM optimization. The two-step and
#' iterated estimators minimize each objective by damped Newton steps, the
#' continuously updated one by damped Gauss-Newton steps (then BFGS); each
#' reports in
#' `details$gmm_converged` whether it reached the minimum; a warning says when
#' it did not. All four have the same degrees of freedom. With case-specific
#' covariates only, the overidentifying restrictions come from using more
#' than \eqn{J - 1} pairs and carry information only through the covariates
#' (with intercepts alone the model is saturated): with few or weak
#' covariates the moment covariance is near singular and the test has little
#' power; its reciprocal condition number is reported. Where the moments are
#' linearly dependent (one binary covariate, say) the moment covariance is
#' singular: the statistic is then computed on its column space, its
#' degrees of freedom are the rank of the moment covariance minus the number
#' of parameters, and a warning says so.
#'
#' **Pairs.** All pairs (default) avoids a choice among them. Base pairs are
#' the \eqn{J - 1} pairs of every alternative with one base, by default the
#' most chosen alternative (the largest weighted count of choices; the first
#' in the order of the alternatives on a tie), as in Fok and Paap's
#' simulations and application (they derive it as a heuristic, Appendix
#' A.1). A pair's cases are those with both alternatives available, so where
#' choice sets vary the default is the most chosen of the alternatives
#' available in every case, if there is one. `base` names another, by label
#' or by position in the order of the alternatives. The estimates are
#' reported in the model's own parametrization, whatever the base of the
#' pairs. Fok and Paap assume a fixed choice set; with varying ones each pair
#' uses the cases where both its alternatives are available.
#'
#' **Clustered data.** Fok and Paap take the cases as independent, as Q1's
#' difference form does. On a fit whose covariance is clustered
#' (`se = "cluster"`), the package's joint form of Q1 sums the influence
#' functions by cluster, and Q2's moment covariance is that of the cluster
#' sums of the moments (uncentered, as in F&P eq. 15). Their chi-square
#' references hold as the number of clusters \eqn{G} grows. Q1's joint
#' covariance has rank at most \eqn{G - 1} (the influence functions sum to
#' zero), so where \eqn{G} is not larger than the number of coefficients
#' compared, Q1 is `NA`, with a warning. With \eqn{G} only a few times that
#' number it rejects well above the nominal level: in the package's checks,
#' with 7 coefficients compared and the cases independent, 33 percent of the
#' time at the 5 percent level with 20 clusters and 11 percent with 60.
#' \eqn{Q_2} cannot exceed
#' \eqn{G}, since it is \eqn{1'P1} with \eqn{1} a vector of \eqn{G} ones and
#' \eqn{P} the projection onto the span of the moments' cluster sums (each a
#' vector over the clusters). It is `NA`, with a warning, where the cluster
#' sums do not span the moments: where \eqn{G} is not larger than the number
#' of linearly independent moments, or some moments vary in few clusters. A
#' note gives the smallest p-value it can reach when that is above 0.001.
#' The uncentered covariance reproduces Fok and Paap's statistic when every
#' case is its own cluster. Centering it at the mean of the cluster sums
#' would turn the statistic at a given estimate into \eqn{Q_2 G / (G - Q_2)},
#' which has no ceiling; the continuously updated estimate is the same
#' either way. With few clusters the chi-square reference of the uncentered
#' \eqn{Q_2} is conservative, and that of the centered value rejects too
#' often. In a linear Gaussian benchmark, where \eqn{Q_2 / G} has the
#' Beta(df/2, (G - df)/2) distribution, the chi-square test at the 5 percent
#' level with 9 degrees of freedom rejects 0.2 percent of the time with 20
#' clusters and 3.5 percent with 60, and the centered value 47 and 14
#' percent.
#'
#' **Units of the covariates.** Where they are computed, neither statistic depends on the units of the
#' covariates, on their centering, or on a factor's reference level. The
#' instruments of \eqn{Q_2} are put on a canonical scale before the moments
#' are formed, and the contrast of \eqn{Q_1} is whitened by the covariance
#' of the maximum-likelihood estimator, so that the directions a generalized
#' inverse drops are the same in any parametrization.
#'
#' **When the tests are not computed.** Both tests compare estimators at the
#' fit. Where the fit's information matrix is ill-conditioned on the
#' directions compared (reciprocal condition number of its normalized form
#' below 1e-9, the rule of the fit's `ill_conditioned` flag), the estimates
#' are determined to few digits along some direction and the statistics
#' would depend on where the optimizer stopped: both are `NA`, with a
#' warning. That condition number does not depend on the covariates' units,
#' but a covariate far from its origin (a calendar year) is nearly collinear
#' with the constant and can bring it below the bound; centering it helps.
#' \eqn{Q_1} is also `NA` when the composite-likelihood estimator
#' does not exist (its sensitivity matrix is singular).
#'
#' @param object A fitted [mnl()] model with at least three alternatives.
#'   A fit with diverging coefficients (separation) draws a warning. Along a
#'   diverging direction neither estimator has an estimate, so \eqn{Q_1}
#'   leaves those directions out: the composite-likelihood estimator keeps
#'   the fit's values along them, the two estimators are compared on the
#'   other directions, and the degrees of freedom are reduced by their
#'   number (`attr(, "details")$q1_left_out` names the coefficients that move
#'   along them and `$q1_left_out_rank` counts the directions; a separated
#'   reference cell is one direction through an intercept and a dummy, whose
#'   sum stays in the comparison). The statistic then does not depend on
#'   where the optimizer stopped. \eqn{Q_2} is not computed (`NA`): its
#'   moment conditions have no finite solution along a diverging direction,
#'   and the moments at the point where the optimizer stopped depend on that
#'   point.
#'   In [boot_pvalue()] a replicate that separates has fewer degrees of
#'   freedom than the observed statistic it is compared with.
#' @param pairs `"all"` (default) or `"base"`; see Details.
#' @param tests Which tests to compute: `"cl"`, `"gmm"`, or both (default).
#' @param gmm `"cue"` (default), `"two-step"`, `"iterated"`, or `"projected"`; see Details.
#' @param vcov The covariance in \eqn{Q_1}: `"difference"` (default, Fok and Paap's) or
#'   `"joint"`; see Details.
#' @param maxit Maximum number of weight-matrix updates for `gmm = "iterated"`.
#' @param base For `pairs = "base"`, the alternative every pair includes (a
#'   label, or a position in the order of the alternatives); default the most
#'   chosen. Ignored, with a warning, for all pairs.
#' @return A data frame of class `"iia_test"` with one row per test:
#'   `test`, `statistic`, `df`, `p.value`, `psd`, and `pairs`. The attribute
#'   `"details"` holds the CL estimate `theta_cl` and its covariance
#'   `vcov_cl` (with eq. 9's sensitivity for `vcov = "difference"`, the
#'   analytic one for `"joint"`), the GMM estimate `theta_gmm`, whether the
#'   GMM estimator reached its minimum (`gmm_converged`), `gmm_iterations`
#'   (the Gauss-Newton steps of the CUE run kept, the weight-matrix updates
#'   of the two-step and iterated estimators, 0 for projected), the base of
#'   the pairs (`base`), for CUE the value of the objective where the search
#'   from each start ended (`cue_minima`) and whether it reached a minimum
#'   there (`cue_converged`), and the rank and reciprocal condition number of the
#'   moment covariance; on a separated fit also `q1_left_out` and
#'   `q1_left_out_rank`, and `theta_cl` then equals the fit along the directions
#'   left out, where `vcov_cl` has no variance.
#' @references
#' Fok, D. and Paap, R. (2025). New misspecification tests for multinomial
#' logit models. \emph{Journal of Choice Modelling}, 54, 100531.
#' \doi{10.1016/j.jocm.2024.100531}
#'
#' Varin, C., Reid, N. and Firth, D. (2011). An overview of composite
#' likelihood methods. \emph{Statistica Sinica}, 21, 5-42.
#'
#' Hansen, L.P. (1982). Large sample properties of generalized method of
#' moments estimators. \emph{Econometrica}, 50, 1029-1054.
#' \doi{10.2307/1912775}
#'
#' Hansen, L.P., Heaton, J. and Yaron, A. (1996). Finite-sample properties of
#' some alternative GMM estimators. \emph{Journal of Business and Economic
#' Statistics}, 14, 262-280. \doi{10.1080/07350015.1996.10524656}
#' @examples
#' set.seed(1)
#' d <- rmnl(1500, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
#' m <- mnl(y ~ x1 + x2, data = d)
#' fp_tests(m)
#' fp_tests(m, tests = "cl", vcov = "joint")
#' fp_tests(m, tests = "gmm", gmm = "two-step")
#' @seealso [hausman_mcfadden()], [small_hsiao()], [iia_tests()]
#' @family IIA tests
#' @export
fp_tests <- function(object, pairs = c("all", "base"), tests = c("cl", "gmm"), gmm = c("cue", "two-step", "iterated", "projected"),
                     vcov = c("difference", "joint"), maxit = 200L, base = NULL) {
  .pc_check_mnl(object, "The Fok-Paap tests")
  .pc_no_firth(object, "The Fok-Paap tests")
  .pc_separation_warning(object, "The Fok-Paap tests", why = paste0("along which there are no estimates. ", if ("cl" %in% match.arg(tests, c("cl", "gmm"), several.ok = TRUE)) "Q1 leaves the diverging directions out of its comparison of the two estimators, with its degrees of freedom reduced. " else "", if ("gmm" %in% match.arg(tests, c("cl", "gmm"), several.ok = TRUE)) "Q2 is not computed (NA): its moment conditions have no finite solution along them. " else "", "Drop or merge the separating terms to test IIA on every coefficient"))
  pairs <- match.arg(pairs); gmm <- match.arg(gmm); vcov <- match.arg(vcov)
  tests <- match.arg(tests, several.ok = TRUE)
  .pc_check_whole(maxit, "maxit")
  D <- object$design
  ## the cluster only where the fit's covariance uses it (as term_test() does)
  if (!isTRUE(object$se %in% c("cluster", "bootstrap"))) D$cluster <- NULL
  n <- D$n; K <- D$K
  fn <- .pc_fns(D)
  theta_ml <- object$theta
  sp <- .pc_diverging_span(theta_ml, D, object$scale)
  if (!isTRUE(object$converged)) warning("The fit did not converge: the Fok-Paap tests compare other estimators with it, and their statistics depend on where the optimizer stopped.", call. = FALSE)
  V_ml <- .pc_strip_vcov(.pc_vcov(theta_ml, fn, "analytic", NULL, object$scale, D$w))
  ## the base of the base pairs: the most chosen alternative (weighted count,
  ## the first in level order on a tie; Fok and Paap 2025, Appendix A.1), of
  ## those available in every case where some are not (a pair's cases have
  ## both alternatives available), or the one named
  pbase <- if (is.null(base)) {
    cnt <- vapply(seq_len(D$J), function(j) sum(D$w[D$y == j]), numeric(1))
    always <- colSums(D$avail == 0L) == 0L
    if (any(always) && !all(always)) cnt[!always] <- -Inf
    which.max(cnt)
  } else {
    if (length(base) != 1L) stop("'base' must name one alternative.", call. = FALSE)
    if (is.numeric(base) && !isTRUE(base == round(base))) stop("'base' must be a label or a whole-number position, one of 1 to ", D$J, ".", call. = FALSE)
    b <- if (is.numeric(base)) as.integer(base) else match(as.character(base), D$levels)
    if (is.na(b) || b < 1L || b > D$J) stop("'base' must be one of: ", paste(D$levels, collapse = ", "), " (or a position, 1 to ", D$J, ").", call. = FALSE)
    b
  }
  if (!is.null(base) && pairs == "all") warning("'base' applies to pairs = \"base\" only; it is ignored with all pairs.", call. = FALSE)
  P <- .pc_pairs(D, pairs, pbase)
  thin <- which(vapply(P, function(pr) length(pr$cases), integer(1)) < 2L)
  if (length(thin)) stop("The pair ", D$levels[P[[thin[1L]]]$j], " / ", D$levels[P[[thin[1L]]]$m], " has fewer than two cases with both alternatives available and one of them chosen, ",
                         "so the pairwise tests are not computable", if (pairs == "base") "; name another base with 'base ='" else "", ".", call. = FALSE)
  G_cl <- if (is.null(D$cluster)) NULL else length(unique(D$cluster))
  rows <- list(); details <- list(pairs = pairs, base = if (pairs == "base") D$levels[pbase] else NULL)
  pairs_lab <- if (pairs == "base") paste0("base pairs against ", D$levels[pbase]) else "all pairs"
  ## Both tests compare estimators at the fit, and neither is computed when the
  ## fit's information matrix is ill-conditioned on the directions compared
  ## (reciprocal condition number of its normalized form below 1e-9, the rule
  ## of the fit's `ill_conditioned` flag): the estimate is then determined to
  ## few digits along some direction, the composite-likelihood and GMM
  ## estimates inherit that, and the statistics depend on where the search
  ## stopped (on the stress batteries they changed by orders of magnitude with
  ## the units of the covariates; DESIGN.md Phase 4g)
  Hml <- fn$hess(theta_ml)
  if (!is.null(sp) && ncol(sp$N) < K) { Bc <- qr.Q(qr(sp$N * object$scale), complete = TRUE)[, (ncol(sp$N) + 1L):K, drop = FALSE] / object$scale; Hml <- crossprod(Bc, Hml %*% Bc) }
  rc_info <- if (!is.null(sp) && ncol(sp$N) >= K) NA_real_ else tryCatch(rcond(Hml / tcrossprod(.pc_unit_diag(Hml))), error = function(e) { .pc_pass_limit(e); 0 })
  details$info_rcond <- rc_info
  if (is.finite(rc_info) && rc_info < 1e-9) {
    warning("The Fok-Paap tests are not computed (NA): the fit's information matrix is ill-conditioned (reciprocal condition number ", format(rc_info, digits = 2),
            if (!is.null(sp)) " on the directions that do not diverge" else "", "), so the estimates the tests compare are not determined well enough.", call. = FALSE)
    lab <- c(cl = paste0("Fok-Paap CL Hausman (Q1, ", vcov, ")"), gmm = paste0("Fok-Paap GMM overidentification (Q2, ", gmm, ")"))
    out <- data.frame(test = unname(lab[intersect(c("cl", "gmm"), tests)]), statistic = NA_real_, df = 0L, p.value = NA_real_, psd = NA, pairs = pairs, stringsAsFactors = FALSE)
    attr(out, "method") <- paste0("Fok-Paap (2025) misspecification tests, ", pairs_lab); attr(out, "details") <- details
    class(out) <- c("iia_test", "data.frame")
    return(out)
  }
  if ("cl" %in% tests) {
    if (is.null(sp)) {
      cl <- .pc_cl_fit(P, theta_ml, n, K)
      Jm <- crossprod(cl$scores * sqrt(D$w))
      ## the difference form is Fok and Paap's (2025, eqs. 8-10): the Godambe
      ## sandwich with the sensitivity of their eq. 9 (DESIGN.md Phase 5,
      ## item 3); the joint form needs the influence function of the CL
      ## estimator, and so the analytic sensitivity
      Hinv <- .pc_inverse(if (vcov == "difference") cl$H_opg else cl$H)$inv
      V_cl <- Hinv %*% Jm %*% Hinv
      Vd <- if (vcov == "difference") V_cl - V_ml else {
        ## the covariance of theta_ML - theta_CL from the stacked influence
        ## functions of the two estimators: positive semi-definite by construction
        Psi <- fn$scores(theta_ml) %*% V_ml - cl$scores %*% Hinv
        crossprod(if (!is.null(D$cluster)) as.matrix(rowsum(Psi * D$w, D$cluster)) else Psi * sqrt(D$w))
      }
      qf <- if (vcov == "joint" && .pc_few_clusters(K, G_cl)) list(stat = NA_real_, psd = NA, ginv = FALSE, df = 0L, degenerate = FALSE, few = K)
            else .pc_quad_form(theta_ml - cl$theta, Vd, ref = V_ml)
    } else {
      ## a fit with diverging directions (separation): along them neither
      ## estimator has an estimate, so Q1 compares the two on the other
      ## directions. With B an orthonormal basis of those, the composite-
      ## likelihood estimator moves in the span of B from the ML fit, both
      ## covariances are the inverses of the two information matrices in B's
      ## coordinates, and the contrast is B'(theta_ML - theta_CL). Left in, the
      ## comparison depends on how each inversion treats a direction without
      ## information: on bootstrap samples of pa2006 the statistic was 18 with
      ## that direction kept in both covariances or dropped from both, and
      ## above 1,000 with it dropped from one (DESIGN.md, the tests of IIA)
      N <- sp$N; r <- ncol(N)
      details$q1_left_out <- sp$terms; details$q1_left_out_rank <- r
      if (r >= K) {
        ## every direction diverges: nothing to compare
        cl <- list(theta = theta_ml, converged = TRUE); V_cl <- matrix(NA_real_, K, K)
        qf <- list(stat = NA_real_, psd = NA, ginv = TRUE, df = 0L, degenerate = TRUE)
      } else {
        ## the other directions: the complement of the diverging ones in the
        ## standardized coordinates theta * scale, where orthogonality does not
        ## depend on the covariates' units (Bs orthonormal there; B = Bs / scale
        ## maps its coordinates to theta)
        Bs <- qr.Q(qr(N * object$scale), complete = TRUE)[, (r + 1L):K, drop = FALSE]
        B <- Bs / object$scale
        cl <- .pc_cl_fit(P, theta_ml, n, K, B = B)
        V_b <- .pc_inverse(crossprod(B, fn$hess(theta_ml) %*% B))$inv
        Hinv_b <- .pc_inverse(crossprod(B, (if (vcov == "difference") cl$H_opg else cl$H) %*% B))$inv
        S_cl <- cl$scores %*% B
        Vcl_b <- Hinv_b %*% crossprod(S_cl * sqrt(D$w)) %*% Hinv_b
        Vd <- if (vcov == "difference") Vcl_b - V_b else {
          Psi <- (fn$scores(theta_ml) %*% B) %*% V_b - S_cl %*% Hinv_b
          crossprod(if (!is.null(D$cluster)) as.matrix(rowsum(Psi * D$w, D$cluster)) else Psi * sqrt(D$w))
        }
        qf <- if (vcov == "joint" && .pc_few_clusters(K - r, G_cl)) list(stat = NA_real_, psd = NA, ginv = FALSE, df = 0L, degenerate = FALSE, few = K - r)
              else .pc_quad_form(as.vector(crossprod(Bs, (theta_ml - cl$theta) * object$scale)), Vd, ref = V_b)
        V_cl <- B %*% Vcl_b %*% t(B)                               # singular: no variance along the directions left out
      }
    }
    if (isTRUE(cl$failed)) {
      qf <- list(stat = NA_real_, psd = NA, ginv = TRUE, df = 0L, degenerate = FALSE)
      warning("The composite-likelihood estimator does not exist at this fit (its sensitivity matrix is singular: the pairwise likelihoods do not identify every ",
              "coefficient, as when more coefficients diverge than the fit's separation check names); Q1 is not computed (NA).", call. = FALSE)
    } else {
      if (!is.null(qf$few)) .pc_few_clusters_warning("Q1 (joint)", qf$few, G_cl)
      if (isTRUE(qf$degenerate)) .pc_degenerate_warning("The composite-likelihood Hausman test (Q1)")
      if (!cl$converged) warning("The composite-likelihood estimator did not converge in 100 Newton steps; Q1 is unreliable.", call. = FALSE)
    }
    rows[[length(rows) + 1L]] <- data.frame(test = paste0("Fok-Paap CL Hausman (Q1, ", vcov, ")"), statistic = qf$stat, df = qf$df,
                                            p.value = stats::pchisq(max(qf$stat, 0), qf$df, lower.tail = FALSE), psd = qf$psd, pairs = pairs, stringsAsFactors = FALSE)
    details$theta_cl <- stats::setNames(cl$theta, D$par_names); details$vcov_cl <- V_cl; details$cl_converged <- cl$converged
  }
  do_gmm <- "gmm" %in% tests
  if (do_gmm && !is.null(sp)) {
    ## a fit with diverging directions: the pairwise moment conditions have no
    ## finite solution along them either, and the moments at the point where
    ## the search stopped depend on that point (and through it on the units of
    ## the covariates), so Q2 is not computed
    msg <- paste0("Q2 is not computed (NA): the fit has diverging coefficients (", paste(utils::head(sp$terms, 6L), collapse = ", "), if (length(sp$terms) > 6L) ", ..." else "",
                  "), and the moment conditions have no finite solution along them.")
    if (identical(tests, "gmm")) warning(msg, call. = FALSE)             # with Q1 asked for too, the separation warning above says it
    rows[[length(rows) + 1L]] <- data.frame(test = paste0("Fok-Paap GMM overidentification (Q2, ", gmm, ")"), statistic = NA_real_, df = 0L,
                                            p.value = NA_real_, psd = NA, pairs = pairs, stringsAsFactors = FALSE)
    do_gmm <- FALSE
  }
  if (do_gmm) {
    nz <- D$p + D$q
    M <- length(P) * nz
    df2 <- M - K
    if (df2 < 1L) {
      msg <- paste0("No overidentifying restrictions with ", pairs, " pairs (", M, " moments for ", K, " parameters); the GMM test needs pairs = \"all\"",
                    if (pairs == "all") " and alternative-specific covariates or J > 3" else "", ".")
      if (identical(tests, "gmm")) stop(msg, call. = FALSE)
      warning(msg, " Only the CL Hausman test is reported.", call. = FALSE)
      do_gmm <- FALSE
    }
  }
  if (do_gmm) {
    ## the moment covariance case by case at the MLE: its rank is the number of
    ## linearly independent moments, which clustering must not shrink unseen
    ## (DESIGN.md Phase 5, item 7)
    mom0 <- .pc_gmm_moments(P, theta_ml, n, K, nz, D$w)
    rank0 <- .pc_inverse(mom0$Omega, gtol = sqrt(.Machine$double.eps))$rank
    ## with a cluster, Q2 = 1'P1 <= G (P the projection, over the clusters,
    ## onto the moments' cluster sums), and it is G whenever the cluster sums
    ## span the moments with G of them: not computed where G <= rank0, or
    ## where the cluster sums span fewer dimensions than the moments (some
    ## moments vary in few clusters), where the cluster covariance is singular
    rank_cl <- if (is.null(G_cl)) rank0 else .pc_inverse(.pc_gmm_moments(P, theta_ml, n, K, nz, D$w, D$cluster)$Omega, gtol = sqrt(.Machine$double.eps))$rank
    few2 <- !is.null(G_cl) && (rank0 >= G_cl || rank_cl < rank0)
  }
  if (do_gmm && few2) {
    if (rank0 >= G_cl)
      warning("Q2 is not computed (NA): its moment covariance is that of the sums over ", G_cl, " clusters, and Q2 cannot exceed the number of clusters; with ", rank0,
              " linearly independent moments and ", G_cl, " clusters it equals ", G_cl, " whatever the data. It needs more than ", rank0, " clusters.", call. = FALSE)
    else
      warning("Q2 is not computed (NA): its moment covariance is that of the sums over ", G_cl, " clusters, and those span only ", rank_cl, " of the ", rank0,
              " dimensions of the moments (some moments vary in few clusters), so the covariance is singular.", call. = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(test = paste0("Fok-Paap GMM overidentification (Q2, ", gmm, ")"), statistic = NA_real_, df = 0L,
                                            p.value = NA_real_, psd = NA, pairs = pairs, stringsAsFactors = FALSE)
    details$moment_rank <- rank0; details$n_moments <- M
    do_gmm <- FALSE
  }
  if (do_gmm) {
    ## with a cluster the weight matrices are those of the cluster sums
    mom <- if (is.null(D$cluster)) mom0 else .pc_gmm_moments(P, theta_ml, n, K, nz, D$w, D$cluster)
    nw <- mom$nw
    Omega <- mom$Omega
    nrc <- function(Om) tryCatch(rcond(Om / tcrossprod(.pc_unit_diag(Om))), error = function(e) { .pc_pass_limit(e); NA_real_ }); rc <- nrc(Omega)
    om_rank <- M; Winv <- function(Om) { iv <- .pc_inverse(Om, gtol = sqrt(.Machine$double.eps)); om_rank <<- iv$rank; iv$inv }
    gn_ginv <- FALSE; gn_failed <- FALSE; gn_short <- FALSE
    if (gmm == "projected") {
      W <- Winv(Omega); gbar <- mom$gbar; Dm <- mom$D
      Pm <- W - W %*% Dm %*% .pc_inverse(crossprod(Dm, W %*% Dm))$inv %*% t(Dm) %*% W
      stat <- nw * as.numeric(t(gbar) %*% Pm %*% gbar)
      theta_g <- theta_ml; iters <- 0L; conv <- TRUE
    } else if (gmm == "cue") {
      ## the continuously updated estimator (DESIGN.md Phase 5, item 2): two
      ## starts, the MLE and the two-step estimate, the lower minimum kept. The
      ## moments are reduced to the column space of their case-by-case
      ## covariance at the MLE (normalized), fixed for the search
      dsc <- .pc_unit_diag(mom0$Omega)
      E <- if (rank0 < M) { es <- eigen(mom0$Omega / tcrossprod(dsc), symmetric = TRUE); es$vectors[, seq_len(rank0), drop = FALSE] } else diag(M)
      ts <- .pc_gmm_fixed_w(P, theta_ml, Winv(Omega), n, K, nz, D$w)
      runs <- list(.pc_gmm_cue(P, theta_ml, n, K, nz, D$w, D$cluster, E, dsc))
      if (all(is.finite(ts$theta)) && max(abs(ts$theta - theta_ml)) > 0) runs[[2L]] <- .pc_gmm_cue(P, ts$theta, n, K, nz, D$w, D$cluster, E, dsc)
      Qs <- vapply(runs, function(r) r$Q, numeric(1)); cv <- vapply(runs, function(r) isTRUE(r$converged), logical(1))
      start_lab <- c("the MLE", "the two-step estimate")
      pick <- if (any(cv)) which(cv)[which.min(Qs[cv])] else which.min(Qs)
      ru <- runs[[pick]]
      theta_g <- ru$theta; conv <- ru$converged; iters <- ru$steps
      ## a statistic only at a minimum: where neither run reaches one, the
      ## objective can keep falling toward extreme estimates, at which the
      ## moments of most cases vanish (base pairs against an alternative almost
      ## never chosen, DESIGN.md Phase 5), and the lowest point reached says
      ## nothing
      stat <- if (conv && is.finite(ru$Q)) ru$Q else NA_real_
      rc <- if (!is.null(ru$Omega)) nrc(ru$Omega) else NA_real_
      details$cue_minima <- stats::setNames(Qs, c("from_ml", "from_two_step")[seq_along(Qs)])
      details$cue_converged <- stats::setNames(cv, names(details$cue_minima))
      if (length(Qs) == 2L && all(cv) && abs(Qs[1L] - Qs[2L]) > 1e-6)
        warning("The continuously updated GMM objective has two local minima near the estimates (Q2 = ", format(Qs[1L], digits = 6), " from the MLE and ",
                format(Qs[2L], digits = 6), " from the two-step estimate); the lower is used.", call. = FALSE)
      lower <- which(!cv & is.finite(Qs) & Qs < ru$Q - 1e-6 * max(1, abs(ru$Q)))
      if (!any(cv)) warning("The continuously updated GMM estimator did not reach a minimum from either start (the search can run toward extreme estimates, as with base pairs against an alternative almost never chosen, or toward estimates where the moment covariance is nearly singular); Q2 is not computed (NA).", call. = FALSE)
      else if (length(lower)) warning("The continuously updated GMM search from ", start_lab[lower[1L]], " did not converge and reached a lower value (", format(Qs[lower[1L]], digits = 6),
                                      ") than the minimum used (", format(ru$Q, digits = 6), "), without reaching a minimum: the objective may have a lower minimum, or none, so Q2 may be too large.", call. = FALSE)
    } else {
      theta_g <- theta_ml; conv <- FALSE; step_old <- NA_real_
      n_updates <- if (gmm == "two-step") 1L else maxit
      ## the norm of a step in standard errors of the MLE (whitened by the
      ## Cholesky factor of its covariance; by the standard errors alone
      ## where that covariance is not positive definite)
      Rv <- if (is.matrix(V_ml) && all(is.finite(V_ml))) tryCatch(chol((V_ml + t(V_ml)) / 2), error = function(e) { .pc_pass_limit(e); NULL }) else NULL
      sev <- if (is.matrix(V_ml)) sqrt(pmax(diag(V_ml), 0)) else rep(1, K); sev[!is.finite(sev) | sev <= 0] <- 1
      wnorm <- function(d) if (!is.null(Rv)) sqrt(sum(backsolve(Rv, d, transpose = TRUE)^2)) else sqrt(sum((d / sev)^2))
      for (iters in seq_len(n_updates)) {
        mom_g <- .pc_gmm_moments(P, theta_g, n, K, nz, D$w, D$cluster)
        W <- Winv(mom_g$Omega)
        ## the minimum for this weight matrix (DESIGN.md Phase 5, item 1); the
        ## step's matrix is inverted by the rule of .pc_inverse() (normalized,
        ## so that the covariates' units do not decide), and where it is
        ## singular the step is taken on the generalized inverse and the
        ## result says so
        fw <- .pc_gmm_fixed_w(P, theta_g, W, n, K, nz, D$w)
        if (fw$ginv) gn_ginv <- TRUE
        if (fw$failed) gn_failed <- TRUE
        th <- fw$theta
        if (gmm == "two-step") { theta_g <- th; conv <- TRUE; break }
        ## settled when the distance left to the fixed point is below 1e-6
        ## standard errors: the updates contract linearly at rate rho, so the
        ## distance left is about step * rho / (1 - rho). A rule on the step
        ## alone stopped 1e-4 short at rho = 0.93. Steps are measured in the
        ## metric of the MLE's covariance, sqrt(d' V^-1 d), so that the
        ## covariates' units, centering and reference levels do not decide
        ## where the iteration stops. A step at round-off level ends it too,
        ## which can cycle there between successive weight matrices
        step <- wnorm(th - theta_g); tol <- 1e-6
        rho <- if (is.finite(step_old) && step_old > 0) step / step_old else NA_real_
        left <- if (is.finite(rho) && rho < 1) step * rho / (1 - rho) else Inf
        if (left < tol || max(abs(th - theta_g)) < 1e-12 * max(1, max(abs(th)))) { theta_g <- th; conv <- TRUE; break }
        theta_g <- th; step_old <- step
      }
      gn_short <- !fw$converged && !fw$failed
      if (gn_failed) warning("A Newton step of the GMM estimator could not be computed; Q2 is evaluated at the last iterate and is unreliable.", call. = FALSE)
      else if (gn_ginv) warning("The GMM estimator's step matrix was singular and a generalized inverse was used; some parameters are not identified by the pairwise moments, and Q2 is unreliable.", call. = FALSE)
      if (gn_short) warning("The GMM estimator did not reach the minimum of its objective for the weight matrix within 100 Newton steps; Q2 is evaluated at the last point and can be too large.", call. = FALSE)
      if (!conv) warning("The iterated GMM estimator did not settle within ", maxit, " weight-matrix updates; the last iterate is used. ",
                         "The default, gmm = \"cue\", has no weight-matrix updates to settle.", call. = FALSE)
      mom_g <- .pc_gmm_moments(P, theta_g, n, K, nz, D$w, D$cluster)
      W <- Winv(mom_g$Omega); gbar <- mom_g$gbar
      stat <- nw * as.numeric(t(gbar) %*% W %*% gbar)
      rc <- nrc(mom_g$Omega)
    }
    ## a singular moment covariance (linearly dependent moments: few or
    ## discrete covariates): the generalized inverse leaves the dependent
    ## directions out of the statistic, and they leave the degrees of freedom.
    ## The rank is that at the MLE for every estimator, so that the degrees of
    ## freedom do not depend on where a search went (an estimate running off
    ## can lose rank); a lower rank at the estimate is warned about
    if (gmm %in% c("two-step", "iterated") && om_rank < rank0)
      warning("The moment covariance at the GMM estimate has rank ", om_rank, ", below its rank ", rank0, " at the MLE: the estimate may have run off, and Q2 is unreliable.", call. = FALSE)
    om_rank <- rank0
    df2 <- om_rank - K
    if (df2 < 1L) { stat <- NA_real_; df2 <- 0L }
    rows[[length(rows) + 1L]] <- data.frame(test = paste0("Fok-Paap GMM overidentification (Q2, ", gmm, ")"), statistic = stat, df = df2,
                                            p.value = stats::pchisq(max(stat, 0), df2, lower.tail = FALSE), psd = NA, pairs = pairs, stringsAsFactors = FALSE)   # no covariance difference (as in iia_tests())
    details$theta_gmm <- stats::setNames(theta_g, D$par_names); details$gmm_iterations <- iters
    details$gmm_converged <- conv && !gn_failed && !gn_short
    details$moment_rcond <- rc; details$n_moments <- M
    details$moment_rank <- om_rank
    if (om_rank < M) warning("The moment covariance matrix is singular (rank ", om_rank, " of ", M, " moments): some pairwise moments are linear combinations of the others, ",
                             if (om_rank - K < 1L) "and no overidentifying restriction is left; Q2 is not computed (NA)."
                             else paste0("so Q2 has ", om_rank - K, " degrees of freedom (the rank minus the ", K, " parameters)."), call. = FALSE)
    else if (is.finite(rc) && rc < 1e-9) warning("The moment covariance matrix is nearly singular (reciprocal condition number ", format(rc, digits = 2),
                                                 "): the pairwise overidentifying restrictions carry little information, and the chi-square reference of Q2 can be far off.", call. = FALSE)
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  attr(out, "method") <- paste0("Fok-Paap (2025) misspecification tests, ", pairs_lab)
  notes <- character(0)
  if ("cl" %in% tests && vcov == "difference" && !is.null(D$cluster))
    notes <- c(notes, "Q1 with vcov = \"difference\" (Fok and Paap's covariance) takes the cases as independent; with the fit's cluster, vcov = \"joint\" is cluster-robust.")
  q2row <- grepl("Q2", out$test)
  if (!is.null(G_cl) && any(q2row) && is.finite(out$statistic[q2row]) && out$df[q2row] > 0) {
    pmin2 <- stats::pchisq(G_cl, out$df[q2row], lower.tail = FALSE)
    details$q2_min_p <- pmin2
    if (pmin2 > 0.001) notes <- c(notes, paste0("Q2 on a clustered fit cannot exceed the number of clusters (", G_cl, "); with ", out$df[q2row],
                                               " degrees of freedom its p-value cannot fall below ", format(signif(pmin2, 2)), "."))
  }
  attr(out, "note") <- if (length(notes)) paste(notes, collapse = " ") else NULL
  attr(out, "details") <- details
  if (!is.null(details$q1_left_out)) attr(out, "q1_left_out") <- list(terms = details$q1_left_out, rank = details$q1_left_out_rank)
  class(out) <- c("iia_test", "data.frame")
  out
}

#' The battery of IIA tests
#'
#' Runs [hausman_mcfadden()] (its difference and joint forms), [small_hsiao()], and
#' [fp_tests()] (Q1 in both its forms) on one fitted [mnl()] model and
#' collects the results in one table. See the individual tests for
#' definitions and caveats; in particular,
#' with case-specific covariates only, every test draws its power from the
#' covariates' nonlinear information, and the tests are not powerful against
#' every departure from IIA.
#'
#' @param object A fitted [mnl()] model with at least three alternatives.
#'   A fit with diverging coefficients (separation) draws a warning. The
#'   Hausman-McFadden and Fok-Paap \eqn{Q_1} rows leave the diverging
#'   directions out of their comparisons, with their degrees of freedom
#'   reduced, and the printed table says so (see [hausman_mcfadden()] and
#'   [fp_tests()]); \eqn{Q_2} is not computed, and the Small-Hsiao rows
#'   compare estimates that do not exist and can reject spuriously.
#' @param drop Alternatives for the Hausman-McFadden and Small-Hsiao tests;
#'   default all.
#' @param splits Number of Small-Hsiao half-splits (default 10; the battery
#'   reports the median statistic over splits with the chi-square p-value of
#'   that median, a descriptive figure).
#' @param seed Optional seed for the Small-Hsiao splits.
#' @param pairs Pairs for the Fok-Paap tests (`"all"` or `"base"`).
#' @param base For `pairs = "base"`, the base of the pairs (see [fp_tests()]);
#'   default the most chosen alternative.
#' @return A data frame of class `"iia_battery"` with `test`, `alternative`
#'   (dropped; blank for the pairwise tests), `statistic`, `df`, `p.value`,
#'   `psd` (whether the Hausman-McFadden covariance difference is positive
#'   semidefinite; `NA` where it does not apply), and `share_separated` (for
#'   the Small-Hsiao rows, the share of half-sample splits with a separated
#'   fit; `NA` otherwise). Its `"note"` attribute, printed with it, gives the
#'   psd caveat, which rows a clustered fit makes cluster-robust, and the bound
#'   on Q2. The Fok-Paap rows are Q1 in both its forms, Fok and Paap's
#'   covariance difference (the default of [fp_tests()]) and the joint form,
#'   positive semi-definite by construction, and Q2 by the continuously
#'   updated estimator; run [fp_tests()] for the other GMM estimators.
#'   Vijverberg's fitted form of the Hausman-McFadden test is not in the
#'   battery: with case-specific covariates only it can be far from its
#'   chi-square reference (see [hausman_mcfadden()]).
#' @examples
#' set.seed(1)
#' d <- rmnl(1500, beta = cbind(b = c(0.5, -1, 0.8), c = c(-0.3, 0.6, -0.5), d = c(0.1, 0.3, 0.9)))
#' iia_tests(mnl(y ~ x1 + x2, data = d), seed = 1)
#' @seealso [hausman_mcfadden()], [small_hsiao()], [fp_tests()]
#' @family IIA tests
#' @export
iia_tests <- function(object, drop = NULL, splits = 10L, seed = NULL, pairs = c("all", "base"), base = NULL) {
  .pc_check_mnl(object, "The IIA battery")
  .pc_no_firth(object, "The IIA battery")
  pairs <- match.arg(pairs)
  .pc_separation_warning(object, "The IIA battery", why = paste0("along which there are no estimates. The Hausman-McFadden and Q1 rows leave the diverging directions out of their comparisons, ",
                                                               "with their degrees of freedom reduced, and Q2 is not computed; the Small-Hsiao rows can reject spuriously. Drop or merge the separating terms to test IIA on every coefficient"))
  ## the component tests' own separation warnings would repeat the battery's
  once <- function(expr) withCallingHandlers(expr, warning = function(w) if (grepl("the fit has diverging coefficients", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  hm <- once(hausman_mcfadden(object, drop = drop, vcov = "difference"))
  ## Vijverberg's fitted form is not in the battery: with case-specific
  ## covariates only it can be far from its chi-square reference (the
  ## author's decision, DESIGN.md Phase 5, item 6). The joint form leaves out
  ## the same directions as the difference form, whose warning said so
  hj <- withCallingHandlers(once(hausman_mcfadden(object, drop = drop, vcov = "joint")),
                            warning = function(w) if (grepl("the restricted fit has diverging coefficients", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  sh <- once(small_hsiao(object, drop = drop, splits = splits, seed = seed))
  fp <- once(fp_tests(object, pairs = pairs, base = base))
  ## Q1 in its joint form too, beside Fok and Paap's covariance difference
  ## (the author's decision, DESIGN.md Phase 5, item 5); base is passed only
  ## for base pairs, so that its warning is not repeated
  fpj <- once(fp_tests(object, pairs = pairs, base = if (pairs == "base") base else NULL, tests = "cl", vcov = "joint"))
  fpr <- rbind(as.data.frame(fp)[grepl("Q1", fp$test), ], as.data.frame(fpj), as.data.frame(fp)[!grepl("Q1", fp$test), ])
  ## the median row's p-value is the chi-square p-value of the median statistic,
  ## so that the row is consistent (descriptive: the median of split statistics
  ## is not chi-square; boot_pvalue() calibrates it)
  ## psd applies to the covariance-difference rows only (NA elsewhere);
  ## share_separated to the Small-Hsiao rows only
  sh_rows <- if (splits > 1L) { s <- attr(sh, "summary"); data.frame(test = "Small-Hsiao (median over splits)", alternative = s$alternative, statistic = s$median_statistic, df = s$df,
                                                                      p.value = stats::pchisq(s$median_statistic, s$df, lower.tail = FALSE), psd = NA, share_separated = s$share_separated) }
            else data.frame(test = "Small-Hsiao", alternative = sh$alternative, statistic = sh$statistic, df = sh$df, p.value = sh$p.value, psd = NA, share_separated = as.numeric(sh$separated))
  q1 <- grepl("Q1", fpr$test)
  out <- rbind(data.frame(test = "Hausman-McFadden (difference)", alternative = hm$alternative, statistic = hm$statistic, df = hm$df, p.value = hm$p.value, psd = hm$psd, share_separated = NA_real_),
               data.frame(test = "Hausman-McFadden (joint)", alternative = hj$alternative, statistic = hj$statistic, df = hj$df, p.value = hj$p.value, psd = hj$psd, share_separated = NA_real_),
               sh_rows,
               data.frame(test = fpr$test, alternative = "", statistic = fpr$statistic, df = fpr$df, p.value = fpr$p.value, psd = ifelse(q1, fpr$psd, NA), share_separated = NA_real_))
  rownames(out) <- NULL
  bp <- attr(fp, "details")$base
  attr(out, "method") <- paste0("Tests of IIA / misspecification of the multinomial logit", if (!is.null(bp)) paste0(" (Fok-Paap tests on base pairs against ", bp, ")") else "")
  ## one note for the battery, from what the components' notes say: the psd
  ## caveat of the difference rows, which rows a clustered fit makes
  ## cluster-robust, and the bound on Q2
  nts <- character(0)
  if (any(!out$psd, na.rm = TRUE))
    nts <- c(nts, "psd = FALSE: the covariance difference is not positive semi-definite. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap), though violations of IIA can also give negative values; a positive one is unreliable (the difference forms over-reject).")
  if (isTRUE(object$se %in% c("cluster", "bootstrap")) && !is.null(object$design$cluster))
    nts <- c(nts, "On this clustered fit the joint Hausman-McFadden rows, Q1 (joint) and Q2 are cluster-robust; the difference Hausman-McFadden rows, Small-Hsiao and Q1 (difference) take the cases as independent.")
  qp <- attr(fp, "details")$q2_min_p
  if (!is.null(qp) && qp > 0.001) nts <- c(nts, paste0("Q2 on a clustered fit cannot exceed the number of clusters; its p-value cannot fall below ", format(signif(qp, 2)), "."))
  attr(out, "note") <- if (length(nts)) paste(nts, collapse = " ") else NULL
  attr(out, "q1_left_out") <- attr(fp, "q1_left_out")
  attr(out, "hm_left_out") <- attr(hm, "hm_left_out")
  class(out) <- c("iia_battery", "iia_test", "data.frame")
  out
}

#' @export
print.iia_test <- function(x, digits = 3, ...) {
  cat(attr(x, "method"), "\n")
  y <- as.data.frame(x)
  if ("statistic" %in% names(y)) y$statistic <- round(y$statistic, digits)
  if ("p.value" %in% names(y)) y$p.value <- format.pval(y$p.value, digits = digits)
  if ("p.boot" %in% names(y)) y$p.boot <- round(y$p.boot, 4)
  if ("share" %in% names(y)) y$share <- round(y$share, digits)
  print.data.frame(y, row.names = FALSE)
  if (!is.null(attr(x, "note"))) cat("Note:", attr(x, "note"), "\n")
  lo <- attr(x, "q1_left_out")
  if (!is.null(lo)) cat("Q1 leaves ", lo$rank, if (lo$rank == 1L) " diverging direction" else " diverging directions", " out of its comparison (through ",
                        paste(utils::head(lo$terms, 6L), collapse = ", "), if (length(lo$terms) > 6L) ", ..." else "",
                        "), with its degrees of freedom reduced; Q2 is not computed on such a fit.\n", sep = "")
  hl <- attr(x, "hm_left_out")
  for (a in names(hl)) cat("Hausman-McFadden, dropping ", a, ": ", hl[[a]]$rank, if (hl[[a]]$rank == 1L) " diverging direction" else " diverging directions",
                          " left out of the comparison (through ", paste(utils::head(hl[[a]]$terms, 6L), collapse = ", "), if (length(hl[[a]]$terms) > 6L) ", ..." else "",
                          "), with its degrees of freedom reduced.\n", sep = "")
  if (!is.null(attr(x, "summary"))) { cat("\nAcross splits:\n"); s <- attr(x, "summary"); s$median_statistic <- round(s$median_statistic, digits); s$median_p <- round(s$median_p, digits); print.data.frame(s, row.names = FALSE) }
  if (!grepl("psd = FALSE", paste(attr(x, "note"), collapse = " "), fixed = TRUE) && !is.null(x$psd) && any(!x$psd, na.rm = TRUE))
    cat("psd = FALSE: the covariance difference was not positive semi-definite for that row. A negative statistic gets p-value 1 (the convention of Hausman and McFadden and of Fok and Paap); a positive one from a variance-difference form is unreliable (see the test's help).\n")
  if (!is.null(x$separated) && any(x$separated & !is.na(x$statistic), na.rm = TRUE))
    cat("separated = TRUE: a fit behind that row has diverging coefficients (the full fit's, which the halves share, or the restricted fit's); its statistic may reflect the separation rather than IIA.\n")
  sh_na <- if (!is.null(x$test)) anyNA(x$statistic[grepl("^Small-Hsiao", x$test)]) else !is.null(x$draws) && anyNA(x$statistic)
  if (sh_na) cat("Small-Hsiao NA: no split was found whose halves do not separate beyond the full fit (see the warning).\n")
  if (!is.null(x$share_separated) && any(x$share_separated > 0, na.rm = TRUE)) cat("share_separated > 0: some Small-Hsiao rows rest on a fit with diverging coefficients; see small_hsiao(..., splits = ) for the split-level rows.\n")
  if (!is.null(x$test) && any(x$test == "Small-Hsiao (median over splits)"))
    cat("Small-Hsiao (median over splits): descriptive, not a test at its level (under IIA the median of ten p-values is rarely below 0.05); for the test, run one split with its seed fixed in advance (small_hsiao(m, seed = ), or iia_tests(m, splits = 1, seed = )).\n")
  invisible(x)
}
