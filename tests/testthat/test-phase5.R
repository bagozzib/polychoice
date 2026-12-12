## DESIGN.md Phase 5 (0.1.1): the Fok-Paap tests as their authors computed them, the GMM estimator's
## minimum, Vijverberg's form of the Hausman-McFadden test, and tests on few clusters

## Fok and Paap's (2025) DGP 1: J = 4, intercepts, a case-specific x with alternative-specific
## coefficients, an alternative-specific w with a generic coefficient
gen_fp <- function(N, seed, clusters = NULL) {
  set.seed(seed)
  b0 <- c(stats::rnorm(3L, 0, 0.5), 0); b1 <- c(stats::rnorm(3L, 0, 0.5), 0); g <- stats::rnorm(1L, 0, 0.5)
  x <- stats::rnorm(N); w <- matrix(stats::rnorm(4L * N), N, 4L)
  u <- outer(x, b1) + rep(b0, each = N) + g * w - log(-log(matrix(stats::runif(4L * N), N, 4L)))
  y <- max.col(u, ties.method = "first")
  d <- data.frame(id = rep(seq_len(N), each = 4L), alt = factor(rep(c("a", "b", "c", "d"), N)),
                  choice = as.integer(rep(1:4, N) == rep(y, each = 4L)), w = as.vector(t(w)), x = rep(x, each = 4L))
  if (!is.null(clusters)) d$g <- rep(rep_len(seq_len(clusters), N), each = 4L)
  d
}

test_that("fp_tests() reproduces Fok and Paap (2025), Table 5, with its defaults", {
  skip_if_not_installed("mlogit")
  e <- new.env(); utils::data("ModeCanada", package = "mlogit", envir = e)
  k <- e$ModeCanada[e$ModeCanada$noalt == 4, ]
  expect_equal(length(unique(k$case)), 2779L)
  k$alt <- factor(as.character(k$alt), levels = c("train", "air", "bus", "car"))
  k <- k[order(k$case, k$alt), ]
  k$cost100 <- k$cost / 100; k$intime100 <- k$ivt / 100; k$income100 <- k$income / 100
  m <- mnl(choice ~ cost100 + intime100 | income100 + urban, data = k, id = "case", alt = "alt", ref = "train")
  ord <- c("cost100", "intime100", paste0(rep(c("air", "bus", "car"), each = 3), ":", c("income100", "urban", "(Intercept)")))
  pub <- list(ML       = c(-2.18, -1.49, 3.56, 0.29, -2.15, -5.07, -0.23, -1.79, 0.81, -0.99, 1.86),
              CL_base  = c(-1.94, -1.44, 3.47, 0.12, -2.07, -5.38, -0.08, -2.04, 0.92, -1.05, 1.88),
              CL_all   = c(-1.99, -1.55, 3.74, 0.35, -2.74, -4.93, -0.17, -1.90, 0.91, -0.95, 1.75),
              GMM_base = c(-1.30, -2.22, 3.34, 0.02, -3.70, -5.48, -0.50, -0.80, 0.97, -1.12, 1.98),
              GMM_all  = c(-2.97, -2.28, 3.86, 0.14, -2.72, -11.13, 0.79, -3.64, 1.41, -0.88, 1.51))
  fb <- fp_tests(m, pairs = "base"); fa <- fp_tests(m, pairs = "all")
  db <- attr(fb, "details"); da <- attr(fa, "details")
  expect_identical(db$base, "car")                                       # the most chosen alternative
  dev <- function(est, p) max(abs(round(est[ord], 2) - p))
  expect_lt(dev(coef(m), pub$ML), 1e-8)
  expect_lt(dev(db$theta_cl, pub$CL_base), 0.0101)                      # their rounding: within 0.01
  expect_lt(dev(da$theta_cl, pub$CL_all), 0.0101)
  expect_lt(dev(db$theta_gmm, pub$GMM_base), 1e-8)                       # CUE: every printed digit
  expect_lt(dev(da$theta_gmm, pub$GMM_all), 1e-8)
  expect_lt(abs(fb$statistic[1] - (-4.89)), 0.05)                        # Q1, eqs. 8-10
  expect_lt(abs(fa$statistic[1] - 34.07), 0.05)
  expect_equal(round(fb$statistic[2], 2), 154.70)                        # Q2, CUE
  expect_equal(round(fa$statistic[2], 2), 199.87)
  expect_equal(fb$df, c(11L, 4L)); expect_equal(fa$df, c(11L, 19L))
  expect_true(db$gmm_converged); expect_true(da$gmm_converged)
  i <- match(c("cost100", "intime100"), m$design$par_names)              # CL standard errors (eq. 8)
  expect_lt(max(abs(sqrt(diag(db$vcov_cl)[i]) - c(0.36, 0.08))), 0.0051)
  expect_lt(max(abs(sqrt(diag(da$vcov_cl)[i]) - c(0.33, 0.07))), 0.0051)
})

test_that("the CUE objective's gradient is exact, with and without clusters", {
  d <- gen_fp(300L, 501L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  D <- m$design; P <- polychoice:::.pc_pairs(D, "all"); nz <- D$p + D$q; M <- length(P) * nz
  mom <- polychoice:::.pc_gmm_moments(P, m$theta, D$n, D$K, nz, D$w)
  dsc <- polychoice:::.pc_unit_diag(mom$Omega); E <- diag(M)
  th <- m$theta + 0.1 * (seq_along(m$theta) - 4) / length(m$theta)
  for (cl in list(NULL, rep(seq_len(60L), each = 5L))) {
    f <- function(t, grad = TRUE) polychoice:::.pc_cue_objective(P, t, D$n, D$K, nz, D$w, cl, E, dsc, grad)
    o <- f(th)
    num <- vapply(seq_along(th), function(j) { h <- 1e-5; e <- replace(numeric(length(th)), j, h); (f(th + e, FALSE)$Q - f(th - e, FALSE)$Q) / (2 * h) }, numeric(1))
    expect_lt(max(abs(o$grad - num)) / max(1, abs(num)), 1e-6)
  }
})

test_that("the GMM estimators reach the minimum of their objectives", {
  d <- gen_fp(400L, 502L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  D <- m$design; P <- polychoice:::.pc_pairs(D, "all"); nz <- D$p + D$q
  mom <- polychoice:::.pc_gmm_moments(P, m$theta, D$n, D$K, nz, D$w)
  W <- solve(mom$Omega)
  fw <- polychoice:::.pc_gmm_fixed_w(P, m$theta, W, D$n, D$K, nz, D$w)
  expect_true(fw$converged); expect_lte(fw$steps, 15L)                    # Newton steps: quadratic convergence
  obj <- function(t) { g <- polychoice:::.pc_gmm_moments(P, t, D$n, D$K, nz, D$w, omega = FALSE)$gbar; mom$nw * sum(g * (W %*% g)) }
  o <- stats::optim(m$theta, obj, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
  expect_gt(o$value, fw$Q - 1e-6)                                        # an independent search finds nothing lower
  f <- fp_tests(m, tests = "gmm")
  det <- attr(f, "details")
  expect_true(det$gmm_converged)
  cue <- function(t) { mm <- polychoice:::.pc_gmm_moments(P, t, D$n, D$K, nz, D$w); mm$nw * sum(mm$gbar * solve(mm$Omega, mm$gbar)) }
  expect_equal(cue(det$theta_gmm), f$statistic, tolerance = 1e-8)
  o2 <- stats::optim(det$theta_gmm, cue, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
  expect_gt(o2$value, f$statistic - 1e-6)
  expect_named(det$cue_minima, c("from_ml", "from_two_step"))
})

test_that("hausman_mcfadden(vcov = 'fitted') is Vijverberg's H-hat", {
  d <- gen_fp(600L, 503L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", ref = "a")
  h <- hausman_mcfadden(m, vcov = "fitted")
  expect_true(all(h$psd))
  ## plain R: parameters named "<alt>:(Intercept)", "<alt>:x" for the non-base alternatives, then "w"
  n <- 600L; P <- fitted(m); alts <- c("a", "b", "c", "d")
  x <- d$x[seq(1L, nrow(d), 4L)]; W <- matrix(d$w, n, 4L, byrow = TRUE)
  zmat <- function(j, nms) sapply(nms, function(nm) if (nm == "w") W[, j] else {
    a <- sub(":.*", "", nm); if (alts[j] != a) rep(0, n) else if (grepl("Intercept", nm)) rep(1, n) else x })
  info <- function(set, nms) { Zs <- lapply(set, zmat, nms = nms); pD <- rowSums(P[, set, drop = FALSE])
    zb <- Reduce(`+`, Map(function(Z, j) Z * P[, j], Zs, set)) / pD
    Reduce(`+`, Map(function(Z, j) crossprod((Z - zb) * sqrt(P[, j])), Zs, set)) }
  th <- coef(m)
  for (dd in 1:4) {
    set <- setdiff(1:4, dd); b <- if (dd == 1L) 2L else 1L
    kr <- d[!(d$id %in% d$id[d$alt == alts[dd] & d$choice == 1]) & d$alt != alts[dd], ]; kr$alt <- droplevels(kr$alt)
    mr <- mnl(choice ~ w | x, data = kr, id = "id", alt = "alt", ref = alts[b])
    nr <- names(coef(mr))
    bf <- function(a, v) if (a == "a") 0 else th[[paste0(a, ":", v)]]   # the full estimates, base a
    thf <- vapply(nr, function(nm) if (nm == "w") th[["w"]] else { a <- sub(":.*", "", nm); v <- sub("^[^:]*:", "", nm); bf(a, v) - bf(alts[b], v) }, numeric(1))
    nf <- c(as.vector(t(outer(alts[-b], c("(Intercept)", "x"), paste, sep = ":"))), "w")
    VC <- solve(info(1:4, nf))[nr, nr]
    Om <- solve(info(set, nr)) - VC
    del <- coef(mr) - thf
    expect_equal(h$statistic[dd], sum(del * solve(Om, del)), tolerance = 1e-6)
    expect_gt(min(eigen(Om, symmetric = TRUE, only.values = TRUE)$values), 0)
  }
})

test_that("base pairs are taken against the most chosen alternative, or the one named", {
  d <- gen_fp(800L, 504L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  top <- names(which.max(table(d$alt[d$choice == 1])))
  expect_identical(attr(fp_tests(m, pairs = "base"), "details")$base, top)
  fb <- fp_tests(m, pairs = "base", base = "b")
  expect_identical(attr(fb, "details")$base, "b")
  expect_match(attr(fb, "method"), "base pairs against b", fixed = TRUE)
  expect_identical(attr(fp_tests(m, pairs = "base", base = 2L), "details")$base, "b")
  expect_error(fp_tests(m, pairs = "base", base = "z"), "'base' must be one of")
  expect_warning(fp_tests(m, base = "b"), "applies to pairs = \"base\" only")
  ## the pairs' base does not depend on the model's reference alternative
  m2 <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", ref = "c")
  expect_equal(fp_tests(m2, pairs = "base", base = "b")$statistic, fb$statistic, tolerance = 1e-6)
})

test_that("Q2 is cluster-robust, and tests on too few clusters are NA with a warning", {
  d <- gen_fp(400L, 505L)
  d$cid <- d$id
  m0 <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  m1 <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", se = "cluster", cluster = "cid")
  ## every case its own cluster: the cluster sums are the cases
  f0 <- fp_tests(m0, vcov = "joint"); f1 <- fp_tests(m1, vcov = "joint")
  expect_equal(f1$statistic, f0$statistic, tolerance = 1e-8)
  ## 5 clusters: Q1 joint (7 coefficients), Q2 (18 moments) and the joint Hausman-McFadden test (5) are NA
  d6 <- gen_fp(400L, 506L, clusters = 5L)
  m6 <- mnl(choice ~ w | x, data = d6, id = "id", alt = "alt", se = "cluster", cluster = "g")
  expect_warning(q1 <- fp_tests(m6, tests = "cl", vcov = "joint"), "cluster-robust with 5 clusters, and a statistic of 7 dimensions")
  expect_true(is.na(q1$statistic))
  expect_warning(q2 <- fp_tests(m6, tests = "gmm"), "Q2 is not computed")
  expect_true(is.na(q2$statistic))
  expect_warning(hj <- hausman_mcfadden(m6, vcov = "joint"), "joint Hausman-McFadden test, dropping a, b, c, d")
  expect_true(all(is.na(hj$statistic)))
  ## the difference forms take the cases as independent and say so
  qd <- fp_tests(m6, tests = "cl")
  expect_false(is.na(qd$statistic)); expect_match(attr(qd, "note"), "takes the cases as independent")
  ## Wald forms: x has 3 restrictions, w 1; with 3 clusters x is NA and w is computed
  d3 <- gen_fp(400L, 507L, clusters = 3L)
  m3 <- mnl(choice ~ w | x, data = d3, id = "id", alt = "alt", se = "cluster", cluster = "g")
  expect_warning(tt <- term_test(m3), "Wald statistic of x \\(3 restrictions\\) is not computed")
  expect_true(is.na(tt$statistic[tt$term == "x"])); expect_false(is.na(tt$statistic[tt$term == "w"]))
  ## enough clusters: computed
  d40 <- gen_fp(400L, 508L, clusters = 40L)
  m40 <- mnl(choice ~ w | x, data = d40, id = "id", alt = "alt", se = "cluster", cluster = "g")
  expect_false(anyNA(suppressWarnings(fp_tests(m40, vcov = "joint"))$statistic))
  expect_false(anyNA(term_test(m40)$statistic))
})

test_that("the IIA tests use the fit's cluster only where its covariance does", {
  d <- gen_fp(400L, 509L, clusters = 5L)
  m0 <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  expect_warning(mr <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", se = "robust", cluster = "g"), "'cluster' is ignored")
  expect_equal(fp_tests(mr, vcov = "joint")$statistic, fp_tests(m0, vcov = "joint")$statistic, tolerance = 1e-10)
  expect_equal(hausman_mcfadden(mr, vcov = "joint")$statistic, hausman_mcfadden(m0, vcov = "joint")$statistic, tolerance = 1e-10)
  expect_false(grepl("takes the cases as independent", paste(attr(fp_tests(mr, tests = "cl"), "note"), collapse = " ")))
})

test_that("Q2 is NA where the cluster sums do not span the moments", {
  set.seed(9)
  G <- 30L; N <- G * 100L; g <- rep(seq_len(G), each = 100L)
  x1 <- stats::rnorm(N); x2 <- stats::rnorm(N)
  V <- cbind(a = 0, b = 0.3 + 0.8 * x1 - 0.5 * x2, c = 0.5 + 0.5 * x1 + 0.6 * x2, d = 0.4 - 0.7 * x1 + 0.4 * x2)
  V[g > 2L, c("c", "d")] <- -Inf                                         # c and d chosen only in clusters 1 and 2
  P <- exp(V); P <- P / rowSums(P)
  y <- apply(P, 1L, function(p) sample(4L, 1L, prob = p))
  d <- data.frame(y = factor(c("a", "b", "c", "d")[y], levels = c("a", "b", "c", "d")), x1 = x1, x2 = x2, g = g)
  m <- mnl(y ~ x1 + x2, data = d, se = "cluster", cluster = "g")
  expect_warning(f <- fp_tests(m, tests = "gmm"), "those span only")
  expect_true(is.na(f$statistic))
})

test_that("Q2 on a clustered fit carries its bound, and the notes reach the printout", {
  d <- gen_fp(400L, 511L, clusters = 25L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", se = "cluster", cluster = "g")
  f <- suppressWarnings(fp_tests(m))
  expect_false(anyNA(f$statistic))
  expect_lte(f$statistic[2], 25 + 1e-8)                                  # Q2 = 1'P1 <= G
  pmin2 <- stats::pchisq(25, f$df[2], lower.tail = FALSE)
  expect_equal(attr(f, "details")$q2_min_p, pmin2)
  expect_match(attr(f, "note"), "cannot exceed the number of clusters \\(25\\)")
  out <- capture.output(print(f))
  expect_true(any(grepl("takes the cases as independent", out)))
  if (!f$psd[1]) expect_true(any(grepl("^psd = FALSE", out)))           # the psd caveat is printed beside the note
  b <- suppressWarnings(iia_tests(m, splits = 1L, seed = 1L))
  expect_match(attr(b, "note"), "On this clustered fit the joint Hausman-McFadden rows, Q1 \\(joint\\) and Q2 are cluster-robust")
  expect_match(attr(b, "note"), "Q2 on a clustered fit cannot exceed the number of clusters")
})

test_that("the default base of the pairs is available in every case where choice sets vary", {
  set.seed(11)
  N <- 900L; alts <- c("a", "b", "c", "d")
  b0 <- c(a = 0, b = 1.8, c = 0.2, d = 0.3); b1 <- c(a = 0, b = 0.5, c = -0.5, d = 0.4)
  x <- stats::rnorm(N)
  d <- do.call(rbind, lapply(seq_len(N), function(i) {
    av <- if (i %% 2L == 1L) c("a", "b", "c") else c("a", "c", "d")
    w <- stats::rnorm(length(av)); v <- b0[av] + b1[av] * x[i] + 0.8 * w
    ch <- sample(av, 1L, prob = exp(v) / sum(exp(v)))
    data.frame(id = i, alt = factor(av, levels = alts), choice = as.integer(av == ch), w = w, x = x[i])
  }))
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", ref = "a")
  cnt <- table(d$alt[d$choice == 1L])
  expect_identical(names(which.max(cnt)), "b")                           # the most chosen, available in half the cases
  f <- fp_tests(m, pairs = "base")
  expect_identical(attr(f, "details")$base, names(which.max(cnt[c("a", "c")])))
  expect_false(anyNA(f$statistic))
  expect_error(fp_tests(m, pairs = "base", base = "b"), "The pair (b / d|d / b) has fewer than two cases with both alternatives available")
})

test_that("fp_tests() checks maxit and base", {
  d <- gen_fp(300L, 510L)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt")
  expect_error(fp_tests(m, gmm = "iterated", maxit = 0), "'maxit' must be a whole number")
  expect_error(fp_tests(m, pairs = "base", base = 2.7), "whole-number position")
  expect_error(fp_tests(m, pairs = "base", base = 5L), "'base' must be one of")
})

test_that("Q2 is NA where the CUE search reaches no minimum", {
  skip_on_cran(); skip_if_not_installed("mlogit")
  e <- new.env(); utils::data("ModeCanada", package = "mlogit", envir = e)
  k <- e$ModeCanada[e$ModeCanada$noalt == 4, ]
  k$alt <- factor(as.character(k$alt), levels = c("train", "air", "bus", "car"))
  k <- k[order(k$case, k$alt), ]
  k$cost100 <- k$cost / 100; k$intime100 <- k$ivt / 100; k$income100 <- k$income / 100
  m <- mnl(choice ~ cost100 + intime100 | income100 + urban, data = k, id = "case", alt = "alt", ref = "train")
  ## base pairs against bus, chosen 10 times in 2,779 cases: the objective keeps falling toward extreme estimates
  expect_warning(f <- fp_tests(m, pairs = "base", base = "bus", tests = "gmm"), "did not reach a minimum from either start")
  expect_true(is.na(f$statistic)); expect_false(attr(f, "details")$gmm_converged)
})

test_that("rank_test() applies the few-clusters rule to its Wald row", {
  set.seed(5)
  d <- rrologit(800, beta = cbind(b = c(0.5, -1), c = c(-0.3, 0.6), d = c(0.2, 0.4)))
  d$g <- d$id %% 3L + 1L
  m <- rologit(rank ~ 1 | x1, data = d, id = "id", alt = "alt", se = "cluster", cluster = "g")
  expect_warning(r <- rank_test(m), "early-minus-late differences \\(6 restrictions\\) is not computed")
  expect_true(is.na(r$statistic[r$test == "Wald"])); expect_false(is.na(r$statistic[r$test == "Likelihood ratio"]))
})

test_that("the fixed-weight GMM solver stops at its minimum when rounding stalls the decrement", {
  ## four alternatives, one continuous and one binary covariate: the Newton decrement stalls just above
  ## 1e-14 at the minimum, where halving the step leaves Q_W unchanged
  set.seed(7000 + 4 + 10000)
  N <- 1000L; x1 <- stats::rnorm(N); x2 <- stats::rbinom(N, 1, 0.4)
  B <- cbind(a = c(0.3, 0.5, -0.4), b = c(-0.2, -0.6, 0.5), c = c(0.4, 0.2, 0.3), d = 0)
  y <- max.col(cbind(1, x1, x2) %*% B - log(-log(matrix(stats::runif(4 * N), N, 4))), ties.method = "first")
  d <- data.frame(y = factor(c("a", "b", "c", "d")[y], levels = c("a", "b", "c", "d")), x1 = x1, x2 = x2)
  m <- mnl(y ~ x1 + x2, data = d, ref = "d")
  expect_no_warning(f <- fp_tests(m, tests = "gmm", gmm = "two-step"))
  expect_true(attr(f, "details")$gmm_converged)
  expect_equal(f$statistic, 10.6687271367, tolerance = 1e-8)              # J is determined to about 3e-9 here: near the
                                                                          # minimum Q_W varies by 7e-13 from rounding
  fc <- fp_tests(m, tests = "gmm")
  expect_identical(names(attr(fc, "details")$cue_converged), c("from_ml", "from_two_step"))
  expect_true(all(attr(fc, "details")$cue_converged))
})

test_that("the iterated GMM estimator stops at the same update whatever the units of a covariate", {
  skip_on_cran()
  d <- gen_fp(400L, 512L); d2 <- d; d2$w <- d2$w / 1e4
  q <- vapply(list(d, d2), function(dd) {
    f <- suppressWarnings(fp_tests(mnl(choice ~ w | x, data = dd, id = "id", alt = "alt"), tests = "gmm", gmm = "iterated"))
    c(f$statistic, attr(f, "details")$gmm_iterations)
  }, numeric(2))
  expect_equal(q[2, 1], q[2, 2])
  expect_equal(q[1, 1], q[1, 2], tolerance = 1e-9)
})

test_that("the Hausman-McFadden forms do not depend on a covariate's units or centering", {
  data(pa2006, package = "polychoice", envir = environment())
  f <- vote ~ canvass + phone + democrat + republican + age + female + voted2004
  pb <- pa2006; pb$age <- (pb$age - 50) / 10
  h <- lapply(list(pa2006, pb), function(dd) hausman_mcfadden(mnl(f, data = dd), drop = "nonresponse", vcov = "fitted"))
  expect_equal(h[[1]]$df, h[[2]]$df); expect_equal(h[[1]]$df, 16L)
  ## the statistic itself moves in the fifth digit: H-hat magnifies the fits' last digits along its
  ## near-null direction (eigenvalue 4e-7 after whitening)
  expect_equal(h[[1]]$statistic, h[[2]]$statistic, tolerance = 1e-4)
})

test_that("the Small-Hsiao split is random, not stratified, with every alternative in both halves", {
  hs <- polychoice:::.pc_half_split
  set.seed(5); y <- sample(1:4, 301, replace = TRUE, prob = c(0.4, 0.3, 0.2, 0.1)); nj <- tabulate(y, 4L)
  counts <- replicate(40, {
    sp <- hs(y, 4L)
    expect_equal(sort(c(sp$A, sp$B)), seq_along(y)); expect_length(sp$A, 150L)
    nA <- tabulate(y[sp$A], 4L)
    expect_true(all(nA > 0L & nj - nA > 0L))
    nA
  })
  ## a stratified split would put floor(n_j / 2) of each alternative's choosers in the first half every time
  expect_true(all(apply(counts, 1L, function(v) length(unique(v))) > 3L))
  expect_false(all(counts == floor(nj / 2)))
  ## without alternative-specific coefficients no alternative needs to be in both halves
  expect_length(hs(c(1L, rep(2L, 9L)), 2L, need_all = FALSE)$A, 5L)
  ## an alternative chosen by fewer than two cases cannot be in both halves
  expect_null(hs(c(1L, rep(2L, 9L)), 2L))
  d <- gen_fp(300, 4)
  m <- mnl(choice ~ w | x, data = d, id = "id", alt = "alt", ref = "d")
  ids <- d$id[d$choice == 1L & d$alt == "a"]
  keep <- !(d$id %in% ids[-1L])                                     # one case left choosing a
  m1 <- suppressWarnings(mnl(choice ~ w | x, data = d[keep, ], id = "id", alt = "alt", ref = "d"))
  expect_error(suppressWarnings(small_hsiao(m1, seed = 1)), "a is chosen by fewer than two cases")
  ## the split comes from the seed alone
  expect_equal(small_hsiao(m, seed = 3)$statistic, small_hsiao(m, seed = 3)$statistic)
  expect_match(attr(small_hsiao(m, drop = "a", seed = 3), "method"), "random half-split")
})

test_that("the Small-Hsiao split is drawn again while a half separates beyond the full fit, and is NA when every split does", {
  set.seed(5); n <- 600
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.3))
  V <- cbind(0, 0.3 + 0.5 * d$x1 + 0.4 * d$x2, -1.2 - 0.4 * d$x1 + 0.2 * d$x2)
  d$y <- factor(c("a", "b", "c")[apply(exp(V) / rowSums(exp(V)), 1, function(p) sample.int(3, 1, prob = p))], levels = c("a", "b", "c"))
  i <- which(d$x2 == 1 & d$y == "c")
  ## two c choosers with x2 = 1: a split with both in one half separates the other half, and is drawn again
  d2 <- d; d2$y[i[-(1:2)]] <- "a"
  s2 <- small_hsiao(mnl(y ~ x1 + x2, data = d2), splits = 8, seed = 1)
  expect_true(any(s2$draws > 1L)); expect_false(any(s2$separated)); expect_true(all(is.finite(s2$statistic)))
  skip_on_cran()
  ## one c chooser with x2 = 1: every split leaves a half without it, so the rows that use c's equation are NA;
  ## dropping c removes that equation
  d1 <- d; d1$y[i[-1L]] <- "a"
  m1 <- mnl(y ~ x1 + x2, data = d1)
  expect_warning(s1 <- small_hsiao(m1, seed = 1), "100 random splits in a row.*c:x2.*are NA")
  expect_true(all(is.na(s1$statistic[s1$alternative != "c"]))); expect_true(all(s1$separated[s1$alternative != "c"]))
  expect_true(is.finite(s1$statistic[s1$alternative == "c"])); expect_identical(s1$draws, rep(100L, 3L))
  expect_output(print(s1), "Small-Hsiao NA")
  ## after 100 separated draws in a row, a later split that separates is drawn once
  s3 <- suppressWarnings(small_hsiao(m1, splits = 3, seed = 1))
  expect_identical(s3$draws, rep(c(100L, 1L, 1L), each = 3L)); expect_true(all(is.na(s3$statistic[s3$alternative != "c"])))
  b1 <- suppressWarnings(iia_tests(m1, splits = 1, seed = 1))
  expect_true(all(is.na(b1$statistic[b1$test == "Small-Hsiao" & b1$alternative != "c"])))
  expect_output(print(b1), "Small-Hsiao NA")
  ## no c chooser with x2 = 1: the full fit diverges too, every fit shares the divergence, and no split is drawn again
  d0 <- d; d0$y[i] <- "a"
  m0 <- suppressWarnings(mnl(y ~ x1 + x2, data = d0))
  s0 <- suppressWarnings(small_hsiao(m0, splits = 3, seed = 1))
  expect_true(all(s0$draws == 1L)); expect_true(all(is.finite(s0$statistic)))
  expect_true(all(s0$separated[s0$alternative != "c"])); expect_false(any(s0$separated[s0$alternative == "c"]))
})
