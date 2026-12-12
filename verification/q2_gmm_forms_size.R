## Null rejection rates of the Fok-Paap Q2 statistic in its continuously
## updated, two-step and projected forms, all pairs, on a design whose moment
## covariance has full rank: four alternatives, 1,000 cases, a continuous and
## a binary case-specific covariate (18 moments, 9 coefficients, 9 degrees of
## freedom). Q2F_REPS replications (default 2,000); replication r uses the
## seed 6000 + r. The first data set also checks that the objective with the
## moment basis fixed at the MLE equals the generalized-inverse objective at
## the continuously updated estimate.
## Run from the package root: Rscript verification/q2_gmm_forms_size.R
## (writes verification/q2_gmm_forms_size.log and q2_gmm_forms_size.csv)
out_dir <- if (dir.exists("verification")) "verification" else "."   # run from the package root or from this folder
sink(file.path(out_dir, "q2_gmm_forms_size.log"), split = TRUE)
suppressPackageStartupMessages(library(polychoice))
R <- as.integer(Sys.getenv("Q2F_REPS", "2000")); N <- 1000L
pc <- asNamespace("polychoice")
gen <- function(seed) {
  set.seed(seed)
  x1 <- stats::rnorm(N); x2 <- stats::rbinom(N, 1, 0.4)
  B <- cbind(a = c(0.3, 0.5, -0.4), b = c(-0.2, -0.6, 0.5), c = c(0.4, 0.2, 0.3), d = 0)
  V <- cbind(1, x1, x2) %*% B
  y <- max.col(V - log(-log(matrix(stats::runif(4 * N), N, 4))), ties.method = "first")
  data.frame(y = factor(c("a", "b", "c", "d")[y], levels = c("a", "b", "c", "d")), x1 = x1, x2 = x2)
}
## the first data set: the fixed basis against the generalized inverse
m <- suppressMessages(mnl(y ~ x1 + x2, data = gen(6001), ref = "d"))
D <- m$design; K <- D$K; n <- D$n; nz <- D$p + D$q; P <- pc$.pc_pairs(D, "all"); M <- length(P) * nz
f <- suppressWarnings(fp_tests(m, tests = "gmm", gmm = "cue")); th <- as.numeric(attr(f, "details")$theta_gmm)
gt <- sqrt(.Machine$double.eps)
mom0 <- pc$.pc_gmm_moments(P, m$theta, n, K, nz, D$w); rank0 <- pc$.pc_inverse(mom0$Omega, gtol = gt)$rank
dsc <- pc$.pc_unit_diag(mom0$Omega); E <- eigen(mom0$Omega / tcrossprod(dsc), symmetric = TRUE)$vectors[, seq_len(rank0), drop = FALSE]
QE <- pc$.pc_cue_objective(P, th, n, K, nz, D$w, NULL, E, dsc, grad = FALSE)$Q
mt <- pc$.pc_gmm_moments(P, th, n, K, nz, D$w); iv <- pc$.pc_inverse(mt$Omega, gtol = gt)
Qg <- mt$nw * sum(mt$gbar * (iv$inv %*% mt$gbar))
cat(sprintf("first data set: %d moments of rank %d, %d coefficients; Q2 %.8f; objective with the basis fixed at the MLE %.8f; generalized-inverse objective %.8f (rank %d)\n",
            M, rank0, K, f$statistic, QE, Qg, iv$rank))
t0 <- proc.time()[["elapsed"]]
res <- t(vapply(seq_len(R), function(r) {
  m <- tryCatch(suppressMessages(mnl(y ~ x1 + x2, data = gen(6000 + r), ref = "d")), error = function(e) NULL)
  if (is.null(m)) return(rep(NA_real_, 6))
  q <- vapply(c("cue", "two-step", "projected"), function(g) {
    f <- tryCatch(suppressWarnings(fp_tests(m, tests = "gmm", gmm = g)), error = function(e) NULL)
    if (is.null(f)) c(NA, NA, NA) else c(f$statistic, f$df, as.numeric(isTRUE(attr(f, "details")$gmm_converged))) }, numeric(3))
  c(cue = q[1, 1], two_step = q[1, 2], projected = q[1, 3], df = q[2, 1], cue_converged = q[3, 1], two_step_converged = q[3, 2])
}, numeric(6)))
colnames(res) <- c("cue", "two_step", "projected", "df", "cue_converged", "two_step_converged")
res <- data.frame(r = seq_len(R), res)
utils::write.csv(res, file.path(out_dir, "q2_gmm_forms_size.csv"), row.names = FALSE)
cat(sprintf("replications %d, %.0f s; degrees of freedom:", R, proc.time()[["elapsed"]] - t0)); print(table(res$df, useNA = "ifany"))
for (g in c("cue", "two_step", "projected")) {
  ok <- is.finite(res[[g]]) & is.finite(res$df)
  cat(sprintf("%-9s rejection at 0.05: %.3f  at 0.10: %.3f  mean %.2f (degrees of freedom %.2f)  NA %d\n", g,
              mean(res[[g]][ok] > stats::qchisq(0.95, res$df[ok])), mean(res[[g]][ok] > stats::qchisq(0.90, res$df[ok])),
              mean(res[[g]][ok]), mean(res$df[ok]), sum(!ok)))
}
cat(sprintf("Monte Carlo standard error at 0.05: %.4f\n", sqrt(0.05 * 0.95 / R)))
cat("converged: continuously updated", sum(res$cue_converged == 1, na.rm = TRUE), " two-step", sum(res$two_step_converged == 1, na.rm = TRUE), "of", R, "\n")
cat("Session:", R.version.string, " polychoice", as.character(packageVersion("polychoice")), "from", find.package("polychoice"), "\n")
cat("build:", Sys.getenv("PC_BUILD", "unrecorded (not run by run_verification.sh)"), "\n")
print(sessionInfo())
sink()
