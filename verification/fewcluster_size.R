## Size of the cluster-robust Q1 (joint form) and joint Hausman-McFadden tests
## with few clusters. Data from a multinomial logit with four alternatives, one
## generic and one case-specific covariate and 800 cases, so the null holds;
## the clusters are random labels, so the cases are in fact independent. Each
## data set is fitted with se = "cluster" for G = 8, 9, 12, 20, 60, 200 and 800
## clusters; Q1 compares 7 coefficients and the Hausman-McFadden test, dropping
## the second alternative, 5. FC_REPS replications (default 400); replication r
## uses the seed 9000 + r for the data and the cluster labels.
## Run from the package root: Rscript verification/fewcluster_size.R
## (writes verification/fewcluster_size.log and fewcluster_size.csv)
out_dir <- if (dir.exists("verification")) "verification" else "."   # run from the package root or from this folder
sink(file.path(out_dir, "fewcluster_size.log"), split = TRUE)
suppressPackageStartupMessages(library(polychoice))
R <- as.integer(Sys.getenv("FC_REPS", "400")); N <- 800L
Gs <- c(8, 9, 12, 20, 60, 200, 800)
gen <- function(seed) {
  set.seed(seed)
  x <- stats::rnorm(N); w <- matrix(stats::rnorm(4 * N), N, 4)
  V <- outer(rep(1, N), c(0, 0.4, -0.3, 0.6)) + outer(x, c(0, 0.8, -0.5, 0.3)) - 0.7 * w
  y <- max.col(V - log(-log(matrix(stats::runif(4 * N), N, 4))))
  data.frame(id = rep(seq_len(N), each = 4), alt = factor(rep(c("a1", "a2", "a3", "a4"), N)),
             choice = as.integer(rep(1:4, N) == rep(y, each = 4)), w = as.vector(t(w)), x = rep(x, each = 4))
}
t0 <- proc.time()[["elapsed"]]
res <- do.call(rbind, lapply(seq_len(R), function(r) {
  d <- gen(9000 + r)
  do.call(rbind, lapply(Gs, function(G) {
    d$g <- rep(sample(rep_len(seq_len(G), N)), each = 4)
    m <- suppressMessages(mnl(choice ~ w | x, data = d, id = "id", alt = "alt", se = "cluster", cluster = "g"))
    q1 <- suppressWarnings(fp_tests(m, tests = "cl", vcov = "joint"))
    hj <- suppressWarnings(hausman_mcfadden(m, drop = 2, vcov = "joint"))
    data.frame(r = r, G = G, q1 = q1$statistic, q1_df = q1$df, q1_p = q1$p.value, hm = hj$statistic, hm_df = hj$df, hm_p = hj$p.value)
  }))
}))
utils::write.csv(res, file.path(out_dir, "fewcluster_size.csv"), row.names = FALSE)
cat(sprintf("replications %d, %.0f s\n", R, proc.time()[["elapsed"]] - t0))
tab <- do.call(rbind, lapply(Gs, function(G) { s <- res[res$G == G, ]
  data.frame(G = G, Q1_joint_reject_05 = mean(s$q1_p < 0.05, na.rm = TRUE), Q1_NA = sum(is.na(s$q1_p)), Q1_median = stats::median(s$q1, na.rm = TRUE),
             HM_joint_reject_05 = mean(s$hm_p < 0.05, na.rm = TRUE), HM_NA = sum(is.na(s$hm_p)), HM_median = stats::median(s$hm, na.rm = TRUE)) }))
print(tab, digits = 3, row.names = FALSE)
cat(sprintf("Q1 has %s degrees of freedom and the Hausman-McFadden test %s; chi-square medians %.2f and %.2f; Monte Carlo standard error at 0.05: %.4f\n",
            paste(unique(res$q1_df[res$G == 800]), collapse = "/"), paste(unique(res$hm_df[res$G == 800]), collapse = "/"),
            stats::qchisq(0.5, 7), stats::qchisq(0.5, 5), sqrt(0.05 * 0.95 / R)))
cat("Session:", R.version.string, " polychoice", as.character(packageVersion("polychoice")), "from", find.package("polychoice"), "\n")
cat("build:", Sys.getenv("PC_BUILD", "unrecorded (not run by run_verification.sh)"), "\n")
print(sessionInfo())
sink()
