## The fitted (Vijverberg's H-hat), joint and difference forms of the
## Hausman-McFadden test under the null, on the design of the IIA vignette:
## the multinomial logit of pa2006 (vote ~ canvass + phone + democrat +
## republican + age + female + voted2004) is fitted, choices are drawn from its
## fitted probabilities (so IIA holds), the model is refitted, and each form is
## computed dropping abstention. HHAT_REPS replications (default 2,000);
## replication r uses the seed 4000000 + r, so any one can be rerun alone, and a
## sample whose refit fails is recorded as NA.
## Run from the package root: Rscript verification/hhat_null_pa2006.R
## (writes verification/hhat_null_pa2006.log and hhat_null_pa2006.csv)
out_dir <- if (dir.exists("verification")) "verification" else "."   # run from the package root or from this folder
sink(file.path(out_dir, "hhat_null_pa2006.log"), split = TRUE)
suppressPackageStartupMessages(library(polychoice))
R <- as.integer(Sys.getenv("HHAT_REPS", "2000"))
pc <- asNamespace("polychoice")
data(pa2006)
f <- vote ~ canvass + phone + democrat + republican + age + female + voted2004
m <- mnl(f, data = pa2006)
P <- pc$.pc_fns(m$design)$probs(m$theta)$prob
lev <- m$design$levels
obs <- suppressWarnings(hausman_mcfadden(m, drop = "abstain", vcov = "fitted"))
cat(sprintf("observed data, dropping abstention: fitted form %.2f on %d degrees of freedom\n", obs$statistic, obs$df))
na_row <- c(fitted = NA, df_f = NA, joint = NA, df_j = NA, difference = NA, df_d = NA, psd_d = NA)
t0 <- proc.time()[["elapsed"]]
res <- t(vapply(seq_len(R), function(r) {
  set.seed(4000000 + r)
  u <- stats::runif(nrow(P)); y <- lev[1L + rowSums(u > t(apply(P, 1, cumsum))[, -ncol(P), drop = FALSE])]
  ds <- pa2006; ds$vote <- factor(y, levels = levels(pa2006$vote))
  ms <- tryCatch(suppressWarnings(suppressMessages(mnl(f, data = ds))), error = function(e) NULL)
  if (is.null(ms)) return(na_row)
  g <- function(v) tryCatch(suppressWarnings(hausman_mcfadden(ms, drop = "abstain", vcov = v)), error = function(e) NULL)
  hf <- g("fitted"); hj <- g("joint"); hd <- g("difference")
  if (is.null(hf) || is.null(hj) || is.null(hd)) return(na_row)
  c(fitted = hf$statistic, df_f = hf$df, joint = hj$statistic, df_j = hj$df, difference = hd$statistic, df_d = hd$df, psd_d = hd$psd)
}, numeric(7)))
res <- data.frame(r = seq_len(R), res)
utils::write.csv(res, file.path(out_dir, "hhat_null_pa2006.csv"), row.names = FALSE)
ok <- stats::complete.cases(res)
rej <- function(s, d) mean(res[[s]][ok] > stats::qchisq(0.95, res[[d]][ok]))
cat(sprintf("replications %d, completed %d, %.0f s\n", R, sum(ok), proc.time()[["elapsed"]] - t0))
cat(sprintf("rejection at the 5 percent level (each against its own degrees of freedom): fitted %.3f, joint %.3f, difference %.3f (Monte Carlo standard error at 0.05: %.4f)\n",
            rej("fitted", "df_f"), rej("joint", "df_j"), rej("difference", "df_d"), sqrt(0.05 * 0.95 / sum(ok))))
cat("fitted form, quantiles (50, 90, 95, 99, max):", round(stats::quantile(res$fitted[ok], c(.5, .9, .95, .99, 1)), 1), "\n")
cat("joint form, quantiles:", round(stats::quantile(res$joint[ok], c(.5, .9, .95, .99, 1)), 1), "\n")
cat(sprintf("share of fitted statistics at least the observed %.1f: %.4f\n", obs$statistic, mean(res$fitted[ok] >= obs$statistic)))
cat("degrees of freedom of the fitted form:"); print(table(res$df_f[ok]))
cat("difference form not positive semidefinite:", mean(res$psd_d[ok] == 0), "\n")
cat("Session:", R.version.string, " polychoice", as.character(packageVersion("polychoice")), "from", find.package("polychoice"), "\n")
cat("build:", Sys.getenv("PC_BUILD", "unrecorded (not run by run_verification.sh)"), "\n")
print(sessionInfo())
sink()
