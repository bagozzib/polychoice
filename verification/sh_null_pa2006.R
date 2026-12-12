## The Small-Hsiao test under the null, on the design of the IIA vignette: the
## multinomial logit of pa2006 (vote ~ canvass + phone + democrat + republican +
## age + female + voted2004) is fitted, choices are drawn from its fitted
## probabilities (so IIA holds; the same samples as hhat_null_pa2006.R), the
## model is refitted, and small_hsiao() is computed with ten splits, dropping
## each alternative in turn. The first split is the test with its seed fixed in
## advance (small_hsiao(m, seed = r) gives the same split); the median over the
## ten is the battery's row. Nonresponse is rare and few of its choosers did not
## vote in 2004, so a half can get none of them and its fit separate: the split
## is then drawn again, and where every split separates, the statistics that use
## the nonresponse equation are NA. The rates are also given by k, the smallest
## number of choosers of an alternative with one value of a binary covariate in
## the sample: with k = 0 the full fit is separated as well, with k = 1 every
## split leaves a half without that case, and with k = 2 half the splits do.
## SH_REPS replications (default 2,000); replication r uses the seed 4000000 + r
## for the choices and r for the splits, so any one can be rerun alone, and a
## sample whose refit or test fails is recorded as NA.
## Workers: environment variable PC_WORKERS (default 6); PSOCK workers load
## polychoice from R_LIBS.
## Run from the package root: Rscript verification/sh_null_pa2006.R
## (writes verification/sh_null_pa2006.log and sh_null_pa2006.csv)
out_dir <- if (dir.exists("verification")) "verification" else "."   # run from the package root or from this folder
sink(file.path(out_dir, "sh_null_pa2006.log"), split = TRUE)
suppressPackageStartupMessages(library(polychoice))
R <- as.integer(Sys.getenv("SH_REPS", "2000"))
W <- as.integer(Sys.getenv("PC_WORKERS", "6"))
pc <- asNamespace("polychoice")
data(pa2006)
f <- vote ~ canvass + phone + democrat + republican + age + female + voted2004
m <- mnl(f, data = pa2006)
P <- pc$.pc_fns(m$design)$probs(m$theta)$prob
lev <- m$design$levels
bin <- c("canvass", "phone", "democrat", "republican", "female", "voted2004")   # the binary covariates
cat("alternatives dropped:", paste(lev, collapse = ", "), "; replications", R, "; workers", W, "\n")

one_rep <- function(r, P, lev, fm, bin, pa) {
  set.seed(4000000 + r)
  u <- stats::runif(nrow(P)); y <- lev[1L + rowSums(u > t(apply(P, 1, cumsum))[, -ncol(P), drop = FALSE])]
  ds <- pa; ds$vote <- factor(y, levels = levels(pa$vote))
  k <- min(vapply(bin, function(v) min(table(ds$vote, ds[[v]])), numeric(1)))
  na_row <- data.frame(r = r, k = k, alternative = lev, df = NA_real_, one = NA_real_, one_sep = NA, one_draws = NA_integer_,
                       median = NA_real_, n_med = NA_integer_, share_sep = NA_real_)
  ms <- tryCatch(suppressWarnings(suppressMessages(mnl(fm, data = ds))), error = function(e) NULL)
  if (is.null(ms)) return(na_row)
  sh <- tryCatch(suppressWarnings(small_hsiao(ms, drop = lev, splits = 10L, seed = r)), error = function(e) NULL)
  if (is.null(sh)) return(na_row)
  do.call(rbind, lapply(lev, function(a) {
    g <- sh[sh$alternative == a, ]; g1 <- g[g$split == 1L, ]; ok <- !is.na(g$statistic)
    data.frame(r = r, k = k, alternative = a, df = g$df[1L], one = g1$statistic, one_sep = g1$separated, one_draws = g1$draws,
               median = if (any(ok)) stats::median(g$statistic[ok]) else NA_real_, n_med = sum(ok), share_sep = mean(g$separated))
  }))
}

t0 <- proc.time()[["elapsed"]]
cl <- parallel::makeCluster(W)
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(polychoice))))
res <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(R), one_rep, P = P, lev = lev, fm = f, bin = bin, pa = pa2006))
parallel::stopCluster(cl)
utils::write.csv(res, file.path(out_dir, "sh_null_pa2006.csv"), row.names = FALSE)
done <- !is.na(res$df)                                             # the refit and the test ran
first <- !duplicated(res$r)
cat(sprintf("replications %d, rows %d, samples whose refit or test failed %d, %.0f s\n", R, nrow(res), sum(!done[first]), proc.time()[["elapsed"]] - t0))
rate <- function(x, d) if (length(x)) mean(x > stats::qchisq(0.95, d)) else NA_real_

cat("\nRejection at the 5 percent level against chi-square on df, by alternative dropped, where the row has a statistic:\n")
cat(sprintf("%-18s %4s %10s %12s %16s %10s %14s\n", "dropped", "df", "one split", "no statistic", "split redrawn", "median", "median, mean"))
for (a in lev) {
  g <- done & res$alternative == a; go <- g & !is.na(res$one); gm <- g & !is.na(res$median)
  cat(sprintf("%-18s %4d %10.4f %12.4f %16.4f %10.4f %14.2f\n", a, res$df[g][1L], rate(res$one[go], res$df[go]), mean(is.na(res$one[g])),
              mean(res$one_draws[g] > 1L), rate(res$median[gm], res$df[gm]), mean(res$median[gm])))
}

kg <- cut(res$k, c(-1, 0, 1, 2, 3, 4, Inf), labels = c("0", "1", "2", "3", "4", "5+"))
cat("\nOne split by k (the smallest number of choosers of an alternative with one value of a binary covariate):\n")
cat("rejection at 5 percent where the row has a statistic (in brackets: the share without one)\n")
cat(sprintf("%-4s %8s %s\n", "k", "samples", paste(sprintf("%22s", lev), collapse = "")))
for (g in levels(kg)) {
  s <- done & kg == g
  cells <- vapply(lev, function(a) { z <- s & res$alternative == a; o <- z & !is.na(res$one)
    if (!any(z)) "" else sprintf("%.4f (%.3f)", rate(res$one[o], res$df[o]), mean(is.na(res$one[z]))) }, character(1))
  cat(sprintf("%-4s %8d %s\n", g, length(unique(res$r[s])), paste(sprintf("%22s", cells), collapse = "")))
}

go <- done & !is.na(res$one)
cat(sprintf("\none split: mean statistic %.2f against its df %.0f (rows with a statistic); rows with a statistic marked separated %.4f\n",
            mean(res$one[go]), mean(res$df[go]), mean(res$one_sep[go])))
cat(sprintf("first split drawn again in %.4f of the samples; draws of the first split: mean %.2f, largest %d\n",
            mean(res$one_draws[done & first] > 1L), mean(res$one_draws[done & first]), max(res$one_draws[done & first])))
cat("\nSession:", R.version.string, "\n"); print(utils::sessionInfo()$otherPkgs$polychoice$Version)
sink()
