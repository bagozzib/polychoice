## How often the continuously updated Q2 is NA (no minimum reached from either
## start) on samples drawn from the multinomial logit of the IIA vignette
## (pa2006; vote ~ canvass + phone + democrat + republican + age + female +
## voted2004), as boot_pvalue() draws them: choices from the fitted
## probabilities, the model refitted, fp_tests(tests = "gmm"). Samples whose
## refit warns of separation are counted apart (Q2 is not computed there by
## design). CUENA_REPS replications (default 1,000); replication r uses the
## seed 1000 + r.
## Run from the package root: Rscript verification/cue_na_pa2006.R
## (writes verification/cue_na_pa2006.log and cue_na_pa2006.csv)
out_dir <- if (dir.exists("verification")) "verification" else "."   # run from the package root or from this folder
sink(file.path(out_dir, "cue_na_pa2006.log"), split = TRUE)
suppressPackageStartupMessages(library(polychoice))
R <- as.integer(Sys.getenv("CUENA_REPS", "1000"))
pc <- asNamespace("polychoice")
data(pa2006)
f <- vote ~ canvass + phone + democrat + republican + age + female + voted2004
m <- mnl(f, data = pa2006)
P <- pc$.pc_fns(m$design)$probs(m$theta)$prob
lev <- m$design$levels
t0 <- proc.time()[["elapsed"]]
res <- do.call(rbind, lapply(seq_len(R), function(r) {
  set.seed(1000 + r)
  u <- stats::runif(nrow(P)); y <- lev[1L + rowSums(u > t(apply(P, 1, cumsum))[, -ncol(P), drop = FALSE])]
  ds <- pa2006; ds$vote <- factor(y, levels = levels(pa2006$vote))
  wf <- character(0)
  ms <- withCallingHandlers(tryCatch(mnl(f, data = ds), error = function(e) NULL),
                            warning = function(c) { wf <<- c(wf, conditionMessage(c)); invokeRestart("muffleWarning") },
                            message = function(c) invokeRestart("muffleMessage"))
  if (is.null(ms)) return(data.frame(r = r, fit = FALSE, separated = NA, Q2 = NA_real_, converged = NA, min_mle = NA_real_, min_two_step = NA_real_))
  fq <- tryCatch(suppressWarnings(fp_tests(ms, tests = "gmm")), error = function(e) NULL)
  d <- if (is.null(fq)) list() else attr(fq, "details")
  data.frame(r = r, fit = TRUE, separated = any(grepl("separat", wf)), Q2 = if (is.null(fq)) NA_real_ else fq$statistic,
             converged = isTRUE(d$gmm_converged),
             min_mle = if (length(d$cue_minima)) d$cue_minima[1] else NA_real_,
             min_two_step = if (length(d$cue_minima) > 1L) d$cue_minima[2] else NA_real_)
}))
utils::write.csv(res, file.path(out_dir, "cue_na_pa2006.csv"), row.names = FALSE)
uns <- res$fit & !res$separated
k <- sum(is.na(res$Q2[uns])); nu <- sum(uns)
cat(sprintf("replications %d, %.0f s; refits failed %d; separated %d; not separated %d\n", R, proc.time()[["elapsed"]] - t0,
            sum(!res$fit), sum(res$separated, na.rm = TRUE), nu))
cat(sprintf("Q2 NA among the samples not separated: %d of %d, %.3f (95 percent interval %.3f to %.3f)\n", k, nu, k / nu,
            stats::binom.test(k, nu)$conf.int[1], stats::binom.test(k, nu)$conf.int[2]))
cat("Session:", R.version.string, " polychoice", as.character(packageVersion("polychoice")), "from", find.package("polychoice"), "\n")
cat("build:", Sys.getenv("PC_BUILD", "unrecorded (not run by run_verification.sh)"), "\n")
print(sessionInfo())
sink()
