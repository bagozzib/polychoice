## Size of the tests of IIA in the Monte Carlo design of Fok and Paap (2025, Section 3.1, DGP 1).
##
## Design. J = 4 alternatives and u_ij = b0_j + b1_j x_i + g w_ij + e_ij, with e_ij standard type I
## extreme value, b0_4 = b1_4 = 0, x_i ~ N(0, 1) and w_ij ~ N(0, 1). The seven parameters
## (b0_1..b0_3, b1_1..b1_3, g) are drawn afresh in every replication from N(0, 0.25 I), so each rate
## is an average over parameter values, as in Fok and Paap's Table 3. The labels of the alternatives
## are permuted at random in every replication, so that "a" (the alternative that the
## Hausman-McFadden and Small-Hsiao tests drop) and "d" (the fitted model's base) carry no
## information. A data set in which some alternative is chosen fewer than 25 times is replaced by a
## fresh draw of parameters and data, as in Fok and Paap. The model is the conditional logit
## choice ~ w | x, with alternative-specific constants. The data are generated here, not by the
## package's simulator.
##
## Tests (p-values saved per replication; rejection rates at the 0.05 and 0.10 levels):
##   Hausman-McFadden, covariance-difference, joint and fitted (Vijverberg's H-hat) forms, dropping
##     "a" (a non-base alternative, Fok and Paap's "without cat. 1") and dropping "d" (the base);
##   Small-Hsiao, one split and the median over ten splits, dropping "a" and "d";
##   Fok-Paap Q1, with Fok and Paap's covariance difference (their eqs. 8-10) and the package's joint
##     form, and Fok-Paap Q2, by the continuously updated GMM estimator (the estimator that
##     reproduces Fok and Paap's Table 5), two-step and iterated GMM, and the projected form; each
##     with all pairs and with the base pairs, whose base is the most frequently chosen alternative
##     (Fok and Paap's Table 3, note b; projected with all pairs only).
## A negative Hausman-type statistic counts as no rejection (p-value 1), as in Fok and Paap.
##
## Usage:  Rscript fp_design_size.R R N1 [N2 ...]          e.g. Rscript fp_design_size.R 5000 400 1000
##         Rscript fp_design_size.R --timing k N1 [N2 ...]  k replications per N on seeds outside the
##           study's, reporting seconds per replication and design checks, not rejection rates.
## N is one of 400, 1000, 4000 and 10000 (Fok and Paap's sample sizes); replication r at size N uses
## the seed 20250000 + 1000000 * (position of N in that list) + r, so any replication can be rerun
## alone and a longer run contains a shorter one.
## Workers: environment variable PC_WORKERS (default 6); PSOCK workers load polychoice from R_LIBS.
## With no arguments: FP_REPS replications (default 10,000) at every N, as run_verification.sh runs it.
## Output, in OUT_DIR (default verification/ when run from the package root, else the working
## directory): fp_design_size.log and fp_design_size_N<N>.csv. Replications already in the csv are
## not rerun, and a file named STOP in OUT_DIR ends the run after the current block.

NS <- c(400L, 1000L, 4000L, 10000L)
args <- commandArgs(TRUE)
if (length(args) == 0L) args <- c(Sys.getenv("FP_REPS", "10000"), NS)   # no arguments (run_verification.sh): every size
timing <- identical(args[1], "--timing")
if (timing) args <- args[-1]
R <- as.integer(args[1]); Ns <- as.integer(args[-1])
if (is.na(R) || R < 1L || length(Ns) == 0L || !all(Ns %in% NS))
  stop("usage: Rscript fp_design_size.R [--timing] R N1 [N2 ...], with N in 400, 1000, 4000, 10000")
out_dir <- Sys.getenv("OUT_DIR", if (dir.exists("verification")) "verification" else ".")
W <- as.integer(Sys.getenv("PC_WORKERS", "6"))
log_file <- file.path(out_dir, if (timing) "fp_design_size_timing.log" else "fp_design_size.log")
sink(log_file, split = TRUE, append = TRUE)
say <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...), "\n"); flush.console() }
suppressPackageStartupMessages(library(polychoice))
say("fp_design_size.R: %s, R = %d, N = %s, %d workers, polychoice %s from %s, build %s",
    if (timing) "timing" else "study", R, paste(Ns, collapse = "/"), W, as.character(packageVersion("polychoice")),
    find.package("polychoice"), Sys.getenv("PC_BUILD", "unrecorded"))

## One replication: draw parameters and data, fit, run every test. Self-contained, so that it can be
## sent to the workers as an argument.
one_rep <- function(r, N, seed) {
  t0 <- proc.time()[["elapsed"]]
  set.seed(seed)
  redraws <- -1L
  repeat {
    redraws <- redraws + 1L
    b0 <- c(stats::rnorm(3L, 0, 0.5), 0); b1 <- c(stats::rnorm(3L, 0, 0.5), 0); g <- stats::rnorm(1L, 0, 0.5)
    x <- stats::rnorm(N); w <- matrix(stats::rnorm(4L * N), N, 4L)
    u <- outer(x, b1) + rep(b0, each = N) + g * w - log(-log(matrix(stats::runif(4L * N), N, 4L)))
    y <- max.col(u, ties.method = "first")
    if (min(tabulate(y, 4L)) >= 25L) break
  }
  lab <- sample(c("a", "b", "c", "d"))                       # lab[j]: the label of alternative j
  d <- data.frame(id = rep(seq_len(N), each = 4L), alt = factor(rep(lab, N), levels = c("a", "b", "c", "d")),
                  choice = as.integer(rep(1:4, N) == rep(y, each = 4L)), w = as.vector(t(w)), x = rep(x, each = 4L))
  d <- d[order(d$id, d$alt), ]
  chosen <- table(factor(lab[y], levels = c("a", "b", "c", "d")))
  base_lab <- names(chosen)[which.max(chosen)]
  n_warn <- 0L
  quiet <- function(expr) withCallingHandlers(suppressMessages(expr), warning = function(cond) {
    n_warn <<- n_warn + 1L; invokeRestart("muffleWarning") })
  out <- c(r = r, N = N, seed = seed, redraws = redraws, min_share = min(chosen) / N, failed = 0)
  res <- tryCatch({
    m <- quiet(mnl(choice ~ w | x, data = d, id = "id", alt = "alt", ref = "d"))
    pick <- function(tab, alt, col = "p.value") tab[[col]][match(alt, tab$alternative)]
    q <- function(tab, col = "p.value") tab[[col]][1L]
    conv <- function(tab) as.numeric(isTRUE(attr(tab, "details")$gmm_converged))
    hd <- quiet(hausman_mcfadden(m, drop = c("a", "d")))
    hj <- quiet(hausman_mcfadden(m, drop = c("a", "d"), vcov = "joint"))
    hf <- quiet(hausman_mcfadden(m, drop = c("a", "d"), vcov = "fitted"))
    sh <- quiet(small_hsiao(m, drop = c("a", "d")))
    s10 <- attr(quiet(small_hsiao(m, drop = c("a", "d"), splits = 10L)), "summary")
    q1 <- function(pairs, vcov) quiet(fp_tests(m, pairs = pairs, tests = "cl", vcov = vcov))
    q2 <- function(pairs, gmm) { w0 <- n_warn; t <- quiet(fp_tests(m, pairs = pairs, tests = "gmm", gmm = gmm)); attr(t, "warned") <- n_warn > w0; t }
    fa_d <- q1("all", "difference"); fa_j <- q1("all", "joint")
    fb_d <- q1("base", "difference"); fb_j <- q1("base", "joint")
    ga_c <- q2("all", "cue"); ga_t <- q2("all", "two-step"); ga_i <- q2("all", "iterated"); ga_p <- q2("all", "projected")
    gb_c <- q2("base", "cue"); gb_t <- q2("base", "two-step"); gb_i <- q2("base", "iterated")
    c(fit_converged = as.numeric(isTRUE(m$converged)),
      hm_diff_a = pick(hd, "a"), hm_diff_d = pick(hd, "d"), hm_joint_a = pick(hj, "a"), hm_joint_d = pick(hj, "d"),
      hm_fit_a = pick(hf, "a"), hm_fit_d = pick(hf, "d"),
      sh_a = pick(sh, "a"), sh_d = pick(sh, "d"), sh_draws = max(sh$draws),
      sh10_a = s10$median_p[match("a", s10$alternative)], sh10_d = s10$median_p[match("d", s10$alternative)],
      q1_diff_all = q(fa_d), q1_joint_all = q(fa_j), q1_diff_base = q(fb_d), q1_joint_base = q(fb_j),
      q2_cue_all = q(ga_c), q2_two_all = q(ga_t), q2_iter_all = q(ga_i), q2_proj_all = q(ga_p),
      q2_cue_base = q(gb_c), q2_two_base = q(gb_t), q2_iter_base = q(gb_i),
      hm_diff_a_stat = pick(hd, "a", "statistic"), hm_diff_a_psd = as.numeric(pick(hd, "a", "psd")),
      q1_diff_all_stat = q(fa_d, "statistic"), q1_diff_all_psd = as.numeric(q(fa_d, "psd")),
      q1_diff_base_stat = q(fb_d, "statistic"), q1_diff_base_psd = as.numeric(q(fb_d, "psd")),
      q2_cue_all_stat = q(ga_c, "statistic"), q2_cue_base_stat = q(gb_c, "statistic"),
      hm_df = pick(hd, "a", "df"), q1_df = q(fa_j, "df"), q2_all_df = q(ga_c, "df"), q2_base_df = q(gb_c, "df"),
      base_match = as.numeric(identical(attr(fb_d, "details")$base, base_lab)),
      cue_conv_all = conv(ga_c), cue_conv_base = conv(gb_c),
      cue_warn_all = as.numeric(attr(ga_c, "warned")), cue_warn_base = as.numeric(attr(gb_c, "warned")),
      two_conv_all = conv(ga_t), two_conv_base = conv(gb_t),
      gmm_iter_settled_all = conv(ga_i), gmm_iter_settled_base = conv(gb_i))
  }, error = function(e) structure(c(failed = 1), error = conditionMessage(e)))
  out[names(res)] <- res
  structure(c(out, warnings = n_warn, seconds = proc.time()[["elapsed"]] - t0), error = attr(res, "error"))
}

cl <- parallel::makeCluster(W)
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(polychoice))))
run_block <- function(rs, N, seed0) {
  rows <- parallel::parLapplyLB(cl, rs, function(r, N, seed0, f) f(r, N, seed0 + r), N, seed0, one_rep)
  errs <- unlist(lapply(rows, attr, "error"))
  if (length(errs)) say("  N = %d: %d replications failed: %s", N, length(errs), paste(unique(errs), collapse = " | "))
  cols <- unique(unlist(lapply(rows, names)))
  as.data.frame(do.call(rbind, lapply(rows, function(v) { z <- stats::setNames(rep(NA_real_, length(cols)), cols); z[names(v)] <- v; z })))
}

pvals <- c("hm_diff_a", "hm_diff_d", "hm_joint_a", "hm_joint_d", "hm_fit_a", "hm_fit_d", "sh_a", "sh_d", "sh10_a", "sh10_d",
           "q1_diff_all", "q1_joint_all", "q1_diff_base", "q1_joint_base",
           "q2_cue_all", "q2_two_all", "q2_iter_all", "q2_proj_all", "q2_cue_base", "q2_two_base", "q2_iter_base")
labels <- c(hm_diff_a = "Hausman-McFadden, difference, drop non-base", hm_diff_d = "Hausman-McFadden, difference, drop base",
            hm_joint_a = "Hausman-McFadden, joint, drop non-base", hm_joint_d = "Hausman-McFadden, joint, drop base",
            hm_fit_a = "Hausman-McFadden, fitted, drop non-base", hm_fit_d = "Hausman-McFadden, fitted, drop base",
            sh_a = "Small-Hsiao, one split, drop non-base", sh_d = "Small-Hsiao, one split, drop base",
            sh10_a = "Small-Hsiao, median of ten, drop non-base", sh10_d = "Small-Hsiao, median of ten, drop base",
            q1_diff_all = "Q1 difference, all pairs", q1_joint_all = "Q1 joint, all pairs",
            q1_diff_base = "Q1 difference, base pairs", q1_joint_base = "Q1 joint, base pairs",
            q2_cue_all = "Q2 CUE, all pairs", q2_two_all = "Q2 two-step, all pairs", q2_iter_all = "Q2 iterated, all pairs",
            q2_proj_all = "Q2 projected, all pairs",
            q2_cue_base = "Q2 CUE, base pairs", q2_two_base = "Q2 two-step, base pairs", q2_iter_base = "Q2 iterated, base pairs")
## Fok and Paap (2025), Table 3: rejection rates at 0.05 and 0.10 (10,000 replications), for comparison;
## their GMM rows are set against the continuously updated estimator
fp_published <- list(
  hm_diff_a = rbind(`400` = c(0.10, 0.12), `1000` = c(0.10, 0.13), `4000` = c(0.10, 0.14), `10000` = c(0.08, 0.13)),
  sh_a = rbind(`400` = c(0.07, 0.12), `1000` = c(0.05, 0.10), `4000` = c(0.05, 0.10), `10000` = c(0.05, 0.10)),
  q1_diff_base = rbind(`400` = c(0.08, 0.10), `1000` = c(0.08, 0.10), `4000` = c(0.11, 0.14), `10000` = c(0.10, 0.14)),
  q1_diff_all = rbind(`400` = c(0.07, 0.08), `1000` = c(0.10, 0.11), `4000` = c(0.14, 0.18), `10000` = c(0.14, 0.18)),
  q2_cue_base = rbind(`400` = c(0.05, 0.10), `1000` = c(0.05, 0.10), `4000` = c(0.05, 0.10), `10000` = c(0.05, 0.10)),
  q2_cue_all = rbind(`400` = c(0.04, 0.09), `1000` = c(0.04, 0.09), `4000` = c(0.05, 0.10), `10000` = c(0.05, 0.10)))

for (N in Ns) {
  k <- match(N, NS)
  if (timing) {
    seed0 <- 90000000 + 1000000 * k
    t0 <- proc.time()[["elapsed"]]
    res <- run_block(seq_len(R), N, seed0)
    wall <- proc.time()[["elapsed"]] - t0
    say("timing N = %d: %d replications in %.0f s wall (%.1f s per replication with %d workers; %.1f s per replication on one worker, max %.1f); failed %d; redraws %d; warnings per replication %.1f",
        N, R, wall, wall / R, W, mean(res$seconds), max(res$seconds), sum(res$failed), sum(res$redraws), mean(res$warnings))
    say("  design checks: df Hausman-McFadden %s, Q1 %s, Q2 all pairs %s, Q2 base pairs %s; fits converged %d of %d; base pairs against the most chosen %d of %d; CUE converged %d (all pairs) and %d (base pairs), two-step %d and %d, iterated GMM settled %d and %d, of %d",
        paste(unique(res$hm_df), collapse = "/"), paste(unique(res$q1_df), collapse = "/"), paste(unique(res$q2_all_df), collapse = "/"),
        paste(unique(res$q2_base_df), collapse = "/"), sum(res$fit_converged, na.rm = TRUE), R, sum(res$base_match, na.rm = TRUE), R,
        sum(res$cue_conv_all, na.rm = TRUE), sum(res$cue_conv_base, na.rm = TRUE), sum(res$two_conv_all, na.rm = TRUE), sum(res$two_conv_base, na.rm = TRUE),
        sum(res$gmm_iter_settled_all, na.rm = TRUE), sum(res$gmm_iter_settled_base, na.rm = TRUE), R)
    next
  }
  seed0 <- 20250000 + 1000000 * k
  csv <- file.path(out_dir, sprintf("fp_design_size_N%d.csv", N))
  done <- if (file.exists(csv)) utils::read.csv(csv) else NULL
  todo <- setdiff(seq_len(R), done$r)
  say("N = %d: %d replications to run (%d already in %s)", N, length(todo), length(intersect(done$r, seq_len(R))), basename(csv))
  t0 <- proc.time()[["elapsed"]]; n_session <- 0L
  for (blk in split(todo, ceiling(seq_along(todo) / 240L))) {
    if (file.exists(file.path(out_dir, "STOP"))) { say("STOP file found: ending the run"); break }
    res <- run_block(blk, N, seed0)
    done <- if (is.null(done)) res else { cols <- union(names(done), names(res)); done[setdiff(cols, names(done))] <- NA; res[setdiff(cols, names(res))] <- NA; rbind(done, res[cols]) }
    done <- done[order(done$r), ]
    utils::write.csv(done, csv, row.names = FALSE)
    n_session <- n_session + length(blk)
    el <- proc.time()[["elapsed"]] - t0; n_now <- sum(done$r %in% seq_len(R))
    say("  N = %d: %d of %d done, %.0f s this session, about %.0f min to go", N, n_now, R, el, (R - n_now) * el / n_session / 60)
  }
  d <- done[done$r %in% seq_len(R), ]
  ok <- d$failed == 0
  say("N = %d: %d of %d replications completed, %d failed; data sets redrawn for an alternative chosen fewer than 25 times: %d; fits not converged: %d",
      N, sum(ok), nrow(d), sum(!ok), sum(d$redraws), sum(d$fit_converged[ok] == 0, na.rm = TRUE))
  say("  base pairs against the most chosen alternative in %d of %d; CUE not converged: %d (all pairs), %d (base pairs); CUE with a warning: %d, %d; two-step not converged: %d, %d",
      sum(d$base_match[ok], na.rm = TRUE), sum(ok), sum(d$cue_conv_all[ok] == 0, na.rm = TRUE), sum(d$cue_conv_base[ok] == 0, na.rm = TRUE),
      sum(d$cue_warn_all[ok] == 1, na.rm = TRUE), sum(d$cue_warn_base[ok] == 1, na.rm = TRUE), sum(d$two_conv_all[ok] == 0, na.rm = TRUE), sum(d$two_conv_base[ok] == 0, na.rm = TRUE))
  say("  Small-Hsiao, one split: drawn again because a half separated in %d replications", sum(d$sh_draws[ok] > 1, na.rm = TRUE))
  say("  iterated GMM did not settle: %d (all pairs), %d (base pairs); warnings per replication %.2f; %.1f s per replication on one worker",
      sum(d$gmm_iter_settled_all[ok] == 0, na.rm = TRUE), sum(d$gmm_iter_settled_base[ok] == 0, na.rm = TRUE), mean(d$warnings), mean(d$seconds))
  say("  covariance difference not positive semidefinite: Hausman-McFadden (drop non-base) %.3f, Q1 all pairs %.3f, Q1 base pairs %.3f; negative statistics: %.3f, %.3f, %.3f",
      mean(d$hm_diff_a_psd[ok] == 0, na.rm = TRUE), mean(d$q1_diff_all_psd[ok] == 0, na.rm = TRUE), mean(d$q1_diff_base_psd[ok] == 0, na.rm = TRUE),
      mean(d$hm_diff_a_stat[ok] < 0, na.rm = TRUE), mean(d$q1_diff_all_stat[ok] < 0, na.rm = TRUE), mean(d$q1_diff_base_stat[ok] < 0, na.rm = TRUE))
  nn <- sum(ok)
  cat(sprintf("\nRejection rates, N = %d, %d replications (Monte Carlo standard error %.4f at 0.05 and %.4f at 0.10)\n",
              N, nn, sqrt(0.05 * 0.95 / nn), sqrt(0.10 * 0.90 / nn)))
  cat(sprintf("%-45s %8s %8s %6s   %s\n", "test", "0.05", "0.10", "NA", "Fok and Paap, Table 3 (0.05 / 0.10)"))
  for (v in pvals) {
    p <- d[[v]][ok]; pub <- fp_published[[v]]
    cat(sprintf("%-45s %8.4f %8.4f %6d   %s\n", labels[[v]], mean(p < 0.05, na.rm = TRUE), mean(p < 0.10, na.rm = TRUE), sum(is.na(p)),
                if (is.null(pub)) "" else sprintf("%.2f / %.2f", pub[as.character(N), 1], pub[as.character(N), 2])))
  }
  cat("\n")
}
parallel::stopCluster(cl)
say("done")
cat("Session:", R.version.string, "\n")
print(sessionInfo())
sink()
