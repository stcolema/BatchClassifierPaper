# Per-chain summary of one S4 MVN mixture fit, refitted with the exact harness
# call (same data seed and fit seed), to see why a fit failed the protocol 4.4
# convergence rule. Supersedes 20261214_0535_s4_chain_diag.R (a scratch copy).
#
#   Rscript <this script> <P1|P2> <rep> <j> <data_dir> <out_dir>
#
# j is the mixture's position in the harness list: 1 M1 batchmix-MVN,
# 3 M3 no correction-MVN, 5 M5 ComBat -> MVN. Saves the fit to out_dir and
# prints, per chain: mean observed log-likelihood, share of items allocated to
# the positive class (labelled items included), class means and SDs; then the
# convergence-rule result.

args <- commandArgs(TRUE)
mech <- args[1]; rep <- as.integer(args[2]); j <- as.integer(args[3]); data_dir <- args[4]; out_dir <- args[5]
if (!j %in% c(1L, 3L, 5L)) stop("j must be 1, 3 or 5 (the MVN arms)")
sc <- file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))),
                "20261213_2122_s4_replicate.R")
e <- new.env(); od <- setwd(dirname(sc))
src <- sub("^here <- scriptDir\\(\\)", "here <- getwd()", readLines(sc)); eval(parse(text = src), envir = e); setwd(od)

prep <- e$prepare(data_dir)
seed <- e$dataSeed(mech, rep); set.seed(seed); d <- e$generate(prep, e$mechanisms[[mech]], 100L)
X <- d$X; unl <- which(d$fixed == 0); one <- rep(1L, nrow(X))
a <- switch(as.character(j), "1" = list(X, d$batch_IDs), "3" = list(X, one), "5" = list(e$s1$combat(X, d$batch_IDs), one))
fit <- e$s1$fitMixture(a[[1]], a[[2]], d, "MVN", seed + 100 * j,
                       list(n_iter = 20000L, thin = 20L, n_chains = 4L), list(labels_inform_weights = FALSE))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- file.path(out_dir, sprintf("chain_diag_%s_%d_M%d.rds", mech, rep, j))
if (file.exists(out)) stop("Refusing to overwrite ", out)
saveRDS(fit, out)

k <- fit$keep; ch <- fit$chains
cat(mech, rep, "M", j, " true theta", round(mean(d$group_IDs[unl] == 2), 3), "\n")
for (c in seq_along(ch)) {
  x <- ch[[c]]; mu <- x$means[, , k]; cv <- x$covariance[, , k] # covariance is P x (P K) x draws
  cat(sprintf(" chain %d: obsLL %8.1f (sd %5.1f) pos.share %.3f | mu1 (%.2f, %.2f) mu2 (%.2f, %.2f) | sd1 (%.2f, %.2f) sd2 (%.2f, %.2f)\n",
    c, mean(x$observed_likelihood[k]), sd(x$observed_likelihood[k]), mean(x$samples[k, ] == 1),
    mean(mu[1, 1, ]), mean(mu[2, 1, ]), mean(mu[1, 2, ]), mean(mu[2, 2, ]),
    mean(sqrt(cv[1, 1, ])), mean(sqrt(cv[2, 2, ])), mean(sqrt(cv[1, 3, ])), mean(sqrt(cv[2, 4, ]))))
}
r <- e$s1$applyConvergenceRule(ch, k, unl)
cat(sprintf(" rule: %s | rhat_ll %.3f ess_ll %.0f rhat_theta %.3f ess_theta %.0f\n",
            r$status, r$rhat_ll, r$ess_ll, r$rhat_theta, r$ess_theta))
