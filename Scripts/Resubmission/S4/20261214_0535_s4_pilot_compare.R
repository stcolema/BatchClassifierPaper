# Old (975b239, prior-draw start) vs new (4841f9a, labelled-moment start) S4 pilot, same seeds.
args <- commandArgs(TRUE); old_dir <- args[1]; new_dir <- args[2]; out <- args[3]
load1 <- function(d, tag) {
  fs <- list.files(d, "^s4_.*_rep[0-9]+\\.rds$", full.names = TRUE); r <- lapply(fs, readRDS)
  res <- do.call(rbind, lapply(r, `[[`, "results")); dg <- do.call(rbind, lapply(r, `[[`, "diagnostics"))
  res$build <- tag; dg$build <- tag; list(res = res, dg = dg)
}
o <- load1(old_dir, "old"); n <- load1(new_dir, "new")
key <- c("scenario", "rep", "method")
th <- function(x) { y <- x$res[x$res$estimand == "E3_theta", ]; y$theta_err <- y$estimate - y$truth; y[, c(key, "theta_err")] }
br <- function(x) { y <- x$res[x$res$estimand == "E1_brier", ]; y$brier <- y$estimate; y[, c(key, "brier")] }
per <- function(x) Reduce(function(a, b) merge(a, b, by = key), list(x$dg[, c(key, "status", "n_kept", "rhat_ll", "ess_ll", "elapsed")], th(x), br(x)))
po <- per(o); pn <- per(n)
both <- merge(po, pn, by = key, suffixes = c("_old", "_new"))
both <- both[order(both$scenario, both$method, both$rep), ]
write.csv(both, paste0(out, "_paired.csv"), row.names = FALSE)
mix <- !is.na(both$status_old)
bad <- function(s, e) s == "failed" | abs(e) > 0.05
cat("Replicates paired:", length(unique(paste(both$scenario, both$rep))), "\n\n")
cat("Mixture fits: status old (rows) x new (cols)\n"); print(table(old = both$status_old[mix], new = both$status_new[mix]))
for (s in c("P1", "P2")) { cat("\n", s, " status by method (old -> new: converged/partial/failed)\n", sep = "")
  m <- both[mix & both$scenario == s, ]
  print(do.call(rbind, lapply(split(m, m$method), function(z) data.frame(
    old = paste(table(factor(z$status_old, c("converged", "partial", "failed"))), collapse = "/"),
    new = paste(table(factor(z$status_new, c("converged", "partial", "failed"))), collapse = "/"),
    bad_old = sum(bad(z$status_old, z$theta_err_old)), bad_new = sum(bad(z$status_new, z$theta_err_new)),
    maxabs_err_old = round(max(abs(z$theta_err_old)), 3), maxabs_err_new = round(max(abs(z$theta_err_new)), 3),
    brier_old = round(mean(z$brier_old), 4), brier_new = round(mean(z$brier_new), 4),
    time_new = round(median(z$elapsed_new)))))) }
cat("\nClassifier Brier identical old vs new:", isTRUE(all.equal(both$brier_old[!mix], both$brier_new[!mix])), "\n")
cat("\nBad mixture fits in new build (failed or |theta err| > 0.05):\n")
print(both[mix & bad(both$status_new, both$theta_err_new), c(key, "status_old", "theta_err_old", "status_new", "n_kept_new", "rhat_ll_new", "ess_ll_new", "theta_err_new")], row.names = FALSE, digits = 3)
cat("\nPaired Brier difference M2 - M6\n")
for (b in c("old", "new")) for (s in c("P1", "P2")) {
  z <- both[both$scenario == s, ]; m2 <- z[z$method == "M2_batchmix_mvt", ]; m6 <- z[z$method == "M6_combat_mvt", ]
  d <- merge(m2, m6, by = "rep")[[paste0("brier_", b, ".x")]] - merge(m2, m6, by = "rep")[[paste0("brier_", b, ".y")]]
  cat(sprintf("  %s %s: n=%d mean=%.4f sd=%.4f median=%.4f  n_needed(MCSE 0.002)=%d  MCSE at 500=%.4f\n", b, s, length(d), mean(d), sd(d), median(d), ceiling((sd(d) / 0.002)^2), sd(d) / sqrt(500)))
}
