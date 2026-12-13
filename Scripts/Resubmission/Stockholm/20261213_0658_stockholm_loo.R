# PSIS-LOO comparison of Stockholm fits (Vehtari, Gelman and Gabry 2017).
#
# Needs fits from 20261213_0320_stockholm_fit.R run with save_chains = TRUE:
# <fit_dir>/stockholm_<spec>.rds (summary) and stockholm_<spec>_chains.rds.
# Uses the chains the section 4.4 rule kept and the same retained draws as the
# summary (second half of each chain).
#
# Every model compared must have the same labelled items, so the pointwise
# terms are comparable item by item. Labelled items contribute log f(x | label)
# under labels_inform_weights = FALSE, unlabelled items the mixture density,
# so the comparison is reported for all items and separately for each group.
#
# What leave-one-out means here: the item's batch stays in the fit, so this
# scores prediction of a new item from a batch already seen, not a new batch.
#
# Usage:
#   Rscript 20261213_0658_stockholm_loo.R <data_dir> <fit_dir> <out_prefix> <spec1,spec2,...>
#
# Output: <out_prefix>_loo.csv (one row per spec), <out_prefix>_loo_compare.csv
# (differences from the best spec, by item group and by batch) and
# <out_prefix>_loo_pointwise.rds.

suppressPackageStartupMessages({
  library(batchmix)
  library(loo)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 20261213_0658_stockholm_loo.R <data_dir> <fit_dir> <out_prefix> <spec1,spec2,...>")
}
data_dir <- args[1]
fit_dir <- args[2]
out_prefix <- args[3]
spec_names <- strsplit(args[4], ",", fixed = TRUE)[[1]]
if (length(spec_names) < 2) stop("Give at least two specs to compare.")

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "20261213_0030_stockholm_data.R"))
d <- loadStockholm(data_dir)

fits <- lapply(spec_names, function(sp) {
  s <- readRDS(file.path(fit_dir, paste0("stockholm_", sp, ".rds")))
  if (!identical(s$fit_script, "20261213_0320_stockholm_fit.R")) {
    stop(sp, ": fitted by ", s$fit_script, ", expected 20261213_0320_stockholm_fit.R.")
  }
  ch <- readRDS(file.path(fit_dir, paste0("stockholm_", sp, "_chains.rds")))
  # `[` drops the batchmix_fit_list class, which pointwiseLogLik() needs to
  # see several chains rather than one.
  list(summary = s, chains = structure(unclass(ch)[s$convergence$kept], class = class(ch)))
})
names(fits) <- spec_names

pointwise <- lapply(spec_names, function(sp) {
  f <- fits[[sp]]
  thin <- f$chains[[1]]$thin
  burn <- (f$summary$keep[1] - 1) * thin
  ll <- pointwiseLogLik(f$chains, d$X, d$batch, burn = burn, fixed = d$fixed)
  if (nrow(ll) != length(f$summary$keep) * length(f$chains)) {
    stop(sp, ": ", nrow(ll), " draws, expected ", length(f$summary$keep) * length(f$chains), ".")
  }
  r_eff <- relative_eff(exp(ll), chain_id = attr(ll, "chain_id"))
  lo <- loo(ll, r_eff = r_eff)
  message(sp, ": elpd_loo ", round(lo$estimates["elpd_loo", "Estimate"], 1),
          " (SE ", round(lo$estimates["elpd_loo", "SE"], 1), "), p_loo ",
          round(lo$estimates["p_loo", "Estimate"], 1), ", Pareto k > 0.7: ",
          sum(lo$diagnostics$pareto_k > 0.7))
  list(loo = lo, ll_sum_mean = mean(rowSums(ll)))
})
names(pointwise) <- spec_names

summary_tab <- do.call(rbind, lapply(spec_names, function(sp) {
  lo <- pointwise[[sp]]$loo
  k <- lo$diagnostics$pareto_k
  data.frame(
    spec = sp,
    status = fits[[sp]]$summary$convergence$status,
    chains_kept = paste(fits[[sp]]$summary$convergence$kept, collapse = " "),
    n_draws = length(fits[[sp]]$summary$keep) * length(fits[[sp]]$chains),
    elpd_loo = lo$estimates["elpd_loo", "Estimate"],
    elpd_loo_se = lo$estimates["elpd_loo", "SE"],
    p_loo = lo$estimates["p_loo", "Estimate"],
    mean_loglik = pointwise[[sp]]$ll_sum_mean,
    k_over_0.5 = sum(k > 0.5), k_over_0.7 = sum(k > 0.7), k_over_1 = sum(k > 1),
    k_max = max(k)
  )
}))

# Differences from the best spec (highest total elpd_loo), item by item, with
# the usual SE: sqrt(n) * sd of the pointwise differences.
elpd_i <- sapply(spec_names, function(sp) pointwise[[sp]]$loo$pointwise[, "elpd_loo"])
best <- spec_names[which.max(colSums(elpd_i))]
groups <- c(list(all = rep(TRUE, nrow(d$X)),
                 unlabelled = d$fixed == 0,
                 labelled = d$fixed == 1),
            setNames(lapply(seq_along(d$batch_levels), function(b) d$batch == b),
                     paste0("batch_", d$batch_levels)))
compare_tab <- do.call(rbind, lapply(names(groups), function(g) {
  idx <- groups[[g]]
  do.call(rbind, lapply(spec_names, function(sp) {
    diff <- elpd_i[idx, sp] - elpd_i[idx, best]
    data.frame(group = g, n = sum(idx), spec = sp, reference = best,
               elpd_diff = sum(diff),
               se_diff = if (sp == best) 0 else sqrt(sum(idx)) * stats::sd(diff))
  }))
}))

utils::write.csv(summary_tab, paste0(out_prefix, "_loo.csv"), row.names = FALSE)
utils::write.csv(compare_tab, paste0(out_prefix, "_loo_compare.csv"), row.names = FALSE)
saveRDS(list(loo = lapply(pointwise, `[[`, "loo"), loo_script = "20261213_0658_stockholm_loo.R",
             batchmix_version = as.character(utils::packageVersion("batchmix")),
             loo_version = as.character(utils::packageVersion("loo"))),
        paste0(out_prefix, "_loo_pointwise.rds"))
print(loo_compare(lapply(pointwise, `[[`, "loo")))
message("Wrote ", out_prefix, "_{loo,loo_compare}.csv and _loo_pointwise.rds")
