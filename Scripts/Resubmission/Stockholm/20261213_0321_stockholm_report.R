# Tables and figures for the Stockholm rerun (protocol section 9).
#
# Replaces swedenHyperParameterAndSeroprevalencePlot.R,
# swedenPlotAllModelsSeroprevalence.R, swedenOtherModelsSeroEst.R and the
# summary parts of swedenPatient4Validation.R.
#
# Usage:
#   Rscript 20261213_0321_stockholm_report.R <data_dir> <results_dir> <out_prefix>
#     [estimates_csv] [main_spec=mvt_labels_out]
#
#   results_dir holds stockholm_<spec>.rds from the fit script.
#   estimates_csv is estimates.csv from github.com/chr1swallace/seroprevalence-paper
#   (the published Castro Dopico et al. estimates); omit it to skip the
#   comparison. Refuses to overwrite existing outputs.
#
# Supersedes 20261213_0125 by adding:
#   - fits from 20261213_0320_stockholm_fit.R, alongside 0125 ones (each
#     specification may appear once; the 0320 script reproduces the 0125
#     chains for every specification the two share);
#   - <out_prefix>_ppc_density_<spec>.png for each fit that saved replicated
#     datasets: per batch, the density of observed log SPIKE and log RBD
#     against 20 replicates, with the intermediate interval marked;
#   - <out_prefix>_interaction.csv for fits with the class x batch term:
#     posterior of gamma_kb per class, batch and feature.
#
# The 0125 version superseded 20261213_0107 in making mvt_labels_out the default main
# specification (the figures and Patient 4 table use it) and in accepting
# fits from 20261213_0125_stockholm_fit.R only.
#
# The 0107 version superseded 20261213_0030 only in adding <out_prefix>_batch_weights.csv:
# for each specification and batch, the share of the batch that is labelled
# (controls and known positives), the observed share of labelled positives,
# and the posterior of the batch's seropositive class proportion. With
# labels_inform_weights = FALSE that proportion describes the unlabelled
# items only; with the default it describes the whole batch, controls
# included.
#
# Seroprevalence. Two weekly quantities are reported, and they answer
# different questions:
#   share:      the posterior share of the people sampled that week who are
#               seropositive (finite-population; its interval reflects
#               classification uncertainty only);
#   prevalence: the population proportion, drawing p_w ~ Beta(1 + n_pos,
#               1 + n_w - n_pos) for each posterior draw of n_pos and pooling
#               the draws (a uniform prior, sampling and classification
#               uncertainty together).
# The prevalence interval is the one comparable with published intervals.
# v2 reported neither: its "95% credible intervals" were Wald binomial
# intervals, p +/- 1.96 sqrt(p (1 - p) / N), around the posterior mean of a
# single chain, which ignore classification uncertainty and go negative near 0.
#
# "Combined" pools blood donors and pregnant volunteers sampled in the same
# week, as v2 did. Week 14 has blood donors only.

suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 20261213_0321_stockholm_report.R <data_dir> <results_dir> ",
       "<out_prefix> [estimates_csv] [main_spec=mvt_labels_out]")
}
data_dir <- args[1]
results_dir <- args[2]
out_prefix <- args[3]
estimates_csv <- if (length(args) >= 4 && nzchar(args[4])) args[4] else NA
main_spec <- if (length(args) >= 5) args[5] else "mvt_labels_out"

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
data_script <- "20261213_0030_stockholm_data.R"
source(file.path(script_dir, data_script))

outPath <- function(suffix) {
  f <- paste0(out_prefix, suffix)
  if (file.exists(f)) stop("Refusing to overwrite ", f)
  f
}

files <- list.files(results_dir, pattern = "^stockholm_.*\\.rds$", full.names = TRUE)
files <- files[!grepl("_chains\\.rds$", files)]
fits <- lapply(files, readRDS)
names(fits) <- vapply(fits, `[[`, "", "spec")
if (anyDuplicated(names(fits))) stop("A specification appears more than once in ", results_dir)
stopifnot(main_spec %in% names(fits))
fit_data <- vapply(fits, function(f) if (is.null(f$data_info$data_script)) NA_character_ else f$data_info$data_script, "")
if (!all(fit_data %in% data_script)) {
  stop("Every fit must use ", data_script, "; found: ", paste(unique(fit_data), collapse = ", "))
}
fit_scripts <- vapply(fits, function(f) if (is.null(f$fit_script)) NA_character_ else f$fit_script, "")
if (!all(fit_scripts %in% c("20261213_0125_stockholm_fit.R", "20261213_0320_stockholm_fit.R"))) {
  stop("Every fit must come from the 0125 or 0320 fit script; found: ",
       paste(unique(fit_scripts), collapse = ", "))
}
d <- loadStockholm(data_dir, deduplicate = fits[[main_spec]]$data_info$deduplicated)

ci <- function(x, p = c(0.025, 0.975)) stats::quantile(x, p, names = FALSE)

# ---- Convergence -------------------------------------------------------------

convergence <- do.call(rbind, lapply(fits, function(f) {
  cv <- f$convergence
  data.frame(spec = f$spec, status = cv$status, chains_kept = paste(cv$kept, collapse = " "),
             rhat_ll = cv$rhat_ll, ess_ll = cv$ess_ll, rhat_theta = cv$rhat_theta,
             ess_theta = cv$ess_theta, n_iter = f$mcmc$n_iter, thin = f$mcmc$thin,
             minutes = f$elapsed / 60, batchmix = f$batchmix_version,
             batchmix_sha = f$batchmix_sha)
}))
utils::write.csv(convergence, outPath("_convergence.csv"), row.names = FALSE)

# ---- Weekly and overall seroprevalence ---------------------------------------

prevalenceDraws <- function(share, n) {
  n_pos <- round(share * n)
  stats::rbeta(length(n_pos), 1 + n_pos, 1 + n - n_pos)
}

set.seed(9e7)
seroprev <- do.call(rbind, lapply(fits, function(f) {
  do.call(rbind, lapply(names(f$weekly), function(pop) {
    w <- f$weekly[[pop]]
    one <- function(week, n, share) {
      prev <- prevalenceDraws(share, n)
      data.frame(spec = f$spec, population = pop, week = week, n = n,
                 share_mean = mean(share), share_lower = ci(share)[1], share_upper = ci(share)[2],
                 prev_mean = mean(prev), prev_lower = ci(prev)[1], prev_upper = ci(prev)[2])
    }
    rbind(
      do.call(rbind, lapply(seq_along(w$week), function(i) one(as.character(w$week[i]), w$n[i], w$share[, i]))),
      one("overall", w$overall_n, w$overall_share)
    )
  }))
}))

if (!is.na(estimates_csv)) {
  pub <- utils::read.csv(estimates_csv, stringsAsFactors = FALSE)
  pub$week <- ifelse(pub$Week == "Combined", "overall", sub("^Wk", "", pub$Week))
  pub <- data.frame(population = pub$type, week = pub$week, published_n = pub$N,
                    published = pub$estimate, published_lower = pub$lower.ci,
                    published_upper = pub$upper.ci)
  seroprev <- merge(seroprev, pub, by = c("population", "week"), all.x = TRUE, sort = FALSE)
}
seroprev <- seroprev[order(seroprev$spec, seroprev$population,
                           suppressWarnings(as.numeric(seroprev$week))), ]
utils::write.csv(seroprev, outPath("_seroprevalence.csv"), row.names = FALSE)

# ---- Batch parameters, posterior predictive checks, Patient 4 ----------------

batch_par <- do.call(rbind, lapply(fits, function(f) {
  sh <- f$parameters$batch_shift
  sc <- f$parameters$batch_scale
  do.call(rbind, lapply(seq_len(dim(sh)[1]), function(p) do.call(rbind, lapply(seq_len(dim(sh)[2]), function(b) {
    data.frame(spec = f$spec, feature = FEATURES[p], batch = b, batch_name = f$data_info$batch_levels[b],
               shift_mean = mean(sh[p, b, ]), shift_lower = ci(sh[p, b, ])[1], shift_upper = ci(sh[p, b, ])[2],
               scale_mean = mean(sc[p, b, ]), scale_lower = ci(sc[p, b, ])[1], scale_upper = ci(sc[p, b, ])[2])
  }))))
}))
utils::write.csv(batch_par, outPath("_batch_parameters.csv"), row.names = FALSE)

SEROPOSITIVE <- 2L # class index, as in the fit script

# Batch class proportions. Under global weights every batch shares one
# proportion, read from `weights`.
batch_w <- do.call(rbind, lapply(fits, function(f) {
  global <- identical(f$settings$batch_weight_prior, "global")
  do.call(rbind, lapply(seq_along(d$batch_levels), function(b) {
    in_b <- d$batch == b
    w <- if (global) f$parameters$weights[, SEROPOSITIVE] else f$parameters$w_batch[b, SEROPOSITIVE, ]
    data.frame(spec = f$spec,
               labels_inform_weights = !isFALSE(f$settings$labels_inform_weights),
               batch = b, batch_name = d$batch_levels[b], n = sum(in_b),
               share_labelled = mean(d$fixed[in_b] == 1),
               share_labelled_positive = mean(d$fixed[in_b] == 1 & d$labels[in_b] == SEROPOSITIVE),
               w_pos_mean = mean(w), w_pos_lower = ci(w)[1], w_pos_upper = ci(w)[2])
  }))
}))
utils::write.csv(batch_w, outPath("_batch_weights.csv"), row.names = FALSE)

ppc <- do.call(rbind, lapply(fits, function(f) cbind(spec = f$spec, f$ppc)))
ppc$batch_name <- d$batch_levels[ppc$batch]
# Flags only: with 7 batches x 9 statistics per spec, some extreme p-values
# are expected by chance, and the statistics are not independent.
ppc$extreme <- ppc$ppp < 0.025 | ppc$ppp > 0.975
utils::write.csv(ppc, outPath("_ppc.csv"), row.names = FALSE)

patient4 <- do.call(rbind, lapply(fits, function(f) {
  p4 <- f$patient4
  data.frame(spec = f$spec, batches = paste(d$batch_levels[p4$batches], collapse = " vs "),
             n = paste(p4$n, collapse = " vs "),
             distance_observed = p4$distance_observed,
             distance_shift_mean = mean(p4$distance_shift),
             distance_shift_lower = ci(p4$distance_shift)[1],
             distance_shift_upper = ci(p4$distance_shift)[2],
             distance_full_mean = mean(p4$distance_full),
             distance_full_lower = ci(p4$distance_full)[1],
             distance_full_upper = ci(p4$distance_full)[2],
             sd_ratio_spike = mean(p4$sd_ratio_full[, 1]),
             sd_ratio_rbd = mean(p4$sd_ratio_full[, 2]))
}))
utils::write.csv(patient4, outPath("_patient4.csv"), row.names = FALSE)

# ---- Classifier comparators (ported from swedenOtherModelsSeroEst.R) ---------
#
# Trained on the controls, applied to the sampled people. "LR scaled" is the
# v2 "LR - BC": logistic regression on data standardised within each batch.
# It was not ComBat. "ComBat LR" applies sva::ComBat (mod = NULL) first.
# Both corrections assume batches differ only technically; here they differ
# in composition (batch COVID+ holds 116 COVID patients and 13 controls;
# 201007 holds 33 COVID patients, 332 controls and no sampled people), so
# both remove biological signal along with the batch effect. They are included because they
# are the two-step practice the paper argues against, not as fair baselines.
# Point estimates only; no uncertainty is propagated for these methods.

comparators <- local({
  train <- which(d$fixed == 1)
  test <- which(d$type %in% c("Blood donors", "Pregnant volunteers"))
  y <- factor(d$labels[train] == 2, levels = c(FALSE, TRUE), labels = c("neg", "pos"))
  scaled <- d$X
  for (b in unique(d$batch)) scaled[d$batch == b, ] <- scale(d$X[d$batch == b, ])
  combat <- t(sva::ComBat(dat = t(d$X), batch = d$batch, mod = NULL, par.prior = TRUE))
  colnames(combat) <- colnames(scaled) <- FEATURES

  fitProb <- function(method, X) {
    set.seed(1)
    tr <- data.frame(X[train, , drop = FALSE], Labels = y)
    te <- data.frame(X[test, , drop = FALSE])
    switch(method,
      LR = stats::predict(stats::glm(Labels ~ ., family = binomial, data = tr), te, type = "response"),
      SVM = kernlab::predict(kernlab::ksvm(Labels ~ ., data = tr, prob.model = TRUE), te, type = "probabilities")[, "pos"],
      RF = stats::predict(randomForest::randomForest(Labels ~ ., data = tr), te, type = "prob")[, "pos"]
    )
  }
  probs <- list(
    "LR" = fitProb("LR", d$X), "SVM" = fitProb("SVM", d$X), "RF" = fitProb("RF", d$X),
    "LR scaled" = fitProb("LR", scaled), "ComBat LR" = fitProb("LR", combat)
  )
  pops <- list("Blood donors" = d$type[test] == "Blood donors",
               "Pregnant volunteers" = d$type[test] == "Pregnant volunteers",
               "Combined" = rep(TRUE, length(test)))
  do.call(rbind, lapply(names(probs), function(meth) do.call(rbind, lapply(names(pops), function(pop) {
    j <- pops[[pop]]
    wk <- d$week[test][j]
    pr <- probs[[meth]][j]
    rbind(
      data.frame(method = meth, population = pop, week = as.character(sort(unique(wk))),
                 n = as.vector(table(wk)),
                 mean_probability = as.vector(tapply(pr, wk, mean)),
                 hard_share = as.vector(tapply(pr > 0.5, wk, mean))),
      data.frame(method = meth, population = pop, week = "overall", n = length(pr),
                 mean_probability = mean(pr), hard_share = mean(pr > 0.5))
    )
  }))))
})
utils::write.csv(comparators, outPath("_comparators.csv"), row.names = FALSE)

# ---- Figures -----------------------------------------------------------------
#
# Two categorical slots (blue #257de0, orange #f47230), validated with the
# dataviz palette checker: CVD and normal-vision separation pass; orange is
# below 3:1 contrast on white, so marks also differ in shape and every value
# is in the CSV tables above.

ink <- "#191919"
ink2 <- "#666666"
theme_paper <- theme_minimal(base_size = 9) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#e6e6e6", linewidth = 0.3),
        legend.position = "top", legend.title = element_blank(),
        strip.text = element_text(colour = ink, hjust = 0, face = "bold"))

fig <- seroprev[seroprev$spec == main_spec & seroprev$week != "overall" &
                seroprev$population %in% c("Blood donors", "Pregnant volunteers"), ]
fig_long <- data.frame(population = fig$population, week = as.numeric(fig$week),
                       source = "batchmix (MVT)", estimate = fig$prev_mean,
                       lower = fig$prev_lower, upper = fig$prev_upper)
if (!is.na(estimates_csv)) {
  fig_long <- rbind(fig_long, data.frame(population = fig$population, week = as.numeric(fig$week),
                                         source = "Castro Dopico et al.", estimate = fig$published,
                                         lower = fig$published_lower, upper = fig$published_upper))
}
fig_long$source <- factor(fig_long$source, levels = c("batchmix (MVT)", "Castro Dopico et al."))
p1 <- ggplot(fig_long, aes(week, estimate, ymin = lower, ymax = upper, colour = source, shape = source)) +
  geom_linerange(position = position_dodge(width = 0.7), linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.7), size = 1.6, stroke = 0.6, fill = "white") +
  facet_wrap(~population, ncol = 1) +
  scale_colour_manual(values = c("#257de0", "#f47230"), drop = FALSE) +
  scale_shape_manual(values = c(16, 24), drop = FALSE) +
  scale_y_continuous("Seroprevalence (95% interval)", labels = function(x) paste0(100 * x, "%"),
                     limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous("Week of 2020", breaks = seq(15, 50, 5)) +
  theme_paper
ggsave(outPath("_seroprevalence.pdf"), p1, width = 6.5, height = 4.5)
ggsave(outPath("_seroprevalence.png"), p1, width = 6.5, height = 4.5, dpi = 300, bg = "white")

p4 <- fits[[main_spec]]$patient4
p4_batch <- factor(d$batch_levels[d$patient4$batch])
p4Panel <- function(label, Z) {
  data.frame(panel = label, SPIKE = Z[, 1], RBD = Z[, 2], batch = p4_batch)
}
p4_df <- rbind(
  p4Panel("Observed", d$patient4$X),
  p4Panel("Shift removed", p4$corrected_shift_mean),
  p4Panel("batchmix corrected (conditional mean)", p4$corrected_full_mean)
)
p4_df$panel <- factor(p4_df$panel, levels = unique(p4_df$panel))
p2 <- ggplot(p4_df, aes(SPIKE, RBD, colour = batch, shape = batch)) +
  geom_point(size = 1.8, stroke = 0.6) +
  facet_wrap(~panel, nrow = 1) +
  scale_colour_manual(values = c("#257de0", "#f47230")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "log SPIKE", y = "log RBD",
       caption = sprintf("Patient 4: %d samples in %s, %d in %s. Posterior means of the corrected values.",
                         p4$n[1], d$batch_levels[p4$batches[1]], p4$n[2], d$batch_levels[p4$batches[2]])) +
  theme_paper + theme(plot.caption = element_text(colour = ink2, hjust = 0))
ggsave(outPath("_patient4.pdf"), p2, width = 6.5, height = 2.8)
ggsave(outPath("_patient4.png"), p2, width = 6.5, height = 2.8, dpi = 300, bg = "white")

# ---- Interaction term -----------------------------------------------------------

inter <- do.call(rbind, lapply(fits, function(f) {
  g <- f$parameters$gamma
  if (is.null(g)) return(NULL)
  K <- 2; B <- length(d$batch_levels)
  do.call(rbind, lapply(seq_len(B), function(b) do.call(rbind, lapply(seq_len(K), function(k) {
    do.call(rbind, lapply(seq_along(FEATURES), function(p) {
      x <- g[p, (k - 1) + K * (b - 1) + 1, ]
      data.frame(spec = f$spec, batch = b, batch_name = d$batch_levels[b],
                 class = if (k == SEROPOSITIVE) "seropositive" else "seronegative",
                 feature = FEATURES[p], gamma_mean = mean(x),
                 gamma_lower = ci(x)[1], gamma_upper = ci(x)[2])
    }))
  }))))
}))
if (!is.null(inter)) utils::write.csv(inter, outPath("_interaction.csv"), row.names = FALSE)

# ---- Graphical posterior predictive check -----------------------------------------

for (f in fits) {
  draws <- attr(f$ppc, "draws")
  if (is.null(draws)) next
  mid <- attr(f$ppc, "mid")
  long <- function(X, id) {
    do.call(rbind, lapply(seq_along(FEATURES), function(p) {
      data.frame(id = id, feature = paste("log", FEATURES[p]), batch = d$batch_levels[d$batch],
                 value = X[, p])
    }))
  }
  rep_df <- do.call(rbind, lapply(seq_along(draws), function(i) long(draws[[i]], i)))
  obs_df <- long(d$X, 0)
  mid_df <- data.frame(feature = paste("log", FEATURES), lo = mid[1, ], hi = mid[2, ])
  p3 <- ggplot() +
    geom_rect(data = mid_df, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf),
              fill = "#f2f2f2", inherit.aes = FALSE) +
    geom_density(data = rep_df, aes(value, group = id), colour = "#257de0",
                 alpha = 0.25, linewidth = 0.2, bounds = c(-Inf, Inf)) +
    geom_density(data = obs_df, aes(value), colour = ink, linewidth = 0.5) +
    facet_grid(batch ~ feature, scales = "free_y") +
    labs(x = NULL, y = "Density",
         title = paste0("Posterior predictive check, ", f$spec),
         subtitle = "Observed (black) against 20 replicated datasets (blue). Grey band: between the labelled negatives' 99th\npercentile and the labelled positives' 1st percentile.") +
    theme_paper + theme(strip.text.y = element_text(angle = 0), panel.grid.major.y = element_blank(),
                        axis.text.y = element_blank())
  ggsave(outPath(paste0("_ppc_density_", f$spec, ".png")), p3, width = 6.5, height = 8, dpi = 300, bg = "white")
}

message("Wrote ", out_prefix, "_{convergence,seroprevalence,batch_parameters,ppc,patient4,comparators,interaction}.csv and figures.")
