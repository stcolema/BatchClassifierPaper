# Fit batchmix 3.x to the Stockholm ELISA data (protocol section 9).
#
# Replaces Scripts/Sweden/swedenModelling.R. Each specification is fitted with
# n_chains chains, the S1 convergence rule is applied, and a compact summary
# is saved (full chains take a few hundred MB per chain at the default settings and
# are kept only if asked).
#
# Usage:
#   Rscript 20261213_0320_stockholm_fit.R <data_dir> <out_dir> [specs=all]
#     [n_iter=50000] [thin=50] [n_chains=4] [save_chains=FALSE]
#
#   specs is "all" or a comma-separated subset of names(specs) below.
#   Set BATCHMIX_SHA in the environment to record the package commit.
#
# Output: <out_dir>/stockholm_<spec>.rds. Existing outputs are skipped.
#
# Supersedes 20261213_0125 by adding, without changing any earlier result:
#   - mvt_labels_out_interaction, the main analysis plus the class x batch
#     interaction (protocol section 10 item 8), at the end of the list so
#     every earlier specification keeps its seed and its draws;
#   - a targeted posterior predictive statistic, mid_share: the share of a
#     batch's values between the 99th percentile of the labelled negatives
#     and the 1st percentile of the labelled positives, per feature. These
#     intermediate values are the ones whose classification sets prevalence
#     (Gelman et al., BDA3, ch. 6: choose test quantities that bear on the
#     inference);
#   - 20 replicated datasets saved for graphical checks (ppc_draws);
#   - interaction draws (gamma) and Patient 4's shift-only correction made
#     class-specific, x - (mean_sum_kb - mu_k), which equals x - m_b when
#     there is no interaction term.
# Run with the same batchmix commit, the 0125 specifications give the same
# chains as under 0125.
#
# The 0125 version superseded 20261213_0107. mvt_labels_out is now the main analysis (decided
# 13 December 2026), and the prior and likelihood sensitivity analyses are
# taken around it rather than around mvt_default. The specification list and
# so the seeds differ from 0107; do not mix outputs of the two (none had been
# run), and the 0125 report refuses to.
#
# The 0107 version superseded 20261213_0030 only in adding two specifications in which the
# labelled controls do not count towards the class proportions
# (labels_inform_weights = FALSE; needs batchmix commit a11bf9f or later
# on branch claude/sweet-dirac-ta9h5y). The controls are sera added to each
# batch because of their class, so their share of a batch says nothing about
# the class mix of the people sampled in it; by default batchmix counts them
# anyway. The first six specifications, their seeds and the data script are
# unchanged, so their results are interchangeable with the 0030 ones.
#
# Changes from v2:
#   - one measurement per control serum; v2 counted 309 repeat measurements
#     of 109 sera as separate controls;
#   - batchmix 3.x defaults (partial-pooling batch weights, sampled shift
#     scale, auto-tuned proposals, location translation move) replace the v2
#     hand-set proposal windows and the m_scale x (rho, theta) grid;
#   - 4 chains with the S1 convergence rule replace manual chain selection
#     and the single chain (chain 3) used for the v2 seroprevalence figure;
#   - Patient 4 is corrected on log SPIKE / log RBD, the modelled scale, with
#     the 3.x corrected-data formula (see correctPatient4 below);
#   - posterior predictive checks per batch are added.

suppressPackageStartupMessages(library(batchmix))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 20261213_0320_stockholm_fit.R <data_dir> <out_dir> ",
       "[specs=all] [n_iter=50000] [thin=50] [n_chains=4] [save_chains=FALSE]")
}
data_dir <- args[1]
out_dir <- args[2]
spec_arg <- if (length(args) >= 3) args[3] else "all"
mcmc <- list(
  n_iter = if (length(args) >= 4) as.integer(args[4]) else 50000L,
  thin = if (length(args) >= 5) as.integer(args[5]) else 50L,
  n_chains = if (length(args) >= 6) as.integer(args[6]) else 4L
)
save_chains <- length(args) >= 7 && as.logical(args[7])

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
data_script <- "20261213_0030_stockholm_data.R"
source(file.path(script_dir, data_script))

# Main analysis: mvt_labels_out, MVT with the controls excluded from the
# class proportions, since they were added to each batch because of their
# class. Each sensitivity analysis changes one thing from it: MVN likelihood;
# global class weights; shift-prior scale fixed at two values; batch-scale
# concentration held fixed; controls counted towards the proportions
# (mvt_default, the batchmix default); and both global weights and controls
# counted (mvt_global, the closest 3.x analogue of the v2 model).
specs <- list(
  mvt_labels_out        = list(type = "MVT", labels_inform_weights = FALSE),
  mvn_labels_out        = list(type = "MVN", labels_inform_weights = FALSE),
  mvt_global_labels_out = list(type = "MVT", batch_weight_prior = "global",
                               labels_inform_weights = FALSE),
  mvt_labels_out_mscale_0.1  = list(type = "MVT", labels_inform_weights = FALSE, m_scale = 0.1),
  mvt_labels_out_mscale_0.01 = list(type = "MVT", labels_inform_weights = FALSE, m_scale = 0.01),
  mvt_labels_out_fixed_sscale = list(type = "MVT", labels_inform_weights = FALSE,
                                     sample_s_scale = FALSE),
  mvt_default           = list(type = "MVT"),
  mvt_global            = list(type = "MVT", batch_weight_prior = "global"),
  mvt_labels_out_interaction = list(type = "MVT", labels_inform_weights = FALSE,
                                    include_interaction = TRUE)
)
run_specs <- if (spec_arg == "all") names(specs) else strsplit(spec_arg, ",")[[1]]
stopifnot(all(run_specs %in% names(specs)))
if (!"labels_inform_weights" %in% names(formals(batchmix::runBatchMix))) {
  stop("This batchmix has no labels_inform_weights argument; install it from ",
       "branch claude/sweet-dirac-ta9h5y.")
}
fit_script <- "20261213_0320_stockholm_fit.R"

# Seeds follow the protocol's scheme with study = 9 (protocol section 9).
specSeed <- function(spec) 9e7 + match(spec, names(specs))

SEROPOSITIVE <- 2L # class index (1-based); allocations are 0-based in samples

# ---- Convergence rule: copied from S1/20261212_2350_s1_replicate.R ----------

traceStats <- function(traces) {
  all_draws <- unlist(traces)
  if (stats::sd(all_draws) == 0) return(c(rhat = NA_real_, ess = NA_real_))
  r <- rankNormalizedRhat(traces)
  c(rhat = r$rhat, ess = r$ess_bulk)
}

applyConvergenceRule <- function(chains, keep, unl, rhat_max = 1.01, ess_min = 400) {
  ll <- lapply(chains, function(ch) ch$observed_likelihood[keep])
  th <- lapply(chains, function(ch) rowMeans(ch$samples[keep, unl, drop = FALSE] == 1))
  assess <- function(idx) {
    a <- traceStats(ll[idx]); b <- traceStats(th[idx])
    rh <- max(a["rhat"], b["rhat"], na.rm = TRUE)
    es <- min(a["ess"], b["ess"], na.rm = TRUE)
    list(pass = is.finite(rh) && rh <= rhat_max && es >= ess_min,
         rhat_ll = a[["rhat"]], ess_ll = a[["ess"]], rhat_theta = b[["rhat"]], ess_theta = b[["ess"]])
  }
  idx <- seq_along(chains)
  a <- assess(idx)
  status <- "converged"
  if (!a$pass) {
    status <- "failed"
    mean_ll <- vapply(ll, mean, 0)
    while (length(idx) > 2) {
      idx <- idx[-which.min(mean_ll[idx])]
      a_sub <- assess(idx)
      if (a_sub$pass) { status <- "partial"; a <- a_sub; break }
    }
    if (status == "failed") idx <- seq_along(chains)
  }
  c(list(status = status, kept = idx), a[c("rhat_ll", "ess_ll", "rhat_theta", "ess_theta")])
}

# ---- Pooling helpers ---------------------------------------------------------

# Bind the retained draws of a P x Q x draws array across chains.
pool3 <- function(ch, name, keep) {
  a <- lapply(ch, function(c) c[[name]][, , keep, drop = FALSE])
  array(unlist(a), dim = c(dim(a[[1]])[1:2], length(keep) * length(a)))
}
pool2 <- function(ch, name, keep) {
  if (is.null(ch[[1]][[name]])) return(NULL)
  do.call(rbind, lapply(ch, function(c) c[[name]][keep, , drop = FALSE]))
}

# ---- Weekly seropositive share among the people sampled ----------------------

# For each population and week, the per-draw share of sampled people
# allocated to the seropositive class. This is the realised share in the
# sample; the report script turns it into a population prevalence.
weeklyShares <- function(pos, d) {
  pops <- list(
    "Blood donors" = d$type == "Blood donors",
    "Pregnant volunteers" = d$type == "Pregnant volunteers",
    "Combined" = d$type %in% c("Blood donors", "Pregnant volunteers")
  )
  lapply(pops, function(in_pop) {
    weeks <- sort(unique(d$week[in_pop]))
    idx <- lapply(weeks, function(w) which(in_pop & d$week == w))
    list(
      week = weeks,
      n = lengths(idx),
      share = vapply(idx, function(j) rowMeans(pos[, j, drop = FALSE]), numeric(nrow(pos))),
      overall_n = sum(in_pop),
      overall_share = rowMeans(pos[, in_pop, drop = FALSE])
    )
  })
}

# ---- Posterior predictive check by batch -------------------------------------

# mid: per feature, the interval (99th percentile of labelled negatives,
# 1st percentile of labelled positives); see midInterval().
ppcStats <- function(X, batch, mid) {
  out <- list()
  for (b in sort(unique(batch))) {
    Xb <- X[batch == b, , drop = FALSE]
    for (p in seq_len(ncol(X))) {
      x <- Xb[, p]
      out[[length(out) + 1]] <- data.frame(
        batch = b, feature = colnames(X)[p],
        statistic = c("mean", "sd", "q01", "q99", "mid_share"),
        value = c(mean(x), stats::sd(x), stats::quantile(x, c(0.01, 0.99), names = FALSE),
                  mean(x > mid[1, p] & x < mid[2, p]))
      )
    }
    out[[length(out) + 1]] <- data.frame(batch = b, feature = "both", statistic = "cor",
                                         value = stats::cor(Xb[, 1], Xb[, 2]))
  }
  do.call(rbind, out)
}

# Replicates are drawn from the retained draws of each kept chain, using that
# draw's allocations (fixed controls keep their class), so the check asks
# whether the fitted model reproduces each batch's location, spread, tails
# and feature correlation.
midInterval <- function(d) {
  neg <- d$fixed == 1 & d$labels == 1
  pos <- d$fixed == 1 & d$labels == SEROPOSITIVE
  rbind(apply(d$X[neg, , drop = FALSE], 2, stats::quantile, 0.99, names = FALSE),
        apply(d$X[pos, , drop = FALSE], 2, stats::quantile, 0.01, names = FALSE))
}

posteriorPredictive <- function(ch, d, keep, n_ppc, seed, n_keep_draws = 20) {
  mid <- midInterval(d)
  obs <- ppcStats(d$X, d$batch, mid)
  per_chain <- ceiling(n_ppc / length(ch))
  burn <- (keep[1] - 1) * ch[[1]]$thin
  reps <- unlist(lapply(seq_along(ch), function(i) {
    simulatePosteriorPredictive(ch[[i]], batch_vec = d$batch, n_draws = per_chain,
                                burn = burn, seed = seed + i)
  }), recursive = FALSE)
  rep_vals <- vapply(reps, function(r) {
    colnames(r$X) <- colnames(d$X)
    ppcStats(r$X, d$batch, mid)$value
  }, numeric(nrow(obs)))
  obs$rep_mean <- rowMeans(rep_vals)
  obs$rep_lower <- apply(rep_vals, 1, stats::quantile, 0.025, names = FALSE)
  obs$rep_upper <- apply(rep_vals, 1, stats::quantile, 0.975, names = FALSE)
  # Posterior predictive p-value, Pr(T(X_rep) >= T(X) | X)
  obs$ppp <- rowMeans(rep_vals >= obs$value)
  obs$n_replicates <- length(reps)
  attr(obs, "mid") <- mid
  # A few replicated datasets for graphical checks
  attr(obs, "draws") <- lapply(reps[seq_len(min(n_keep_draws, length(reps)))], function(r) r$X)
  obs
}

# ---- Patient 4 ---------------------------------------------------------------

# Patient 4 is one seropositive person sampled 22 times in batch 5 (Blood
# Donors) and twice in batch 7 (Pregnant volunteers). If the batch model is
# right, their corrected values should agree across batches.
#
# Two corrections per draw, both with class = seropositive:
#   shift-only: x - (mu_k + m_b + gamma_kb - mu_k), i.e. x - m_b without the
#               interaction. A change of variables; removes the shift only.
#   full:       mu_k + Sigma_k (Sigma_k (+) S_b)^{-1} (x - mu_k - m_b), the
#               3.x batch_corrected_data formula (checked against the package
#               output to 1e-15). It is a conditional mean, so it shrinks every
#               point towards mu_k and reduces between-batch distances even
#               where no batch effect exists. The shift-only distance is the
#               fairer measure of batch removal; the full one is reported
#               because it is what the package returns.
#
# v2 used raw OD here while fitting adjusted SPIKE/RBD, divided by S rather
# than applying this formula, and drew the Fig 6A "corrected" ellipses with
# the uncorrected, partly hand-set covariances. None of that carries over.
correctPatient4 <- function(par, p4) {
  P <- ncol(p4$X)
  B <- dim(par$batch_shift)[2]
  k <- SEROPOSITIVE
  n_draws <- dim(par$means)[3]
  batches <- sort(unique(p4$batch))
  stopifnot(length(batches) == 2)

  full <- shift <- array(NA_real_, c(nrow(p4$X), P, n_draws))
  for (r in seq_len(n_draws)) {
    mu <- par$means[, k, r]
    Sig <- par$covariance[, ((k - 1) * P + 1):(k * P), r]
    for (b in batches) {
      j <- which(p4$batch == b)
      Sb <- Sig
      diag(Sb) <- diag(Sig) * par$batch_scale[, b, r]
      resid <- t(p4$X[j, , drop = FALSE]) - par$mean_sum[, (k - 1) * B + b, r]
      full[j, , r] <- t(mu + Sig %*% solve(Sb, resid))
      # Class-specific shift: m_b, plus gamma_kb if the interaction is on
      shift[j, , r] <- sweep(p4$X[j, , drop = FALSE], 2, par$mean_sum[, (k - 1) * B + b, r] - mu)
    }
  }

  between <- function(Z) {
    sqrt(sum((colMeans(Z[p4$batch == batches[1], , drop = FALSE]) -
              colMeans(Z[p4$batch == batches[2], , drop = FALSE]))^2))
  }
  sd_ratio <- function(Z) {
    j <- p4$batch == batches[1]
    apply(Z[j, , drop = FALSE], 2, stats::sd) / apply(p4$X[j, , drop = FALSE], 2, stats::sd)
  }
  list(
    batches = batches,
    n = as.vector(table(factor(p4$batch, levels = batches))),
    distance_observed = between(p4$X),
    distance_shift = apply(shift, 3, between),
    distance_full = apply(full, 3, between),
    sd_ratio_full = t(apply(full, 3, sd_ratio)), # draws x P; < 1 by construction
    corrected_full_mean = apply(full, 1:2, mean),
    corrected_shift_mean = apply(shift, 1:2, mean)
  )
}

# ---- Main loop ---------------------------------------------------------------

d <- loadStockholm(data_dir)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
unl <- which(d$fixed == 0)

for (spec in run_specs) {
  out_file <- file.path(out_dir, paste0("stockholm_", spec, ".rds"))
  if (file.exists(out_file)) {
    message("Skipping ", spec, ": ", out_file, " exists.")
    next
  }
  s <- specs[[spec]]
  seed <- specSeed(spec)
  set.seed(seed)
  init <- generateInitialLabels(alpha = 1, K = 2, fixed = d$fixed,
                                labels = ifelse(d$fixed == 1, d$labels, 0L))
  message("Fitting ", spec, " (seed ", seed, ")")
  t0 <- proc.time()
  chains <- do.call(fitBatchMix, c(list(
    X = d$X, n_chains = mcmc$n_chains, n_iter = mcmc$n_iter, thin = mcmc$thin,
    batch_vec = d$batch, initial_labels = init, fixed = d$fixed,
    K_max = 2, verbose = FALSE
  ), s))
  elapsed <- (proc.time() - t0)[["elapsed"]]

  n_saved <- nrow(chains[[1]]$samples)
  keep <- seq(floor(n_saved / 2) + 1, n_saved) # n_burn defaults to n_iter / 2
  conv <- applyConvergenceRule(chains, keep, unl)
  ch <- chains[conv$kept]

  par <- list(
    means = pool3(ch, "means", keep),
    covariance = pool3(ch, "covariance", keep),
    mean_sum = pool3(ch, "mean_sum", keep),
    batch_shift = pool3(ch, "batch_shift", keep),
    batch_scale = pool3(ch, "batch_scale", keep),
    w_batch = pool3(ch, "w_batch", keep),
    weights = pool2(ch, "weights", keep),
    t_df = pool2(ch, "t_df", keep),
    # Interaction: P x (K * B) x draws, column k + K * b (0-based) for class k
    # in batch b; NULL without the interaction. tau2 is the final value of
    # each kept chain (the package does not save its draws).
    gamma = if (isTRUE(s$include_interaction)) pool3(ch, "gamma", keep) else NULL,
    tau2_interaction = if (isTRUE(s$include_interaction)) lapply(ch, `[[`, "tau2_interaction") else NULL
  )
  pos <- do.call(rbind, lapply(ch, function(c) c$samples[keep, , drop = FALSE] == SEROPOSITIVE - 1L))
  prob_pos <- Reduce(`+`, lapply(ch, function(c) rowMeans(c$alloc[, SEROPOSITIVE, keep, drop = FALSE], dims = 1))) / length(ch)
  corrected_mean <- Reduce(`+`, lapply(ch, function(c) rowMeans(c$batch_corrected_data[, , keep, drop = FALSE], dims = 2))) / length(ch)

  summary <- list(
    spec = spec, settings = s, mcmc = mcmc, seed = seed, elapsed = elapsed,
    fit_script = fit_script,
    convergence = conv,
    traces = list(
      observed_likelihood = lapply(chains, function(c) c$observed_likelihood),
      theta = lapply(chains, function(c) rowMeans(c$samples[, unl, drop = FALSE] == SEROPOSITIVE - 1L))
    ),
    keep = keep,
    parameters = par,
    prob_pos = prob_pos,
    weekly = weeklyShares(pos, d),
    corrected_mean = corrected_mean,
    ppc = posteriorPredictive(ch, d, keep, n_ppc = 200, seed = seed),
    patient4 = correctPatient4(par, d$patient4),
    data_info = list(batch_levels = d$batch_levels, n = nrow(d$X),
                     n_duplicated_rows = d$n_duplicated_rows, deduplicated = d$deduplicated,
                     data_script = data_script),
    batchmix_version = as.character(utils::packageVersion("batchmix")),
    batchmix_sha = Sys.getenv("BATCHMIX_SHA", NA_character_),
    session = utils::sessionInfo()
  )
  saveRDS(summary, out_file)
  if (save_chains) saveRDS(chains, file.path(out_dir, paste0("stockholm_", spec, "_chains.rds")))
  message(sprintf("  %s: %s, R-hat %.3f / %.3f, ESS %.0f / %.0f, %.0f s", spec, conv$status,
                  conv$rhat_ll, conv$rhat_theta, conv$ess_ll, conv$ess_theta, elapsed))
}
