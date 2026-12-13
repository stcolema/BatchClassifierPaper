# Held-out controls for the Stockholm rerun (protocol 20261213_0134, section 9.2).
#
# One fit per case. Design A: random hold-out of 25% of the control sera.
# Design B: all controls of one batch held out. Each case fits batchmix (MVT,
# labels_inform_weights = FALSE: the main analysis) and the comparators of
# the Stockholm report script, and saves their probabilities for the
# held-out rows.
#
# Supersedes 20261213_0039 in two ways.
#   1. batchmix is fitted as in the main analysis, mvt_labels_out (needs
#      batchmix commit a11bf9f or later).
#   2. Held-out rows are removed from the data before fitting, not kept in it
#      unlabelled. In 0039 their values stayed in the fit, so a batch whose
#      controls were "hidden" still had a few hundred unlabelled sera at the
#      negative mode to locate its shift with, which is not what a batch run
#      without controls looks like. Under labels_inform_weights = FALSE they
#      would also have counted towards that batch's class proportions, as if
#      they were sampled people, while in the full fit they do not. Removed,
#      they inform nothing. Each held-out row is then scored at every retained
#      draw from the fitted class densities for its batch,
#      w_bk f_k(x | mu_k + m_b, Sigma_k with diagonal scaled by S_b, nu_k),
#      normalised over k and averaged over draws. w_b is the batch's
#      posterior class proportion, which under the main analysis describes
#      the people sampled in that batch.
#   The comparators follow the same rule: they are trained on the retained
#   labelled rows, and the within-batch standardisation and ComBat are
#   estimated on the retained rows of each batch and applied to the held-out
#   rows as the same per-batch affine map.
# Splits and seeds are those of 0039, so the same rows are held out.
#
# Usage:
#   Rscript 20261213_0125_heldout_fit.R <data_dir> <out_dir> <design> <cases>
#     [n_iter=50000] [thin=50] [n_chains=4]
#
#   design A: cases are split numbers, e.g. "1-20" or "3,7".
#   design B: cases are "all" or a comma-separated subset of names(cases_B).
#
# Output: <out_dir>/heldout_<design>_<case>.rds. Existing outputs are skipped,
# so the 27 cases can be spread across jobs.

suppressPackageStartupMessages(library(batchmix))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 20261213_0125_heldout_fit.R <data_dir> <out_dir> <design A|B> <cases> ",
       "[n_iter=50000] [thin=50] [n_chains=4]")
}
data_dir <- args[1]
out_dir <- args[2]
design <- toupper(args[3])
case_arg <- args[4]
mcmc <- list(
  n_iter = if (length(args) >= 5) as.integer(args[5]) else 50000L,
  thin = if (length(args) >= 6) as.integer(args[6]) else 50L,
  n_chains = if (length(args) >= 7) as.integer(args[7]) else 4L
)
stopifnot(design %in% c("A", "B"))

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
data_script <- "20261213_0030_stockholm_data.R"
source(file.path(script_dir, data_script))

HOLD_FRACTION <- 0.25
SEROPOSITIVE <- 2L
heldout_script <- "20261213_0125_heldout_fit.R"

if (!"labels_inform_weights" %in% names(formals(batchmix::runBatchMix)) ||
    !exists(".covCombFromDraws", asNamespace("batchmix")) ||
    !exists(".batchmixLogDensity", asNamespace("batchmix"))) {
  stop("This batchmix is too old: install commit a11bf9f or later from ",
       "branch claude/sweet-dirac-ta9h5y.")
}

# Design B: name -> (batch, class hidden)
cases_B <- list(
  neg_200702             = list(batch = "200702", class = 1L),
  neg_200923             = list(batch = "200923", class = 1L),
  neg_201216             = list(batch = "201216", class = 1L),
  neg_BloodDonors        = list(batch = "Blood Donors", class = 1L),
  neg_PregnantVolunteers = list(batch = "Pregnant volunteers", class = 1L),
  pos_COVIDplus          = list(batch = "COVID+", class = 2L),
  pos_201007             = list(batch = "201007", class = 2L)
)

parseCases <- function(x) {
  if (design == "B") {
    if (x == "all") return(names(cases_B))
    out <- strsplit(x, ",")[[1]]
    stopifnot(all(out %in% names(cases_B)))
    return(out)
  }
  unlist(lapply(strsplit(x, ",")[[1]], function(p) {
    r <- as.integer(strsplit(p, "-")[[1]])
    if (length(r) == 2) seq(r[1], r[2]) else r
  }))
}

# Protocol 9.2: 10^7 x 9 + 10^4 x design + case
caseSeed <- function(case) {
  if (design == "A") 9e7 + 1e4 + case else 9e7 + 2e4 + match(case, names(cases_B))
}

# ---- Which rows to hide ------------------------------------------------------

# Design A. Negatives: 25% of distinct sera, stratified by the set of batches
# a serum appears in; a held-out serum is hidden in every batch. Strata are
# sampled with round(), so the single-serum stratum is never held out.
# Positives: 25% of the rows in each positive batch (each row is a patient).
holdOutA <- function(d) {
  neg <- which(d$type == "Historical controls")
  pattern <- tapply(d$batch[neg], d$sample_id[neg], function(b) paste(sort(unique(b)), collapse = "+"))
  held_sera <- unlist(lapply(split(names(pattern), pattern), function(ids) {
    ids[sample.int(length(ids), round(HOLD_FRACTION * length(ids)))]
  }))
  held_pos <- unlist(lapply(split(which(d$type == "COVID"), d$batch[d$type == "COVID"]), function(j) {
    j[sample.int(length(j), round(HOLD_FRACTION * length(j)))]
  }))
  sort(c(neg[d$sample_id[neg] %in% held_sera], held_pos))
}

holdOutB <- function(d, case) {
  cb <- cases_B[[case]]
  which(d$fixed == 1 & d$batch == match(cb$batch, d$batch_levels) & d$labels == cb$class)
}

# ---- Convergence rule and pooling: as in 20261213_0107_stockholm_fit.R -------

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

pool3 <- function(ch, name, keep) {
  a <- lapply(ch, function(c) c[[name]][, , keep, drop = FALSE])
  array(unlist(a), dim = c(dim(a[[1]])[1:2], length(keep) * length(a)))
}

# Per-draw seropositive share among sampled people, by population and week.
weeklyShares <- function(pos, d) {
  pops <- list("Blood donors" = d$type == "Blood donors",
               "Pregnant volunteers" = d$type == "Pregnant volunteers")
  lapply(pops, function(in_pop) {
    weeks <- sort(unique(d$week[in_pop]))
    idx <- lapply(weeks, function(w) which(in_pop & d$week == w))
    list(week = weeks, n = lengths(idx),
         share = vapply(idx, function(j) rowMeans(pos[, j, drop = FALSE]), numeric(nrow(pos))))
  })
}

# ---- Scoring the held-out rows -----------------------------------------------

# Posterior probability of the seropositive class for rows Xh (batches bh,
# 1-based) that were not in the fit, averaged over the retained draws of the
# kept chains. Uses the package's own covariance combination and density
# (internal functions; checked to exist above). The interaction term is off.
heldoutProbs <- function(ch, keep, Xh, bh) {
  flag <- new.env(); flag$n <- 0L
  total <- numeric(nrow(Xh)); n_draws <- 0
  for (c in ch) {
    stopifnot(!isTRUE(c$include_interaction), identical(c$type, "MVT"))
    P <- c$P; K <- c$K_max; B <- c$B
    global <- is.null(c$batch_weight_prior) || identical(c$batch_weight_prior, "global")
    for (r in keep) {
      mean_sum <- matrix(c$mean_sum[, , r], nrow = P)
      cov_comb <- batchmix:::.covCombFromDraws(c$covariance, c$batch_scale, r, P, K, B)
      for (b in unique(bh)) {
        j <- which(bh == b)
        w <- if (global) c$weights[r, ] else c$w_batch[b, , r]
        lp <- vapply(seq_len(K), function(k) {
          cell <- (k - 1) * B + (b - 1)
          S <- cov_comb[, (cell * P + 1):(cell * P + P), drop = FALSE]
          log(w[k]) + batchmix:::.batchmixLogDensity(Xh[j, , drop = FALSE], mean_sum[, cell + 1], S,
                                                    c$t_df[r, k], flag)
        }, numeric(length(j)))
        lp <- matrix(lp, nrow = length(j))
        mx <- apply(lp, 1, max)
        pr <- exp(lp - mx); pr <- pr / rowSums(pr)
        total[j] <- total[j] + pr[, SEROPOSITIVE]
      }
      n_draws <- n_draws + 1
    }
  }
  if (flag$n > 0) warning(flag$n, " covariance matrices were regularised while scoring.")
  total / n_draws
}

# ---- Comparators: as in 20261213_0107_stockholm_report.R, out of sample ------

# Within-batch standardisation and ComBat are both one affine map per batch
# and feature. Each is estimated on the retained rows (ComBat with mod = NULL,
# parametric priors), recovered from them by a per-batch, per-feature linear
# fit, which is exact for an affine map, and applied to the held-out rows.
applyBatchMap <- function(X_fit, X_fit_adj, batch_fit, X_new, batch_new) {
  out <- X_new
  for (b in unique(batch_new)) {
    for (p in seq_len(ncol(X_new))) {
      cf <- stats::coef(stats::lm(X_fit_adj[batch_fit == b, p] ~ X_fit[batch_fit == b, p]))
      out[batch_new == b, p] <- cf[1] + cf[2] * X_new[batch_new == b, p]
    }
  }
  out
}

comparatorProbs <- function(Xr, br, labels_r, fixed_r, Xh, bh) {
  train <- which(fixed_r == 1)
  y <- factor(labels_r[train] == 2, levels = c(FALSE, TRUE), labels = c("neg", "pos"))
  scaled <- Xr
  for (b in unique(br)) scaled[br == b, ] <- scale(Xr[br == b, ])
  combat <- t(sva::ComBat(dat = t(Xr), batch = br, mod = NULL, par.prior = TRUE))
  colnames(combat) <- colnames(scaled) <- colnames(Xh) <- colnames(Xr) <- FEATURES
  scaled_h <- applyBatchMap(Xr, scaled, br, Xh, bh)
  combat_h <- applyBatchMap(Xr, combat, br, Xh, bh)
  fitProb <- function(method, X, Xnew) {
    set.seed(1)
    tr <- data.frame(X[train, , drop = FALSE], Labels = y)
    te <- data.frame(Xnew)
    switch(method,
      LR = stats::predict(suppressWarnings(stats::glm(Labels ~ ., family = binomial, data = tr)), te, type = "response"),
      SVM = kernlab::predict(kernlab::ksvm(Labels ~ ., data = tr, prob.model = TRUE), te, type = "probabilities")[, "pos"],
      RF = stats::predict(randomForest::randomForest(Labels ~ ., data = tr), te, type = "prob")[, "pos"]
    )
  }
  list("LR" = fitProb("LR", Xr, Xh), "SVM" = fitProb("SVM", Xr, Xh), "RF" = fitProb("RF", Xr, Xh),
       "LR scaled" = fitProb("LR", scaled, scaled_h), "ComBat LR" = fitProb("LR", combat, combat_h))
}

# ---- Main loop ---------------------------------------------------------------

d <- loadStockholm(data_dir)
stopifnot(d$deduplicated)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

for (case in parseCases(case_arg)) {
  out_file <- file.path(out_dir, sprintf("heldout_%s_%s.rds", design, case))
  if (file.exists(out_file)) {
    message("Skipping ", out_file, ": exists.")
    next
  }
  seed <- caseSeed(case)
  set.seed(seed)
  held <- if (design == "A") holdOutA(d) else holdOutB(d, case)
  stopifnot(length(held) > 0, all(d$fixed[held] == 1))
  # The data the model sees: every row except the held-out ones. Every batch
  # keeps some rows, so the batch indices are unchanged.
  fit_rows <- setdiff(seq_len(nrow(d$X)), held)
  stopifnot(setequal(unique(d$batch[fit_rows]), seq_along(d$batch_levels)))
  dr <- d
  for (nm in c("batch", "labels", "fixed", "type", "week", "sample_id")) dr[[nm]] <- d[[nm]][fit_rows]
  dr$X <- d$X[fit_rows, , drop = FALSE]
  unl <- which(dr$fixed == 0)

  init <- generateInitialLabels(alpha = 1, K = 2, fixed = dr$fixed,
                                labels = ifelse(dr$fixed == 1, dr$labels, 0L))
  message(sprintf("Design %s, case %s: %d rows held out (seed %.0f)", design, case, length(held), seed))
  t0 <- proc.time()
  chains <- fitBatchMix(
    X = dr$X, n_chains = mcmc$n_chains, n_iter = mcmc$n_iter, thin = mcmc$thin,
    batch_vec = dr$batch, type = "MVT", initial_labels = init, fixed = dr$fixed,
    K_max = 2, verbose = FALSE, labels_inform_weights = FALSE
  )
  elapsed <- (proc.time() - t0)[["elapsed"]]

  n_saved <- nrow(chains[[1]]$samples)
  keep <- seq(floor(n_saved / 2) + 1, n_saved)
  conv <- applyConvergenceRule(chains, keep, unl)
  ch <- chains[conv$kept]
  Xh <- d$X[held, , drop = FALSE]
  bh <- d$batch[held]
  prob <- heldoutProbs(ch, keep, Xh, bh)
  pos <- do.call(rbind, lapply(ch, function(c) c$samples[keep, , drop = FALSE] == SEROPOSITIVE - 1L))

  saveRDS(list(
    design = design, case = case, seed = seed,
    case_spec = if (design == "B") cases_B[[case]] else NULL,
    held = held,
    held_info = data.frame(row = held, sample_id = d$sample_id[held], batch = d$batch[held],
                           class = d$labels[held]),
    mcmc = mcmc, elapsed = elapsed, convergence = conv,
    probs = c(list("batchmix MVT" = prob), comparatorProbs(dr$X, dr$batch, dr$labels, dr$fixed, Xh, bh)),
    batch_shift = pool3(ch, "batch_shift", keep),
    w_batch = pool3(ch, "w_batch", keep),
    weekly = weeklyShares(pos, dr),
    data_script = data_script,
    heldout_script = heldout_script,
    labels_inform_weights = FALSE,
    batchmix_version = as.character(utils::packageVersion("batchmix")),
    batchmix_sha = Sys.getenv("BATCHMIX_SHA", NA_character_),
    session = utils::sessionInfo()
  ), out_file)
  message(sprintf("  %s, R-hat %.3f / %.3f, ESS %.0f / %.0f, %.0f s", conv$status,
                  conv$rhat_ll, conv$rhat_theta, conv$ess_ll, conv$ess_theta, elapsed))
}
