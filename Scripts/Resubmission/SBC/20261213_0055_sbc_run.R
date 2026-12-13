# Simulation-based calibration of the batchmix 3.x MVN and MVT samplers.
#
# Talts, Betancourt, Simpson, Vehtari & Gelman (2018), arXiv:1804.06788.
# Each replicate draws parameters from the prior, simulates data, fits the
# model and records the rank of each true value among L = 99 posterior
# draws. If the sampler targets the posterior, every rank is uniform on
# 0..99, whatever the model or prior.
#
# Needs batchmix with `prior_reference` (added 13 December 2026). Without it
# the sampler re-derives its empirical-Bayes hyperparameters from each
# simulated dataset, the fitted prior differs from the simulating prior, and
# the check is invalid.
#
# Usage:
#   Rscript 20261213_0055_sbc_run.R <out_dir> <cell> <reps, e.g. 1-250>
#     [n_iter=20000] [thin=100]
#
#   cell is one of names(cells) below. Output:
#   <out_dir>/sbc_<cell>_<first>-<last>.rds. Existing outputs are skipped.
#
# Design (see the README for the reasons):
#   prior       MVN or MVT, partial-pooling batch weights, lambda^2 and rho
#               sampled, translation move on: the 3.x defaults;
#   reference   prior_reference = (0, I): location 0, covariance identity;
#   kappa       0.01 (default; classes usually far apart) or 1 (classes
#               overlap, so allocations are uncertain);
#   labels      each item labelled with a probability that depends only on
#               its batch, never its class, so labelling is ignorable;
#   rejection   a dataset is redrawn unless each class has at least 5
#               labelled items. The condition is on observed data, so ranks
#               stay uniform; it also keeps both classes occupied, which the
#               sampler's partial-pooling update assumes (K_occ = K).

suppressPackageStartupMessages(library(batchmix))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 20261213_0055_sbc_run.R <out_dir> <cell> <reps> [n_iter=20000] [thin=100]")
}
out_dir <- args[1]
cell_name <- args[2]
rr <- as.integer(strsplit(args[3], "-")[[1]])
reps <- if (length(rr) == 2) seq(rr[1], rr[2]) else rr
n_iter <- if (length(args) >= 4) as.integer(args[4]) else 20000L
thin <- if (length(args) >= 5) as.integer(args[5]) else 100L
L <- 99L # retained draws: ranks take 100 values, so 10 equal bins

if (!"prior_reference" %in% names(formals(batchmix::runBatchMix))) {
  stop("This batchmix has no prior_reference argument; install the version that adds it.")
}

P <- 2L
K <- 2L
REFERENCE <- list(location = rep(0, P), covariance = diag(P))
MIN_LABELLED <- 5L

design3 <- list(B = 3L, n_b = c(100L, 100L, 100L), p_label = c(0.2, 0.2, 0.2))
design5 <- list(B = 5L, n_b = c(80L, 80L, 160L, 160L, 160L), p_label = c(0.3, 0.3, 0.05, 0.05, 0.05))
cells <- list(
  mvn_k001_b3 = c(type = "MVN", kappa = 0.01, design3),
  mvt_k001_b3 = c(type = "MVT", kappa = 0.01, design3),
  mvn_k1_b3   = c(type = "MVN", kappa = 1, design3),
  mvt_k1_b3   = c(type = "MVT", kappa = 1, design3),
  mvn_k1_b5   = c(type = "MVN", kappa = 1, design5),
  mvt_k1_b5   = c(type = "MVT", kappa = 1, design5)
)
stopifnot(cell_name %in% names(cells))
cell <- cells[[cell_name]]

# Study 10 in the protocol's seed scheme: 10^7 x 10 + 10^4 x cell + rep.
repSeed <- function(rep) 1e8 + 1e4 * match(cell_name, names(cells)) + rep

# ---- Prior simulator ----------------------------------------------------------
#
# A copy of the MVN/MVT, partial-pooling branch of
# batchmix::simulatePriorPredictive(), with the same draws in the same order,
# that also returns lambda^2. selfCheck() below confirms it reproduces the
# package function exactly.

simulatePrior <- function(batch_vec, type, kappa, pp_mu_prior_sd = 10, pp_tau2_shape = 2,
                          pp_tau2_rate = 1, rho = 3, theta = 1, s_scale_shape = 2,
                          s_scale_rate = 1, t_df_shape = 2, t_df_rate = 0.1, t_df_loc = 2) {
  N <- length(batch_vec)
  B <- length(unique(batch_vec))
  nu <- P + 2
  xi <- REFERENCE$location
  iw_scale <- REFERENCE$covariance / K^(2 / P)
  delta_2 <- mean(diag(REFERENCE$covariance))
  s_scale_prior_mean <- theta / (rho - 1)

  pp_mu <- stats::rnorm(K, 0, pp_mu_prior_sd)
  pp_mu <- pp_mu - mean(pp_mu)
  pp_tau2 <- 1 / stats::rgamma(K, shape = pp_tau2_shape, rate = pp_tau2_rate)
  eta <- matrix(stats::rnorm(B * K, rep(pp_mu, each = B), sqrt(rep(pp_tau2, each = B))), nrow = B)
  expo <- exp(eta - apply(eta, 1, max))
  w_batch <- expo / rowSums(expo)

  g <- stats::rgamma(1, shape = 3, rate = 1)
  lambda_2 <- 1 / g
  shift_scale <- sqrt(delta_2 / g)
  rho_draw <- 2 + stats::rgamma(1, shape = s_scale_shape, rate = s_scale_rate)
  theta_draw <- s_scale_prior_mean * (rho_draw - 1)

  mu <- matrix(0, P, K)
  cov <- array(0, dim = c(P, P, K))
  t_df <- rep(NA_real_, K)
  for (k in seq_len(K)) {
    cov[, , k] <- solve(stats::rWishart(1, nu, solve(iw_scale))[, , 1])
    mu[, k] <- as.numeric(batchmix:::.mvtnormCholRnorm(xi, cov[, , k] / kappa))
    if (type == "MVT") t_df[k] <- t_df_loc + stats::rgamma(1, shape = t_df_shape, rate = t_df_rate)
  }
  m <- matrix(0, P, B)
  S <- matrix(0, P, B)
  for (b in seq_len(B)) {
    m[, b] <- stats::rnorm(P, mean = 0, sd = 1) * shift_scale
    S[, b] <- 1 + 1 / stats::rgamma(P, shape = rho_draw, rate = theta_draw)
  }
  labels <- vapply(seq_len(N), function(n) sample.int(K, 1L, prob = w_batch[batch_vec[n] + 1L, ]), integer(1)) - 1L
  X <- matrix(NA_real_, N, P)
  for (n in seq_len(N)) {
    k <- labels[n] + 1L
    b <- batch_vec[n] + 1L
    cc <- matrix(cov[, , k], nrow = P)
    diag(cc) <- diag(cc) * S[, b]
    z <- batchmix:::.mvtnormCholRnorm(rep(0, P), cc)
    if (type == "MVT") {
      z <- mu[, k] + m[, b] + as.numeric(z) / sqrt(stats::rchisq(1, df = t_df[k]) / t_df[k])
    } else {
      z <- mu[, k] + m[, b] + as.numeric(z)
    }
    X[n, ] <- z
  }
  list(X = X, labels = labels,
       params = list(mu = mu, cov = cov, m = m, S = S, w_batch = w_batch, rho = rho_draw,
                     t_df = t_df, lambda_2 = lambda_2))
}

# The reference covariance must reach simulatePriorPredictive() through a
# dataset whose column means and covariance equal it exactly.
referenceData <- function(N) {
  Z <- matrix(stats::rnorm(N * P), N, P)
  Z <- scale(Z, scale = FALSE)
  Z <- Z %*% solve(chol(stats::cov(Z)))
  sweep(Z, 2, REFERENCE$location, `+`)
}

selfCheck <- function(type, kappa) {
  bv <- rep(0:2, each = 20)
  X0 <- referenceData(length(bv))
  stopifnot(isTRUE(all.equal(colMeans(X0), REFERENCE$location)),
            isTRUE(all.equal(stats::cov(X0), REFERENCE$covariance, check.attributes = FALSE)))
  set.seed(99)
  pkg <- simulatePriorPredictive(X0, bv, K_max = K, type = type, kappa = kappa, n_datasets = 1)[[1]]
  set.seed(99)
  own <- simulatePrior(bv, type, kappa)
  ok <- isTRUE(all.equal(pkg$X, own$X)) && identical(pkg$labels, own$labels) &&
    isTRUE(all.equal(pkg$params$m, own$params$m)) && isTRUE(all.equal(pkg$params$w_batch, own$params$w_batch))
  if (!ok) stop("simulatePrior() no longer matches batchmix::simulatePriorPredictive(); update the copy.")
  invisible(TRUE)
}
selfCheck(cell$type, cell$kappa)

# ---- One replicate -----------------------------------------------------------

# Randomised rank: ties (the discrete count below) are broken at random.
rankOf <- function(draws, truth) {
  sum(draws < truth) + sample.int(sum(draws == truth) + 1L, 1L) - 1L
}

traceEss <- function(x) {
  if (stats::sd(x) == 0) return(NA_real_)
  rankNormalizedRhat(list(x))$ess_bulk
}

oneReplicate <- function(rep) {
  set.seed(repSeed(rep))
  batch_vec <- rep(seq_len(cell$B) - 1L, times = cell$n_b)
  n_redraws <- 0L
  repeat {
    sim <- simulatePrior(batch_vec, cell$type, cell$kappa)
    fixed <- stats::rbinom(length(batch_vec), 1, cell$p_label[batch_vec + 1L])
    n_lab <- tabulate(sim$labels[fixed == 1] + 1L, nbins = K)
    if (all(n_lab >= MIN_LABELLED)) break
    n_redraws <- n_redraws + 1L
  }
  init <- generateInitialLabels(alpha = 1, K = K, fixed = fixed, labels = (sim$labels + 1L) * fixed)
  t0 <- proc.time()
  fit <- fitBatchMix(
    X = sim$X, n_chains = 1, n_iter = n_iter, thin = thin, batch_vec = batch_vec + 1L,
    type = cell$type, initial_labels = init, fixed = fixed, K_max = K,
    kappa = cell$kappa, prior_reference = REFERENCE, verbose = FALSE
  )[[1]]
  elapsed <- (proc.time() - t0)[["elapsed"]]

  n_saved <- nrow(fit$samples)
  keep <- seq(n_saved - L + 1L, n_saved)
  stopifnot((keep[1] - 1L) * thin >= n_iter / 2) # all retained draws after burn-in
  tr <- sim$params
  unl <- which(fixed == 0)

  q <- list()
  for (k in seq_len(K)) for (p in seq_len(P)) {
    q[[sprintf("mu_k%d_p%d", k, p)]] <- list(fit$means[p, k, keep], tr$mu[p, k])
  }
  for (k in seq_len(K)) {
    cols <- (k - 1) * P + seq_len(P)
    for (p in seq_len(P)) q[[sprintf("var_k%d_p%d", k, p)]] <- list(fit$covariance[p, cols[p], keep], tr$cov[p, p, k])
    cor_draw <- fit$covariance[1, cols[2], keep] / sqrt(fit$covariance[1, cols[1], keep] * fit$covariance[2, cols[2], keep])
    q[[sprintf("cor_k%d", k)]] <- list(cor_draw, tr$cov[1, 2, k] / sqrt(tr$cov[1, 1, k] * tr$cov[2, 2, k]))
  }
  for (b in seq_len(cell$B)) for (p in seq_len(P)) {
    q[[sprintf("m_b%d_p%d", b, p)]] <- list(fit$batch_shift[p, b, keep], tr$m[p, b])
    q[[sprintf("S_b%d_p%d", b, p)]] <- list(fit$batch_scale[p, b, keep], tr$S[p, b])
  }
  for (b in seq_len(cell$B)) q[[sprintf("w_b%d_k2", b)]] <- list(fit$w_batch[b, 2, keep], tr$w_batch[b, 2])
  q$lambda_2 <- list(fit$lambda_2[keep], tr$lambda_2)
  q$rho <- list(fit$rho[keep], tr$rho)
  if (cell$type == "MVT") for (k in seq_len(K)) q[[sprintf("t_df_k%d", k)]] <- list(fit$t_df[keep, k], tr$t_df[k])
  # The quantity behind prevalence: unlabelled items in class 2.
  q$n_unlabelled_k2 <- list(rowSums(fit$samples[keep, unl, drop = FALSE] == 1L), sum(sim$labels[unl] == 1L))

  ranks <- vapply(q, function(x) rankOf(x[[1]], x[[2]]), numeric(1))
  # ESS of the retained draws, for the thinning check: ranks of strongly
  # autocorrelated draws are not uniform even for a correct sampler.
  ess <- vapply(q, function(x) traceEss(x[[1]]), numeric(1))
  list(rep = rep, ranks = ranks, ess = ess, n_redraws = n_redraws,
       n_labelled = n_lab, elapsed = elapsed,
       observed_ll_ess = traceEss(fit$observed_likelihood[keep]))
}

# ---- Run ---------------------------------------------------------------------

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- file.path(out_dir, sprintf("sbc_%s_%d-%d.rds", cell_name, min(reps), max(reps)))
if (file.exists(out_file)) {
  message("Skipping: ", out_file, " exists.")
  quit(save = "no")
}
res <- lapply(reps, function(r) {
  out <- oneReplicate(r)
  message(sprintf("%s rep %d: %.0f s, %d redraws", cell_name, r, out$elapsed, out$n_redraws))
  out
})
saveRDS(list(
  cell = cell_name, settings = cell, reference = REFERENCE, L = L, n_iter = n_iter, thin = thin,
  ranks = do.call(rbind, lapply(res, `[[`, "ranks")),
  ess = do.call(rbind, lapply(res, `[[`, "ess")),
  reps = vapply(res, `[[`, 0, "rep"),
  n_redraws = vapply(res, `[[`, 0L, "n_redraws"),
  elapsed = vapply(res, `[[`, 0, "elapsed"),
  observed_ll_ess = vapply(res, `[[`, 0, "observed_ll_ess"),
  batchmix_version = as.character(utils::packageVersion("batchmix")),
  batchmix_sha = Sys.getenv("BATCHMIX_SHA", NA_character_),
  session = utils::sessionInfo()
), out_file)
message("Wrote ", out_file)
