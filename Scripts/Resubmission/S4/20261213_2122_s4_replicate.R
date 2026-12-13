# Study S4 (semi-synthetic Stockholm): generate and analyse one or more
# replicates of one mechanism. Protocol: ../20261213_0134_ademp_protocol.md,
# section 3.4.
#
#   Rscript 20261213_2122_s4_replicate.R <mechanism> <reps> <out_dir> <data_dir> \
#       [n_per_week = 100] [n_iter = 20000] [thin = 20] [n_chains = 4]
#
#   mechanism  P1: donor positives resampled from every positive control
#              P2: donor positives resampled from the weaker half (log SPIKE
#                  at or below the median of all positive controls)
#   reps       a single replicate or a range, e.g. 9001-9020 (pilot)
#   out_dir    one file per replicate, s4_<mechanism>_rep<rep>.rds; an existing
#              file is skipped, never overwritten
#   data_dir   folder with adjusted-data.RData and estimates.csv
#
# Output has the same layout as the S1 files (results, diagnostics, meta), so
# the S1 pilot summary logic applies. E4 components are weeks ("w14", ...).
#
# What each replicate does
#   Donors: the 21 blood-donor weeks of the real study, n_per_week donors each,
#   in the real assay run of that week (Blood Donors run: weeks 14, 17-21;
#   200702: 22-25; 200923: 30-34; 201216: 45-50). The number of positives in a
#   week is Binomial(n_per_week, published weekly estimate). A donor negative
#   is a resampled historical control from the same run, so it carries that
#   run's real plate effect. A donor positive is a resampled COVID-positive
#   control; positives exist in only two runs (COVID+, 201007), so they carry
#   no run effect of the donor's run (protocol 3.4, known limitation).
#   Anchors (labelled): 20 negative controls per run, in their own run, and 40
#   positive controls, each placed in a random run. Anchors are drawn first,
#   without replacement, and donors are resampled only from the controls that
#   remain, so no serum is both an anchor and a donor.
#   Fit: batch = assay run (4 batches), features log SPIKE and log RBD, as in
#   the main Stockholm analysis. Every batchmix arm uses
#   labels_inform_weights = FALSE (protocol section 10, item 11).
#
# Changes from batchmix inst/experiments/stockholm_semisynthetic.R
#   - Batch is the assay run, not the week, matching the main analysis.
#     Estimands E3 (overall) and E4 (per week) are scored on the donors.
#   - All chains are combined under the section 4.4 rule (was getBestChain).
#   - 95% intervals are recorded for E3 and E4; comparators M3-M11 are run.
#   - Features are the plate-adjusted log SPIKE / log RBD of the main analysis
#     (was log10 OD), from the deduplicated data of 20261213_0030_stockholm_data.R.
#   - Early-week negatives come from the Blood Donors run only; the old script
#     pooled the Blood Donors and Pregnant volunteers runs, which the main
#     analysis treats as different batches.
#   - Anchors and donors are disjoint (see above). Positive anchors are drawn
#     from every positive control in both mechanisms; in P2 only the donor
#     positives are restricted to the weaker half, so the labelled positives
#     are stronger than the donor positives, as is plausible for hospital
#     controls against mild infections in donors.
#   - n_per_week defaults to 100, the real weekly sample, not 30.
#
# Not represented: the offset of sampled negatives below the negative
# controls seen in the real data (Figure 1). Here donor negatives are the
# controls' own distribution, which favours every method.

suppressPackageStartupMessages(library(batchmix))

scriptDir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) dirname(normalizePath(f)) else getwd()
}
here <- scriptDir()

# Functions shared with S1: convergence rule, estimands, ComBat, classifiers.
s1 <- new.env()
sys.source(file.path(here, "..", "S1", "20261212_2350_s1_replicate.R"), envir = s1)
# loadStockholm(): deduplicated data, log SPIKE and log RBD.
sys.source(file.path(here, "..", "Stockholm", "20261213_0030_stockholm_data.R"), envir = s1)

mechanisms <- list(P1 = list(pos_quantile = 1), P2 = list(pos_quantile = 0.5))
RUNS <- c("Blood Donors", "200702", "200923", "201216")
N_ANCHOR_POS <- 40L
N_ANCHOR_NEG_PER_RUN <- 20L

# Seeds: 10^7 * study + 10^4 * mechanism + replicate (protocol section 7).
dataSeed <- function(mech, rep) 4e7 + 1e4 * match(mech, names(mechanisms)) + rep

prepare <- function(data_dir) {
  st <- s1$loadStockholm(data_dir)
  run <- st$batch_levels[st$batch]
  donors <- which(st$type == "Blood donors")
  weeks <- sort(unique(st$week[donors]))
  run_of_week <- vapply(weeks, function(w) {
    r <- unique(run[donors][st$week[donors] == w])
    if (length(r) != 1) stop("Week ", w, " spans runs")
    r
  }, "")
  stopifnot(all(run_of_week %in% RUNS))
  est <- utils::read.csv(file.path(data_dir, "estimates.csv"), stringsAsFactors = FALSE)
  ref <- est[est$type == "Blood donors", ]
  p_true <- ref$estimate[match(paste0("Wk", weeks), ref$Week)]
  if (anyNA(p_true)) stop("Missing published estimate for a donor week")
  list(
    X = st$X, run = run,
    neg = which(st$type == "Historical controls" & run %in% RUNS),
    pos = which(st$type == "COVID"),
    weeks = weeks, run_of_week = run_of_week, p_true = p_true
  )
}

draw <- function(v, n, replace = FALSE) v[sample.int(length(v), n, replace = replace)]

generate <- function(prep, mech, n_w) {
  a_pos <- draw(prep$pos, N_ANCHOR_POS)
  pos_rest <- setdiff(prep$pos, a_pos)
  cut <- stats::quantile(prep$X[prep$pos, 1], mech$pos_quantile, names = FALSE)
  pos_pool <- pos_rest[prep$X[pos_rest, 1] <= cut]
  a_neg <- unlist(lapply(RUNS, function(r) draw(prep$neg[prep$run[prep$neg] == r], N_ANCHOR_NEG_PER_RUN)))
  neg_pool <- setdiff(prep$neg, a_neg)

  src <- cls <- wk <- integer(0); run <- character(0)
  for (i in seq_along(prep$weeks)) {
    r <- prep$run_of_week[i]
    n_pos <- stats::rbinom(1, n_w, prep$p_true[i])
    pool_r <- neg_pool[prep$run[neg_pool] == r]
    src <- c(src, draw(pos_pool, n_pos, TRUE), draw(pool_r, n_w - n_pos, TRUE))
    cls <- c(cls, rep(2L, n_pos), rep(1L, n_w - n_pos))
    wk <- c(wk, rep(i, n_w))
    run <- c(run, rep(r, n_w))
  }
  n_don <- length(src)
  src <- c(src, a_neg, a_pos)
  cls <- c(cls, rep(1L, length(a_neg)), rep(2L, length(a_pos)))
  run <- c(run, prep$run[a_neg], RUNS[sample.int(length(RUNS), length(a_pos), TRUE)])
  fixed <- c(rep(0L, n_don), rep(1L, length(a_neg) + length(a_pos)))
  list(
    X = unname(prep$X[src, , drop = FALSE]),
    group_IDs = cls,
    batch_IDs = match(run, RUNS),
    fixed = fixed,
    week_IDs = c(wk, rep(NA_integer_, length(a_neg) + length(a_pos))),
    source_row = src,
    n_pos_pool = length(pos_pool)
  )
}

# The S1 summaries score E4 by d$batch_IDs; for S4 the components are weeks.
asWeeks <- function(d) {
  d$batch_IDs <- d$week_IDs
  d
}
weekLabels <- function(res, weeks) {
  i <- res$estimand == "E4_theta_b"
  res$estimand[i] <- "E4_theta_week"
  res$component[i] <- paste0("w", weeks[as.integer(sub("^b", "", res$component[i]))])
  res
}

runReplicate <- function(mech_id, rep, prep, n_w, mcmc) {
  mech <- mechanisms[[mech_id]]
  if (is.null(mech)) stop("Unknown mechanism ", mech_id, call. = FALSE)
  seed <- dataSeed(mech_id, rep)
  set.seed(seed)
  d <- generate(prep, mech, n_w)
  dw <- asWeeks(d)
  lab <- which(d$fixed == 1); unl <- which(d$fixed == 0)
  one_batch <- rep(1L, nrow(d$X))
  X <- d$X
  Xc <- s1$combat(X, d$batch_IDs)
  no_iw <- list(labels_inform_weights = FALSE)

  results <- list(); diagnostics <- list()
  empty_diag <- data.frame(status = NA, n_kept = NA, rhat_ll = NA, ess_ll = NA,
                           rhat_theta = NA, ess_theta = NA, elapsed = NA)
  record <- function(method, res, diag = empty_diag) {
    results[[method]] <<- cbind(method = method, weekLabels(res, prep$weeks))
    diagnostics[[method]] <<- cbind(method = method, diag, error = "")
  }
  safely <- function(method, expr) {
    tryCatch(expr, error = function(e) {
      diagnostics[[method]] <<- cbind(method = method, empty_diag, error = conditionMessage(e))
      diagnostics[[method]]$status <<- "error"
    })
  }

  mixtures <- list(
    M1_batchmix_mvn = list(X = X, batch = d$batch_IDs, type = "MVN", extra = no_iw),
    M2_batchmix_mvt = list(X = X, batch = d$batch_IDs, type = "MVT", extra = no_iw),
    M3_none_mvn = list(X = X, batch = one_batch, type = "MVN", extra = no_iw),
    M4_none_mvt = list(X = X, batch = one_batch, type = "MVT", extra = no_iw),
    M5_combat_mvn = list(X = Xc, batch = one_batch, type = "MVN", extra = no_iw),
    M6_combat_mvt = list(X = Xc, batch = one_batch, type = "MVT", extra = no_iw),
    M11_batchmix_mvt_global = list(X = X, batch = d$batch_IDs, type = "MVT",
                                   extra = c(no_iw, list(batch_weight_prior = "global")))
  )
  for (j in seq_along(mixtures)) {
    m <- names(mixtures)[j]; a <- mixtures[[m]]
    safely(m, {
      fit <- s1$fitMixture(a$X, a$batch, d, a$type, seed + 100 * j, mcmc, a$extra)
      s <- s1$summariseMixture(fit, dw, unl, batch_truth = NULL, corrected = FALSE)
      record(m, s$results, s$diagnostics)
      rm(fit); gc(verbose = FALSE)
    })
  }

  classifiers <- list(M7_lr = list("lr", X), M8_combat_lr = list("lr", Xc),
                      M9_svm = list("svm", X), M10_rf = list("rf", X))
  for (j in seq_along(classifiers)) {
    m <- names(classifiers)[j]; a <- classifiers[[m]]
    safely(m, {
      t0 <- proc.time()
      prob <- s1$classifierProbs(a[[1]], a[[2]], d, lab, unl, seed + 1000 + j)
      el <- (proc.time() - t0)[["elapsed"]]
      diag <- empty_diag; diag$elapsed <- el
      record(m, s1$classificationRows(prob, dw, unl), diag)
    })
  }

  key <- data.frame(study = "S4", scenario = mech_id, rep = rep)
  list(
    results = cbind(key, do.call(rbind, results), row.names = NULL),
    diagnostics = cbind(key, do.call(rbind, diagnostics), row.names = NULL),
    meta = list(
      seed = seed, mechanism = mech, n_per_week = n_w, mcmc = mcmc,
      weeks = prep$weeks, run_of_week = prep$run_of_week, p_published = prep$p_true,
      n_labelled = length(lab), n_unlabelled = length(unl), n_pos_pool = d$n_pos_pool,
      source_row = d$source_row,
      batchmix_version = as.character(utils::packageVersion("batchmix")),
      batchmix_sha = if (nzchar(Sys.getenv("BATCHMIX_SHA"))) Sys.getenv("BATCHMIX_SHA") else
        utils::packageDescription("batchmix")$RemoteSha,
      sva_version = as.character(utils::packageVersion("sva")),
      r_version = R.version.string, finished = format(Sys.time(), tz = "UTC", usetz = TRUE)
    )
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 4) {
    stop("Usage: Rscript 20261213_2122_s4_replicate.R <mechanism> <reps> <out_dir> <data_dir> ",
         "[n_per_week] [n_iter] [thin] [n_chains]")
  }
  mech_id <- args[1]
  r <- as.integer(strsplit(args[2], "-", fixed = TRUE)[[1]])
  reps <- if (length(r) == 2) seq(r[1], r[2]) else r
  out_dir <- args[3]
  prep <- prepare(args[4])
  n_w <- if (length(args) >= 5) as.integer(args[5]) else 100L
  mcmc <- list(
    n_iter = if (length(args) >= 6) as.integer(args[6]) else 20000L,
    thin = if (length(args) >= 7) as.integer(args[7]) else 20L,
    n_chains = if (length(args) >= 8) as.integer(args[8]) else 4L
  )
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (rep in reps) {
    f <- file.path(out_dir, sprintf("s4_%s_rep%04d.rds", mech_id, rep))
    if (file.exists(f)) { message("exists, skipping: ", f); next }
    t0 <- proc.time()
    res <- runReplicate(mech_id, rep, prep, n_w, mcmc)
    saveRDS(res, f)
    message(sprintf("%s rep %d: %.0f s", mech_id, rep, (proc.time() - t0)[["elapsed"]]))
  }
}
