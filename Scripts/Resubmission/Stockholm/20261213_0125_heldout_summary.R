# Tables for the held-out controls (protocol 20261213_0134, section 9.2).
#
# Supersedes 20261213_0039: reads cases from 20261213_0125_heldout_fit.R
# (held-out rows removed from the fit; batchmix as in the main analysis) and
# compares them with the main-analysis full fit, mvt_labels_out. The tables
# are unchanged.
#
# Usage:
#   Rscript 20261213_0125_heldout_summary.R <data_dir> <heldout_dir> <full_fit_rds> <out_prefix>
#
#   heldout_dir holds heldout_<design>_<case>.rds from 20261213_0125_heldout_fit.R.
#   full_fit_rds is stockholm_mvt_labels_out.rds from 20261213_0107_stockholm_fit.R or later.
#   Refuses to overwrite existing outputs.
#
# Outputs (CSV):
#   _cases        each case x method x batch x class: errors, rate, Brier, log score
#   _designA      Design A over splits: mean and SD of each measure, pooled error counts
#   _shift        Design B: posterior batch-shift contrasts against the paired-sera reference
#   _prevalence   Design B: change in weekly seropositive share in the hidden batch
#   _flags        Design B: the section 9.2 failure criteria for batchmix
#
# No tests between methods: Design A splits share most of their training data
# (Nadeau & Bengio 2003), and Design B has one fit per case.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 20261213_0125_heldout_summary.R <data_dir> <heldout_dir> <full_fit_rds> <out_prefix>")
}
data_dir <- args[1]
heldout_dir <- args[2]
full_fit_file <- args[3]
out_prefix <- args[4]

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
data_script <- "20261213_0030_stockholm_data.R"
source(file.path(script_dir, data_script))

CLIP <- 0.001
SPEC_MIN <- 0.98 # section 9.2 proposal; open decision 9
SE_MULT <- 2

outPath <- function(suffix) {
  f <- paste0(out_prefix, suffix)
  if (file.exists(f)) stop("Refusing to overwrite ", f)
  f
}
ci <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)

d <- loadStockholm(data_dir)
full <- readRDS(full_fit_file)
stopifnot(identical(full$data_info$data_script, data_script), full$spec == "mvt_labels_out")
cases <- lapply(list.files(heldout_dir, "^heldout_[AB]_.*\\.rds$", full.names = TRUE), readRDS)
stopifnot(length(cases) > 0, all(vapply(cases, `[[`, "", "data_script") == data_script))
case_script <- vapply(cases, function(cs) if (is.null(cs$heldout_script)) NA_character_ else cs$heldout_script, "")
if (!all(case_script %in% "20261213_0125_heldout_fit.R")) {
  stop("Every case must come from 20261213_0125_heldout_fit.R; found: ",
       paste(unique(case_script), collapse = ", "))
}
bname <- function(b) d$batch_levels[b]

# ---- Per case scores ---------------------------------------------------------

scores <- do.call(rbind, lapply(cases, function(cs) {
  y <- as.integer(cs$held_info$class == 2)
  do.call(rbind, lapply(names(cs$probs), function(meth) {
    p <- cs$probs[[meth]]
    pc <- pmin(pmax(p, CLIP), 1 - CLIP)
    grp <- split(seq_along(y), list(cs$held_info$batch, y), drop = TRUE)
    do.call(rbind, lapply(grp, function(j) {
      cls <- y[j[1]]
      wrong <- if (cls == 1) sum(p[j] <= 0.5) else sum(p[j] > 0.5)
      data.frame(design = cs$design, case = as.character(cs$case), method = meth,
                 batch = bname(cs$held_info$batch[j[1]]),
                 class = if (cls == 1) "positive" else "negative",
                 n = length(j), errors = wrong,
                 rate = 1 - wrong / length(j), # sensitivity or specificity
                 brier = mean((p[j] - cls)^2),
                 log_score = mean(cls * log(pc[j]) + (1 - cls) * log(1 - pc[j])),
                 mcmc_status = if (meth == "batchmix MVT") cs$convergence$status else NA_character_)
    }))
  }))
}))
utils::write.csv(scores, outPath("_cases.csv"), row.names = FALSE)

# ---- Design A over splits ----------------------------------------------------

a <- scores[scores$design == "A", ]
if (nrow(a) > 0) {
  keys <- unique(a[, c("method", "batch", "class")])
  design_a <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    s <- merge(a, keys[i, ])
    data.frame(keys[i, ], splits = nrow(s), held_total = sum(s$n), errors_total = sum(s$errors),
               rate_mean = mean(s$rate), rate_sd = stats::sd(s$rate),
               brier_mean = mean(s$brier), brier_sd = stats::sd(s$brier),
               log_score_mean = mean(s$log_score), log_score_sd = stats::sd(s$log_score),
               mcmc_not_converged = sum(!is.na(s$mcmc_status) & s$mcmc_status != "converged"))
  }))
  utils::write.csv(design_a[order(design_a$class, design_a$batch, design_a$method), ],
                   outPath("_designA.csv"), row.names = FALSE)
}

# ---- Design B: batch shifts against paired sera ------------------------------

# Mean paired difference x[s, b] - x[s, a] over negative sera measured in
# both batches. Model-free; refers to the negative class near the assay floor.
pairedReference <- function(b, a, p) {
  neg <- d$type == "Historical controls"
  xb <- d$X[neg & d$batch == b, p]; names(xb) <- d$sample_id[neg & d$batch == b]
  xa <- d$X[neg & d$batch == a, p]; names(xa) <- d$sample_id[neg & d$batch == a]
  ids <- intersect(names(xb), names(xa))
  if (length(ids) < 5) return(NULL)
  diff <- xb[ids] - xa[ids]
  c(n = length(ids), ref = mean(diff), se = stats::sd(diff) / sqrt(length(ids)))
}

b_neg <- Filter(function(cs) cs$design == "B" && cs$case_spec$class == 1L, cases)
shift <- do.call(rbind, lapply(b_neg, function(cs) {
  b <- match(cs$case_spec$batch, d$batch_levels)
  do.call(rbind, lapply(setdiff(seq_along(d$batch_levels), b), function(a) {
    do.call(rbind, lapply(seq_along(FEATURES), function(p) {
      r <- pairedReference(b, a, p)
      if (is.null(r)) return(NULL)
      dr <- cs$batch_shift[p, b, ] - cs$batch_shift[p, a, ]
      df <- full$parameters$batch_shift[p, b, ] - full$parameters$batch_shift[p, a, ]
      q <- ci(dr)
      data.frame(case = cs$case, hidden_batch = bname(b), other_batch = bname(a), feature = FEATURES[p],
                 n_shared_sera = r[["n"]], reference = r[["ref"]], reference_se = r[["se"]],
                 heldout_mean = mean(dr), heldout_lower = q[1], heldout_upper = q[2],
                 error = mean(dr) - r[["ref"]],
                 # Criterion: the posterior 95% interval, widened by SE_MULT
                 # reference SEs, contains the reference.
                 pass = q[1] - SE_MULT * r[["se"]] <= r[["ref"]] && r[["ref"]] <= q[2] + SE_MULT * r[["se"]],
                 # Context only: the full fit saw these sera, labelled.
                 fullfit_mean = mean(df), fullfit_lower = ci(df)[1], fullfit_upper = ci(df)[2])
    }))
  }))
}))
if (!is.null(shift)) utils::write.csv(shift, outPath("_shift.csv"), row.names = FALSE)

# ---- Design B: change in weekly share in the hidden batch --------------------

prevalence <- do.call(rbind, lapply(b_neg, function(cs) {
  b <- match(cs$case_spec$batch, d$batch_levels)
  do.call(rbind, lapply(names(cs$weekly), function(pop) {
    in_b <- unique(d$week[d$type == pop & d$batch == b])
    w_case <- cs$weekly[[pop]]
    w_full <- full$weekly[[pop]]
    do.call(rbind, lapply(intersect(in_b, w_case$week), function(wk) {
      sc <- w_case$share[, w_case$week == wk]
      sf <- w_full$share[, w_full$week == wk]
      data.frame(case = cs$case, hidden_batch = bname(b), population = pop, week = wk,
                 n = w_case$n[w_case$week == wk],
                 share_full = mean(sf), share_full_lower = ci(sf)[1], share_full_upper = ci(sf)[2],
                 share_heldout = mean(sc), share_heldout_lower = ci(sc)[1], share_heldout_upper = ci(sc)[2],
                 change_pp = 100 * (mean(sc) - mean(sf)))
    }))
  }))
}))
if (!is.null(prevalence)) utils::write.csv(prevalence, outPath("_prevalence.csv"), row.names = FALSE)

# ---- Design B: failure criteria for batchmix ---------------------------------

bm <- scores[scores$design == "B" & scores$method == "batchmix MVT", ]
if (nrow(bm) > 0) {
  flags <- do.call(rbind, lapply(unique(bm$case), function(cs) {
    s <- bm[bm$case == cs, ]
    sh <- if (is.null(shift)) NULL else shift[shift$case == cs, ]
    data.frame(case = cs, mcmc_status = s$mcmc_status[1],
               held_class = paste(unique(s$class), collapse = "+"),
               min_rate = min(s$rate),
               rate_fail = any(s$class == "negative" & s$rate < SPEC_MIN),
               shift_contrasts = if (is.null(sh)) 0L else nrow(sh),
               shift_fail = if (is.null(sh)) NA_integer_ else sum(!sh$pass))
  }))
  utils::write.csv(flags, outPath("_flags.csv"), row.names = FALSE)
}

message("Wrote ", out_prefix, "_*.csv from ", length(cases), " cases.")
