# Summarise the simulation-based calibration runs.
#
# Usage:
#   Rscript 20261213_0055_sbc_summary.R <sbc_dir> <out_prefix>
#
# Writes <out_prefix>_uniformity.csv (one row per cell and quantity) and
# <out_prefix>_ranks_<cell>.png (rank histograms). Refuses to overwrite.
#
# Reading the output:
#   - Ranks take values 0..99, so 10 bins of 10. A correct sampler gives
#     uniform ranks; a U shape means posteriors too narrow, an inverted U
#     too wide, a slope a bias (Talts et al. 2018, Section 4).
#   - The chi-square p-value is per quantity. A cell has up to 40
#     quantities and they are correlated, so some small p-values are
#     expected by chance; the Bonferroni column is a conservative guide,
#     not a decision rule.
#   - Autocorrelated retained draws also bend the histograms, even for a
#     correct sampler. Read a quantity whose median ESS (of 99 retained
#     draws) is low with caution, and rerun with heavier thinning.

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 20261213_0055_sbc_summary.R <sbc_dir> <out_prefix>")
sbc_dir <- args[1]
out_prefix <- args[2]

N_BINS <- 10L
LOW_ESS <- 50

outPath <- function(suffix) {
  f <- paste0(out_prefix, suffix)
  if (file.exists(f)) stop("Refusing to overwrite ", f)
  f
}

runs <- lapply(list.files(sbc_dir, "^sbc_.*\\.rds$", full.names = TRUE), readRDS)
if (length(runs) == 0) stop("No sbc_*.rds files in ", sbc_dir)
by_cell <- split(runs, vapply(runs, `[[`, "", "cell"))

uniformity <- do.call(rbind, lapply(names(by_cell), function(cn) {
  rs <- by_cell[[cn]]
  ranks <- do.call(rbind, lapply(rs, `[[`, "ranks"))
  ess <- do.call(rbind, lapply(rs, `[[`, "ess"))
  reps <- unlist(lapply(rs, `[[`, "reps"))
  if (anyDuplicated(reps)) stop("Cell ", cn, " has duplicated replicates across files.")
  L <- rs[[1]]$L
  stopifnot((L + 1) %% N_BINS == 0)
  out <- do.call(rbind, lapply(colnames(ranks), function(qn) {
    counts <- tabulate(ranks[, qn] %/% ((L + 1) / N_BINS) + 1L, N_BINS)
    data.frame(cell = cn, quantity = qn, n_reps = nrow(ranks),
               p_chisq = stats::chisq.test(counts)$p.value,
               mean_rank_scaled = mean(ranks[, qn]) / L, # 0.5 if unbiased
               ess_median = stats::median(ess[, qn], na.rm = TRUE),
               share_low_ess = mean(ess[, qn] < LOW_ESS, na.rm = TRUE))
  }))
  out$p_bonferroni <- pmin(1, out$p_chisq * nrow(out))
  out$redraw_rate <- {
    rd <- unlist(lapply(rs, `[[`, "n_redraws"))
    sum(rd) / (sum(rd) + length(rd))
  }
  out$median_seconds <- stats::median(unlist(lapply(rs, `[[`, "elapsed")))

  # Rank histograms, one panel per quantity. Single series, so no legend;
  # the grey band is the central 99% range of a bin count under uniformity.
  n <- nrow(ranks)
  band <- stats::qbinom(c(0.005, 0.995), n, 1 / N_BINS)
  hist_df <- do.call(rbind, lapply(colnames(ranks), function(qn) {
    data.frame(quantity = qn, bin = seq_len(N_BINS),
               count = tabulate(ranks[, qn] %/% ((L + 1) / N_BINS) + 1L, N_BINS))
  }))
  hist_df$quantity <- factor(hist_df$quantity, levels = colnames(ranks))
  p <- ggplot(hist_df, aes(bin, count)) +
    annotate("rect", xmin = 0.5, xmax = N_BINS + 0.5, ymin = band[1], ymax = band[2],
             fill = "#e6e6e6") +
    geom_hline(yintercept = n / N_BINS, colour = "#666666", linewidth = 0.3) +
    geom_col(fill = "#257de0", width = 0.85) +
    facet_wrap(~quantity, ncol = 8) +
    scale_x_continuous(NULL, breaks = NULL) +
    scale_y_continuous("Replicates per rank bin", expand = expansion(mult = c(0, 0.05))) +
    labs(title = sprintf("%s: %d replicates, 10 rank bins", cn, n),
         caption = "Grey: central 99% range of a bin count if ranks are uniform. Line: expected count.") +
    theme_minimal(base_size = 8) +
    theme(text = element_text(colour = "#191919"), panel.grid = element_blank(),
          strip.text = element_text(hjust = 0), plot.caption = element_text(colour = "#666666", hjust = 0))
  ggsave(outPath(sprintf("_ranks_%s.png", cn)), p, width = 10,
         height = 1.3 * ceiling(ncol(ranks) / 8) + 0.8, dpi = 200, bg = "white")
  out
}))

utils::write.csv(uniformity, outPath("_uniformity.csv"), row.names = FALSE)
flag <- uniformity[uniformity$p_bonferroni < 0.05 | uniformity$share_low_ess > 0.25, ]
message("Wrote ", out_prefix, "_uniformity.csv and rank histograms for ", length(by_cell), " cells.")
if (nrow(flag) > 0) {
  message("Quantities to look at (Bonferroni p < 0.05, or more than a quarter of replicates with ESS < ",
          LOW_ESS, "):")
  print(flag[, c("cell", "quantity", "p_chisq", "p_bonferroni", "ess_median", "share_low_ess")], row.names = FALSE)
}
