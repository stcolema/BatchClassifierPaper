# Figure 4: held-out controls, Stockholm Design B.
#
# Usage:
#   Rscript 20261213_2100_figure4_heldout.R <designB_summary_dir> <out_prefix>
#
# Reads b_shift.csv and b_cases.csv written by 20261213_0125_heldout_summary.R
# (committed under Analysis/Resubmission/Stockholm/20261213_heldout/designB/summary).
# Writes <out_prefix>.{pdf,png}; refuses to overwrite.
#
# Panel A: error in each batch-shift contrast (posterior minus paired-serum
#   reference) for the fit with the hidden batch's controls unlabelled, with the
#   full fit's posterior mean beside it. The grey band is +/- 2 reference SE; a
#   contrast fails the section 9.2 check when its interval misses the band.
# Panel B: proportion of hidden controls classified correctly at probability
#   0.5, with exact (Clopper-Pearson) 95% binomial intervals.

invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 20261213_2100_figure4_heldout.R <designB_summary_dir> <out_prefix>")
sum_dir <- args[1]
out_prefix <- args[2]
if (any(file.exists(paste0(out_prefix, c(".pdf", ".png"))))) stop("Output exists: ", out_prefix)

ink <- "#191919"
muted <- "#666666"
blue <- "#257de0"
font <- "Liberation Sans"

base_theme <- theme_minimal(base_size = 8, base_family = font) +
  theme(
    text = element_text(colour = ink),
    axis.text = element_text(colour = muted, size = 6.5),
    axis.title = element_text(size = 7.5),
    strip.text = element_text(hjust = 0, size = 7, colour = ink),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.2),
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 7),
    legend.title = element_blank(),
    legend.key.size = unit(9, "pt"),
    plot.title = element_text(size = 8.5, face = "bold"),
    plot.tag = element_text(size = 9, face = "bold")
  )

batch_order <- c("200702", "200923", "201216", "Blood Donors", "Pregnant volunteers")

# ---- Panel A: shift contrasts ------------------------------------------------

s <- read.csv(file.path(sum_dir, "b_shift.csv"), stringsAsFactors = FALSE)
s$feature <- factor(paste("log", s$feature), levels = c("log SPIKE", "log RBD"))
s$err_lo <- s$heldout_lower - s$reference
s$err_hi <- s$heldout_upper - s$reference
s$err_ho <- s$heldout_mean - s$reference
s$err_ff <- s$fullfit_mean - s$reference
s$band <- 2 * s$reference_se
ord <- order(match(s$hidden_batch, batch_order), match(s$other_batch, c(batch_order, "201007")))
s$pair <- paste0(s$hidden_batch, " − ", s$other_batch, "  (n = ", s$n_shared_sera, ")")
s$pair <- factor(s$pair, levels = rev(unique(s$pair[ord])))

# The check in the summary script, recomputed so the figure cannot drift from it.
stopifnot(identical(s$pass, s$err_hi >= -s$band & s$err_lo <= s$band))

pa <- ggplot(s, aes(y = pair)) +
  geom_errorbarh(aes(xmin = -band, xmax = band), height = 0, colour = "#dddddd", linewidth = 3.2) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = err_lo, xmax = err_hi), height = 0, colour = blue, linewidth = 0.5) +
  geom_point(aes(x = err_ho, shape = "Controls held out: mean, 95% interval"), colour = blue, size = 1.3) +
  geom_point(aes(x = err_ff, shape = "All controls labelled: mean"), colour = ink, size = 1.3, stroke = 0.4) +
  scale_shape_manual(values = c("Controls held out: mean, 95% interval" = 16,
                                "All controls labelled: mean" = 1),
                     breaks = c("Controls held out: mean, 95% interval", "All controls labelled: mean")) +
  guides(shape = guide_legend(override.aes = list(colour = c(blue, ink)))) +
  facet_wrap(~feature, nrow = 1) +
  labs(x = "Posterior batch-shift contrast minus paired-serum reference (grey: ± 2 reference SE)",
       y = "Hidden batch − other batch (shared sera)",
       title = "Batch-shift contrasts") +
  base_theme

# ---- Panel B: classification --------------------------------------------------

cs <- read.csv(file.path(sum_dir, "b_cases.csv"), stringsAsFactors = FALSE)
method_names <- c("batchmix MVT" = "batchmix\n(MVT)", "LR" = "LR", "LR scaled" = "Scaled\nLR",
                  "ComBat LR" = "ComBat\n→ LR", "SVM" = "SVM", "RF" = "Random\nforest")
stopifnot(setequal(cs$method, names(method_names)))
cs$method <- factor(method_names[cs$method], levels = method_names)
cs$correct <- cs$n - cs$errors
ci <- t(mapply(function(k, n) binom.test(k, n)$conf.int, cs$correct, cs$n))
cs$lo <- ci[, 1]
cs$hi <- ci[, 2]
cs$prop <- cs$correct / cs$n
cs$measure <- factor(ifelse(cs$class == "negative", "Specificity, hidden negatives",
                            "Sensitivity, hidden positives"),
                    levels = c("Specificity, hidden negatives", "Sensitivity, hidden positives"))
case_order <- c(batch_order, "201007", "COVID+")
cs$label <- paste0(cs$batch, ifelse(cs$batch == "201216", "†", ""), " (n = ", cs$n, ")")
cs$label <- factor(cs$label, levels = rev(unique(cs$label[order(match(cs$batch, case_order))])))

pb <- ggplot(cs, aes(prop, label)) +
  geom_vline(data = data.frame(measure = factor("Specificity, hidden negatives", levels = levels(cs$measure)),
                               x = 0.98),
             aes(xintercept = x), colour = muted, linewidth = 0.3, linetype = "22") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = blue, linewidth = 0.5) +
  geom_point(colour = blue, size = 1.3) +
  facet_grid(measure ~ method, scales = "free_y", space = "free_y",
             labeller = labeller(measure = label_wrap_gen(14))) +
  scale_x_continuous(limits = c(0.88, 1), breaks = c(0.9, 0.95, 1), labels = c("0.9", "0.95", "1")) +
  labs(x = "Proportion correct at probability 0.5, exact 95% interval (dashed: proposed threshold 0.98)",
       y = NULL, title = "Classification of the hidden controls") +
  base_theme +
  theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.x = unit(7, "pt"))

p <- pa / pb + plot_layout(heights = c(1.45, 1)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = font, size = 9, face = "bold"))

ggsave(paste0(out_prefix, ".pdf"), p, width = 17 / 2.54, height = 17 / 2.54, device = cairo_pdf)
ggsave(paste0(out_prefix, ".png"), p, width = 17 / 2.54, height = 17 / 2.54, dpi = 300, bg = "white")
message("Wrote ", out_prefix, ".{pdf,png}")
