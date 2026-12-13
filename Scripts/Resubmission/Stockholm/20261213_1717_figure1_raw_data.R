# Figure 1: the Stockholm ELISA data as fitted, one panel per batch.
#
# Shows what the model is given: the batches on common axes, so the batch
# shifts are visible; the labelled controls, chosen by class; and the sampled
# people, who fill the gap between the two control groups.
#
# Usage:
#   Rscript 20261213_1717_figure1_raw_data.R <data_dir> <out_prefix>
#
# Output: <out_prefix>.pdf (vector, fonts embedded) and <out_prefix>.png
# (300 dpi). Data as in the fits: 20261213_0030_stockholm_data.R, one row per
# control serum within a batch, Patient 4 excluded.

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript 20261213_1717_figure1_raw_data.R <data_dir> <out_prefix>")
data_dir <- args[1]
out_prefix <- args[2]

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "20261213_0030_stockholm_data.R"))
d <- loadStockholm(data_dir)

# Batches with sampled people first, then the two control-only batches.
panel_order <- c("200702", "200923", "201216", "Blood Donors", "Pregnant volunteers",
                 "201007", "COVID+")
stopifnot(setequal(panel_order, d$batch_levels))

group <- ifelse(d$fixed == 0, "Sampled people",
                ifelse(d$labels == 1, "Negative control", "Positive control"))
df <- data.frame(spike = d$X[, "SPIKE"], rbd = d$X[, "RBD"],
                 batch = d$batch_levels[d$batch], group = group)

# Strip text: batch name, then what the batch holds.
counts <- do.call(rbind, lapply(panel_order, function(b) {
  g <- df$group[df$batch == b]
  n_fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  n_neg <- n_fmt(sum(g == "Negative control"))
  controls <- if (any(g == "Positive control")) {
    paste0(n_neg, " neg. + ", n_fmt(sum(g == "Positive control")), " pos. controls")
  } else {
    paste(n_neg, "neg. controls")
  }
  parts <- c(if (any(g == "Sampled people")) paste(n_fmt(sum(g == "Sampled people")), "sampled"),
             controls)
  data.frame(batch = b, strip = paste0(b, "\n", paste(parts, collapse = ", ")))
}))
df$panel <- factor(counts$strip[match(df$batch, counts$batch)], levels = counts$strip)

# Common references, pooled over batches: the median of the negative controls
# (dashed), against which each batch's shift shows, and the gap between the
# negatives' 99th and the positives' 1st percentile (shaded), as in the
# posterior predictive check.
neg <- df$group == "Negative control"
pos <- df$group == "Positive control"
ref <- data.frame(spike = median(df$spike[neg]), rbd = median(df$rbd[neg]))
gap <- data.frame(
  spike_lo = quantile(df$spike[neg], 0.99, names = FALSE),
  spike_hi = quantile(df$spike[pos], 0.01, names = FALSE),
  rbd_lo = quantile(df$rbd[neg], 0.99, names = FALSE),
  rbd_hi = quantile(df$rbd[pos], 0.01, names = FALSE)
)
if (gap$spike_lo >= gap$spike_hi || gap$rbd_lo >= gap$rbd_hi) {
  stop("Control groups overlap on a feature; the shaded gap is undefined.")
}

# Draw order: sampled people underneath, then negatives, then positives.
df$group <- factor(df$group, levels = c("Sampled people", "Negative control", "Positive control"))
df <- df[order(df$group), ]

ink <- "#191919"
muted <- "#666666"
cols <- c("Sampled people" = "#a3a3a3", "Negative control" = "#257de0",
          "Positive control" = "#f47230")
shapes <- c("Sampled people" = 16, "Negative control" = 16, "Positive control" = 17)
sizes <- c("Sampled people" = 0.6, "Negative control" = 0.6, "Positive control" = 0.9)
alphas <- c("Sampled people" = 0.65, "Negative control" = 0.6, "Positive control" = 0.9)
lims <- range(c(df$spike, df$rbd)) + c(-0.1, 0.1)
font <- "Liberation Sans"

p <- ggplot(df, aes(spike, rbd)) +
  annotate("rect", xmin = gap$spike_lo, xmax = gap$spike_hi, ymin = -Inf, ymax = Inf,
           fill = "#efefef") +
  annotate("rect", ymin = gap$rbd_lo, ymax = gap$rbd_hi, xmin = -Inf, xmax = Inf,
           fill = "#efefef") +
  geom_vline(xintercept = ref$spike, colour = muted, linewidth = 0.25, linetype = "22") +
  geom_hline(yintercept = ref$rbd, colour = muted, linewidth = 0.25, linetype = "22") +
  geom_point(aes(colour = group, shape = group, size = group, alpha = group), stroke = 0) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_shape_manual(values = shapes, name = NULL) +
  scale_size_manual(values = sizes, name = NULL) +
  scale_alpha_manual(values = alphas, name = NULL) +
  facet_wrap(~panel, ncol = 4) +
  coord_equal(xlim = lims, ylim = lims, expand = FALSE) +
  labs(x = "log SPIKE", y = "log RBD") +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  theme_minimal(base_size = 8, base_family = font) +
  theme(
    text = element_text(colour = ink),
    axis.text = element_text(colour = muted, size = 6.5),
    axis.title = element_text(size = 8),
    strip.text = element_text(hjust = 0, size = 7, colour = ink, lineheight = 1.05,
                              margin = margin(b = 3)),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e6e6e6", linewidth = 0.2),
    panel.spacing = unit(6, "pt"),
    legend.position = c(0.875, 0.25),
    legend.justification = c(0.5, 0.5),
    legend.text = element_text(size = 7.5),
    legend.key.size = unit(10, "pt"),
    plot.margin = margin(4, 6, 4, 4)
  )

w <- 17 / 2.54
h <- 9.8 / 2.54
ggsave(paste0(out_prefix, ".pdf"), p, width = w, height = h, device = cairo_pdf)
ggsave(paste0(out_prefix, ".png"), p, width = w, height = h, dpi = 300, bg = "white")

message(sprintf("Reference (pooled negative median): SPIKE %.3f, RBD %.3f", ref$spike, ref$rbd))
message(sprintf("Gap: SPIKE (%.3f, %.3f), RBD (%.3f, %.3f)", gap$spike_lo, gap$spike_hi,
                gap$rbd_lo, gap$rbd_hi))
message("Wrote ", out_prefix, ".{pdf,png}")
