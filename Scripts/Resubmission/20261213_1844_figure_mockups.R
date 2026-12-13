# Mock-ups of main-text Figures 2-6.
#
# Figures 2-4 (S1, S4, held-out Design B) show RANDOM PLACEHOLDER VALUES: the
# studies have not been run. Each value is drawn from a distribution centred
# on zero difference (or on nominal coverage), with no expected pattern built
# in, so the mock-ups fix layout only and anchor no result. Every one says so
# in its title. Figures 5 and 6 use the committed Stockholm fits.
#
# Usage:
#   Rscript 20261213_1844_figure_mockups.R <repo_root> <stockholm_data_dir> <out_dir>
#
# Reads, under <repo_root>/Analysis/Resubmission/Stockholm/:
#   20261213_sensitivity/report_mvn8/20261213_sensitivity_mvn8_{seroprevalence,convergence}.csv
#   20261213_interaction/report/20261213_interaction_ppc.csv
#   20261213_interaction/fits/stockholm_{mvt_labels_out,mvt_labels_out_interaction}.rds
# Writes <out_dir>/20261213_1844_figure{2..6}_*.{pdf,png}.

# Rscript may start in the C locale, which turns non-ASCII labels into "..".
invisible(Sys.setlocale("LC_CTYPE", "C.UTF-8"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 20261213_1844_figure_mockups.R <repo_root> <stockholm_data_dir> <out_dir>")
}
repo <- args[1]
data_dir <- args[2]
out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stamp <- "20261213_1844"
stk <- file.path(repo, "Analysis", "Resubmission", "Stockholm")

# ---- Shared style ------------------------------------------------------------

ink <- "#191919"
muted <- "#666666"
blue <- "#257de0"
orange <- "#f47230"
aqua <- "#00b894"
font <- "Liberation Sans"
mock_title <- "MOCK-UP: random placeholder values, not results"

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
    plot.subtitle = element_text(size = 7, colour = muted),
    plot.tag = element_text(size = 9, face = "bold")
  )

save_fig <- function(p, name, w_cm, h_cm) {
  f <- file.path(out_dir, paste0(stamp, "_", name))
  ggsave(paste0(f, ".pdf"), p, width = w_cm / 2.54, height = h_cm / 2.54, device = cairo_pdf)
  ggsave(paste0(f, ".png"), p, width = w_cm / 2.54, height = h_cm / 2.54, dpi = 300, bg = "white")
  message("Wrote ", f, ".{pdf,png}")
}

mock_annotation <- function(subtitle) {
  plot_annotation(title = mock_title, subtitle = subtitle,
                  theme = theme(plot.title = element_text(family = font, face = "bold", size = 9, colour = ink),
                                plot.subtitle = element_text(family = font, size = 7, colour = muted)))
}

set.seed(20261213)

# ---- Figure 2: S1 (mock) -----------------------------------------------------

scenarios <- c("D1 Base", "D2 Batch-free", "D3 Varying batch effects",
               "D4 Varying class representation", "D5 Varying batch size",
               "D6 MVT generated", "D7 Log-Poisson", "D8 P = 15", "D9 Hardest")
scen_f <- factor(scenarios, levels = rev(scenarios))
n_sim <- 200

f2a_methods <- c("batchmix-MVT (M2)", "batchmix-MVN (M1)", "No batch term (M4)",
                 "ComBat → LR (M8)", "Random forest (M10)")
f2a <- expand.grid(scenario = scen_f, method = factor(f2a_methods, levels = f2a_methods))
f2a$diff <- rnorm(nrow(f2a), 0, 0.012)
f2a$mcse <- abs(rnorm(nrow(f2a), 0.004, 0.001))

p2a <- ggplot(f2a, aes(diff, scenario)) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = diff - 2 * mcse, xmax = diff + 2 * mcse), height = 0,
                 colour = blue, linewidth = 0.5) +
  geom_point(colour = blue, size = 1.2) +
  facet_wrap(~method, nrow = 1) +
  labs(x = "Brier score minus ComBat → MVT mixture (M6); below 0 is better", y = NULL,
       title = "Classification of unlabelled items (E1), paired difference ± 2 MCSE") +
  base_theme

f2b_methods <- c("batchmix-MVT (M2)", "ComBat → MVT mixture (M6)", "No batch term (M4)")
f2b <- expand.grid(scenario = scen_f, method = factor(f2b_methods, levels = f2b_methods))
f2b$bias <- rnorm(nrow(f2b), 0, 0.8)
f2b$bias_mcse <- abs(rnorm(nrow(f2b), 0.25, 0.05))
f2b$cover <- pmin(99.5, rnorm(nrow(f2b), 95, 1.5))
f2b$cover_mcse <- sqrt(f2b$cover / 100 * (1 - f2b$cover / 100) / n_sim) * 100
long2b <- rbind(
  data.frame(f2b[, c("scenario", "method")], measure = "Bias (percentage points)",
             est = f2b$bias, lo = f2b$bias - 2 * f2b$bias_mcse, hi = f2b$bias + 2 * f2b$bias_mcse),
  data.frame(f2b[, c("scenario", "method")], measure = "95% interval coverage (%)",
             est = f2b$cover, lo = f2b$cover - 2 * f2b$cover_mcse, hi = pmin(100, f2b$cover + 2 * f2b$cover_mcse))
)
long2b$measure <- factor(long2b$measure, levels = c("Bias (percentage points)", "95% interval coverage (%)"))
ref2b <- data.frame(measure = factor(levels(long2b$measure), levels = levels(long2b$measure)),
                    x = c(0, 95))
cols3 <- setNames(c(blue, orange, aqua), f2b_methods)
shapes3 <- setNames(c(16, 17, 15), f2b_methods)
dodge <- position_dodge(width = 0.65)

p2b <- ggplot(long2b, aes(est, scenario, colour = method, shape = method)) +
  geom_vline(data = ref2b, aes(xintercept = x), colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45, position = dodge) +
  geom_point(size = 1.2, position = dodge) +
  scale_colour_manual(values = cols3) +
  scale_shape_manual(values = shapes3) +
  facet_wrap(~measure, nrow = 1, scales = "free_x") +
  labs(x = NULL, y = NULL,
       title = "Share of class 2 among unlabelled items (E3), estimate ± 2 MCSE") +
  base_theme

p2 <- p2a / p2b + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = font, size = 9, face = "bold"))
p2 <- p2 + mock_annotation(sprintf(
  "Layout for Study 1 (9 scenarios, n_sim = %d assumed). Values drawn at random around no difference and nominal coverage.",
  n_sim))
save_fig(p2, "figure2_S1_MOCKUP", 17, 15)

# ---- Figure 3: S4 semi-synthetic Stockholm (mock) ----------------------------

f3_methods <- c("batchmix-MVT (M2)", "batchmix-MVT, global weights (M11)", "batchmix-MVN (M1)",
                "ComBat → MVT mixture (M6)", "No batch term (M4)",
                "Logistic regression (M7)", "SVM (M9)", "Random forest (M10)")
has_interval <- f3_methods %in% f3_methods[1:5]
mech <- c("All positives (pos_quantile = 1)", "Weaker half of positives (pos_quantile = 0.5)")
f3 <- expand.grid(method = factor(f3_methods, levels = rev(f3_methods)),
                  mechanism = factor(mech, levels = mech))
f3$interval <- has_interval[match(f3$method, f3_methods)]
f3$bias <- rnorm(nrow(f3), 0, 1)
f3$bias_mcse <- abs(rnorm(nrow(f3), 0.3, 0.05))
f3$cover <- ifelse(f3$interval, pmin(99.5, rnorm(nrow(f3), 95, 1.5)), NA)
f3$cover_mcse <- sqrt(f3$cover / 100 * (1 - f3$cover / 100) / n_sim) * 100
f3$width <- ifelse(f3$interval, rnorm(nrow(f3), 12, 1), NA)
f3$width_mcse <- ifelse(f3$interval, abs(rnorm(nrow(f3), 0.15, 0.03)), NA)
measures3 <- c("Bias (pp)", "95% interval coverage (%)", "Mean interval width (pp)")
long3 <- rbind(
  data.frame(f3[, c("method", "mechanism")], measure = measures3[1], est = f3$bias,
             lo = f3$bias - 2 * f3$bias_mcse, hi = f3$bias + 2 * f3$bias_mcse),
  data.frame(f3[, c("method", "mechanism")], measure = measures3[2], est = f3$cover,
             lo = f3$cover - 2 * f3$cover_mcse, hi = pmin(100, f3$cover + 2 * f3$cover_mcse)),
  data.frame(f3[, c("method", "mechanism")], measure = measures3[3], est = f3$width,
             lo = f3$width - 2 * f3$width_mcse, hi = f3$width + 2 * f3$width_mcse)
)
long3$measure <- factor(long3$measure, levels = measures3)
long3 <- long3[!is.na(long3$est), ]
ref3 <- data.frame(measure = factor(measures3[1:2], levels = measures3), x = c(0, 95))
cols_mech <- setNames(c(blue, orange), mech)
shapes_mech <- setNames(c(16, 17), mech)

p3 <- ggplot(long3, aes(est, method, colour = mechanism, shape = mechanism)) +
  geom_vline(data = ref3, aes(xintercept = x), colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.3, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = cols_mech) +
  scale_shape_manual(values = shapes_mech) +
  facet_wrap(~measure, nrow = 1, scales = "free_x") +
  labs(x = NULL, y = NULL,
       title = "Weekly seroprevalence among donors, averaged over the 20 weeks, estimate ± 2 MCSE") +
  base_theme +
  theme(panel.spacing.x = unit(14, "pt")) +
  mock_annotation(paste0(
    "Layout for Study 4. Classifiers (M7, M9, M10) give no interval, so they appear in the bias panel only.\n",
    "Add the worst week beside the average (protocol §5.2)."))
save_fig(p3, "figure3_S4_MOCKUP", 17, 8.5)

# ---- Figure 4: held-out controls, Design B (mock) ----------------------------

ho_batches <- c("200702", "200923", "201216", "Blood Donors", "Pregnant volunteers")
f4a <- expand.grid(batch = factor(ho_batches, levels = rev(ho_batches)),
                   feature = factor(c("log SPIKE", "log RBD"), levels = c("log SPIKE", "log RBD")))
f4a$ref_se <- abs(rnorm(nrow(f4a), 0.03, 0.008))
f4a$err <- rnorm(nrow(f4a), 0, 0.04)
f4a$err_lo <- f4a$err - abs(rnorm(nrow(f4a), 0.08, 0.02))
f4a$err_hi <- f4a$err + abs(rnorm(nrow(f4a), 0.08, 0.02))

p4a <- ggplot(f4a, aes(err, batch)) +
  geom_errorbarh(aes(xmin = -2 * ref_se, xmax = 2 * ref_se), height = 0, colour = "#e0e0e0",
                 linewidth = 4) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = err_lo, xmax = err_hi), height = 0, colour = blue, linewidth = 0.5) +
  geom_point(colour = blue, size = 1.3) +
  facet_wrap(~feature, nrow = 1) +
  labs(x = "Error in batch shift contrast, posterior minus paired-serum reference (log units)",
       y = "Batch whose controls\nare held out",
       title = "Batch shift with the batch's controls removed (mean, 95% interval; grey, ± 2 reference SE)") +
  base_theme

f4_methods <- c("batchmix-MVT", "LR", "Scaled LR", "ComBat → LR", "SVM", "Random forest")
cases_spec <- ho_batches
cases_sens <- c("COVID+ positives", "201007 positives")
f4b <- rbind(
  expand.grid(case = cases_spec, method = f4_methods, measure = "Specificity, held-out negatives",
              stringsAsFactors = FALSE),
  expand.grid(case = cases_sens, method = f4_methods, measure = "Sensitivity, held-out positives",
              stringsAsFactors = FALSE)
)
f4b$value <- pmin(1, 1 - abs(rnorm(nrow(f4b), 0, 0.02)))
f4b$case <- factor(f4b$case, levels = rev(c(cases_spec, cases_sens)))
f4b$method <- factor(f4b$method, levels = f4_methods)
f4b$measure <- factor(f4b$measure, levels = c("Specificity, held-out negatives",
                                              "Sensitivity, held-out positives"))

p4b <- ggplot(f4b, aes(value, case)) +
  geom_vline(data = data.frame(measure = factor("Specificity, held-out negatives",
                                                levels = levels(f4b$measure)), x = 0.98),
             aes(xintercept = x), colour = muted, linewidth = 0.3, linetype = "22") +
  geom_point(colour = blue, size = 1.3) +
  facet_grid(measure ~ method, scales = "free_y", space = "free_y",
             labeller = labeller(measure = label_wrap_gen(16))) +
  scale_x_continuous(limits = c(0.9, 1), breaks = c(0.9, 1), labels = c("0.9", "1")) +
  labs(x = "Proportion classified correctly at probability 0.5 (dashed: proposed failure threshold 0.98)",
       y = NULL, title = "Classification of the held-out controls") +
  base_theme +
  theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.x = unit(8, "pt"))

p4 <- p4a / p4b + plot_layout(heights = c(1, 1.3)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = font, size = 9, face = "bold"))
p4 <- p4 + mock_annotation(paste0(
  "Layout for held-out Design B (protocol §9.2): one fit per case. ",
  "The 201216 row needs a flag:\nits sera are also labelled in 201007 (repeat correlation 0.75). LR, logistic regression."))
save_fig(p4, "figure4_heldout_MOCKUP", 17, 14)

# ---- Figure 5: Stockholm seroprevalence (real) -------------------------------

# The MVN fit here is the 8-chain rerun; the 4-chain fit failed (two modes).
sp <- utils::read.csv(file.path(stk, "20261213_sensitivity", "report_mvn8",
                                "20261213_sensitivity_mvn8_seroprevalence.csv"))
conv <- utils::read.csv(file.path(stk, "20261213_sensitivity", "report_mvn8",
                                  "20261213_sensitivity_mvn8_convergence.csv"))
sp <- sp[sp$week != "overall" & sp$population %in% c("Blood donors", "Pregnant volunteers"), ]
sp$week <- as.integer(sp$week)
main <- sp[sp$spec == "mvt_labels_out", ]
pub <- unique(main[, c("population", "week", "published", "published_lower", "published_upper")])

lab_main <- "batchmix-MVT (main analysis)"
lab_pub <- "Castro Dopico et al. (published)"
# Weeks are not contiguous (gaps of up to 10 weeks), so each week is a point
# with its interval; no line joins weeks.
fig5a <- rbind(
  data.frame(population = main$population, week = main$week - 0.2, source = lab_main,
             est = main$prev_mean, lo = main$prev_lower, hi = main$prev_upper),
  data.frame(population = pub$population, week = pub$week + 0.2, source = lab_pub,
             est = pub$published, lo = pub$published_lower, hi = pub$published_upper)
)
fig5a$source <- factor(fig5a$source, levels = c(lab_main, lab_pub))
p5a <- ggplot(fig5a, aes(week, 100 * est, colour = source, shape = source)) +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0, linewidth = 0.4) +
  geom_point(size = 1.1) +
  scale_colour_manual(values = setNames(c(blue, orange), c(lab_main, lab_pub))) +
  scale_shape_manual(values = setNames(c(16, 17), c(lab_main, lab_pub))) +
  facet_wrap(~population, nrow = 1) +
  labs(x = "Week of sampling (2020)", y = "Seroprevalence (%)",
       title = "Weekly seroprevalence with 95% intervals") +
  base_theme

# Panel B: each sensitivity analysis as the spread of its weekly differences
# from the main analysis. Specifications that failed the convergence rule are
# left out and named in the heading.
sens_labels <- c(
  mvn_labels_out = "MVN likelihood (3 of 8 chains kept)",
  mvt_labels_out_interaction = "Batch-by-class interaction",
  mvt_default = "Controls counted in class proportions",
  mvt_global_labels_out = "Global class weights",
  mvt_global = "Global weights, controls counted (closest to v2)",
  mvt_labels_out_mscale_0.1 = "Shift prior scale fixed (m_scale = 0.1)",
  mvt_labels_out_mscale_0.01 = "Shift prior scale fixed (m_scale = 0.01)",
  mvt_labels_out_fixed_sscale = "Batch-scale prior fixed (sample_s_scale = FALSE)"
)
failed <- conv$spec[conv$status == "failed"]
failed_note <- if (length(failed)) {
  paste0("Not shown, failed to converge: ", paste(failed, collapse = ", "), ".")
} else {
  sprintf("All %d specifications pass the convergence rule, %d of them as partial (chains dropped).",
          nrow(conv), sum(conv$status == "partial"))
}
shown <- setdiff(names(sens_labels), failed)
diffs <- merge(sp[sp$spec %in% shown, c("spec", "population", "week", "prev_mean")],
               main[, c("population", "week", "prev_mean")], by = c("population", "week"),
               suffixes = c("", "_main"))
diffs$diff <- 100 * (diffs$prev_mean - diffs$prev_mean_main)
summ <- do.call(rbind, lapply(split(diffs, list(diffs$spec, diffs$population), drop = TRUE), function(z) {
  data.frame(spec = z$spec[1], population = z$population[1], mean = mean(z$diff),
             lo = min(z$diff), hi = max(z$diff))
}))
summ$label <- factor(sens_labels[summ$spec], levels = rev(sens_labels[shown]))

p5b <- ggplot(summ, aes(mean, label)) +
  geom_vline(xintercept = 0, colour = muted, linewidth = 0.3) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = blue, linewidth = 0.5) +
  geom_point(colour = blue, size = 1.3) +
  facet_wrap(~population, nrow = 1) +
  labs(x = "Difference from main analysis (pp): mean over weeks, range across weeks",
       y = NULL, title = "Sensitivity analyses") +
  base_theme

# free() keeps panel B's long labels from pushing panel A to the right.
p5 <- p5a / free(p5b) + plot_layout(heights = c(1.3, 1)) +
  plot_annotation(
    tag_levels = "A",
    title = paste("Stockholm: real results.", failed_note),
    theme = theme(plot.title = element_text(family = font, size = 7.5, colour = muted))
  ) &
  theme(plot.tag = element_text(family = font, size = 9, face = "bold"))
save_fig(p5, "figure5_stockholm_prevalence", 17, 14.5)

# ---- Figure 6: Stockholm posterior predictive check (real) -------------------

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(script_dir, "Stockholm", "20261213_0030_stockholm_data.R"))
d <- loadStockholm(data_dir)
show_batches <- c("200923", "Blood Donors", "COVID+")
model_labels <- c(mvt_labels_out = "Main analysis", mvt_labels_out_interaction = "With interaction")

obs6 <- do.call(rbind, lapply(c("SPIKE", "RBD"), function(ft) {
  data.frame(batch = d$batch_levels[d$batch], feature = paste("log", ft), x = d$X[, ft])
}))
obs6 <- obs6[obs6$batch %in% show_batches, ]
rep6 <- do.call(rbind, lapply(names(model_labels), function(sp_name) {
  f <- readRDS(file.path(stk, "20261213_interaction", "fits", paste0("stockholm_", sp_name, ".rds")))
  draws <- attr(f$ppc, "draws")
  if (is.null(draws)) stop(sp_name, ": no saved replicate datasets.")
  do.call(rbind, lapply(seq_along(draws), function(i) {
    do.call(rbind, lapply(c("SPIKE", "RBD"), function(ft) {
      data.frame(model = model_labels[[sp_name]], draw = i,
                 batch = d$batch_levels[d$batch], feature = paste("log", ft), x = draws[[i]][, match(ft, colnames(d$X))])
    }))
  }))
}))
rep6 <- rep6[rep6$batch %in% show_batches, ]
obs6 <- do.call(rbind, lapply(model_labels, function(m) cbind(model = m, obs6)))
for (df_name in c("obs6", "rep6")) {
  df <- get(df_name)
  df$batch <- factor(df$batch, levels = show_batches)
  df$feature <- factor(df$feature, levels = c("log SPIKE", "log RBD"))
  df$model <- factor(df$model, levels = model_labels)
  assign(df_name, df)
}
lims6 <- c(-3.6, 1.6)
rep6 <- rep6[rep6$x >= lims6[1] & rep6$x <= lims6[2], ]

p6a <- ggplot() +
  geom_density(data = rep6, aes(x, group = draw), colour = blue, alpha = 0.3, linewidth = 0.2,
               bw = "nrd0") +
  geom_density(data = obs6, aes(x), colour = ink, linewidth = 0.45) +
  facet_grid(batch ~ model + feature, scales = "free_y") +
  scale_x_continuous(limits = lims6, breaks = c(-3, -2, -1, 0, 1)) +
  labs(x = NULL, y = "Density",
       title = "Observed (black) against 20 replicated datasets (blue), three batches") +
  base_theme +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0))

ppc <- utils::read.csv(file.path(stk, "20261213_interaction", "report", "20261213_interaction_ppc.csv"))
ppc$verdict <- ifelse(ppc$ppp < 0.025, "Observed above replicates",
                      ifelse(ppc$ppp > 0.975, "Observed below replicates", "Consistent"))
ppc$stat <- ifelse(ppc$feature == "both", "corr.",
                   paste(ifelse(ppc$feature == "SPIKE", "S", "R"), ppc$statistic))
stat_levels <- c(as.vector(t(outer(c("S", "R"), c("mean", "sd", "q01", "q99", "mid_share"), paste))), "corr.")
ppc$stat <- factor(ppc$stat, levels = stat_levels)
ppc$batch_name <- factor(ppc$batch_name, levels = rev(d$batch_levels))
ppc$model <- factor(model_labels[ppc$spec], levels = model_labels)
verdict_cols <- c("Observed above replicates" = orange, "Consistent" = "#e6e6e6",
                  "Observed below replicates" = blue)
counts6 <- aggregate(verdict ~ model, ppc, function(v) sum(v != "Consistent"))
counts6$label <- sprintf("%s: %d of %d flagged", counts6$model, counts6$verdict,
                         sum(ppc$model == counts6$model[1]))

p6b <- ggplot(ppc, aes(stat, batch_name, fill = verdict)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  scale_fill_manual(values = verdict_cols, breaks = names(verdict_cols)) +
  facet_wrap(~model, nrow = 1,
             labeller = as_labeller(setNames(counts6$label, counts6$model))) +
  labs(x = "Statistic (S = log SPIKE, R = log RBD)", y = NULL,
       title = "Posterior predictive p-values outside (0.025, 0.975), 200 replicates") +
  base_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

p6 <- p6a / p6b + plot_layout(heights = c(1.5, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = font, size = 9, face = "bold"))
save_fig(p6, "figure6_stockholm_ppc", 17, 16)
