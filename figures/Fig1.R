### Written by Valeria Anorve-Garibay
# Figure 1
# a: total archaic sequence recovered before and after filtering (analyses/summary_stats/01.SequenceRecovered.R)
# b: total archaic sequence per individual by region (analyses/summary_stats/02.PerIndividualStats.R)
# c: affinity to the Altai Neanderthal vs the Altai Denisovan (analyses/archaic_affinity/04.SummarizeAffinity.R)
# d: total archaic sequence recovered as a function of sample size (analyses/summary_stats/03.CoverageBySampleSize.R)

library(dplyr)
library(tidyr)
library(data.table)
library(MASS)
library(ggplot2)
library(cowplot)
library(metR)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
SUMM = file.path(BASE, "output/summary_stats")
AFFINITY = file.path(BASE, "output/archaic_affinity")
FIG_MAIN = file.path(THESIS, "figures/main")

# a
seq_recovered = read.table(file.path(SUMM, "sequence_recovered.txt"), header = TRUE, sep = "\t")
seq_long = seq_recovered %>%
  pivot_longer(cols = c(raw_gb, filtered_gb), names_to = "type", values_to = "total_gb")
seq_long$dataset = factor(seq_long$dataset, levels = c("MXB", "MXL", "Pima and Maya"))
seq_long$type = factor(seq_long$type, levels = c("raw_gb", "filtered_gb"), labels = c("All fragments", "After filtering"))

lab_da = seq_long %>%
  group_by(dataset) %>%
  summarise(y_pos = max(total_gb), n = format(n[1], big.mark = ","), .groups = "drop")

pltA = ggplot(seq_long, aes(x = dataset, y = total_gb, fill = type, color = type)) +
  geom_col(position = "identity") +
  geom_text(data = lab_da, aes(x = dataset, y = y_pos, label = n), vjust = -0.6, inherit.aes = FALSE, size = 4) +
  labs(x = "", y = "Total sequence recovered (Gb)", fill = "") +
  theme_cowplot() +
  expand_limits(y = max(lab_da$y_pos) * 1.15) +
  theme(legend.position = "none") +
  scale_fill_manual(values = c("gray70", "white")) +
  scale_color_manual(values = c("gray70", "black"))

# b
summaries = read.table(file.path(SUMM, "per_individual_summary.txt"), header = TRUE, sep = "\t")
summaries$new_region = factor(summaries$new_region,
                              levels = c("MXB", "AMERICA", "EUROPE", "CENTRAL_SOUTH_ASIA", "EAST_ASIA", "MIDDLE_EAST", "OCEANIA"))
scale_factor = max(summaries$total_length / 1e6) / max(summaries$aut_pb * 100)

pltB = ggplot(summaries, aes(x = new_region, y = total_length / 1e6)) +
  geom_violin(trim = FALSE, fill = "white", color = "black", linewidth = 0.4) +
  labs(x = "") +
  scale_y_continuous(
    name = "Total length introgressed (Mb)",
    sec.axis = sec_axis(~ . / scale_factor, name = "% of genome introgressed")
  ) +
  theme_cowplot() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, margin = margin(t = 2)),
    legend.position = "none"
  )

# c
sim_wide = fread(file.path(AFFINITY, "affinity_representative_tracts.txt"))
arch_labels = c(AltaiNeandertal = "Altai Neanderthal",
                Vindija33.19 = "Vindija Neanderthal",
                Denisova = "Altai Denisovan",
                `Chagyrskaya-Phalanx` = "Chagyrskaya Neanderthal")

# 2D kernel density of affinity to two archaic genomes (same as analyses/archaic_affinity/05.SuppFig6.R)
plot_arch_contour_gg = function(dt, xcol, ycol, levels = c(seq(0.3, 0.9, 0.1), 1:10), n = 100, lims = c(0, 1, 0, 1)) {
  X = dt[[xcol]]
  Y = dt[[ycol]]
  o = is.finite(X) & is.finite(Y)
  kd = kde2d(X[o], Y[o], n = n, lims = lims)
  kd_df = expand.grid(x = kd$x, y = kd$y)
  kd_df$z = as.vector(kd$z)
  ggplot(kd_df, aes(x, y, z = z)) +
    geom_abline(slope = 1, intercept = 0, colour = "red", linewidth = 0.6, linetype = 2) +
    geom_contour(breaks = levels, colour = "black", linewidth = 0.3, linetype = 5) +
    geom_text_contour(breaks = levels, stroke = 0.2, skip = 0, size = 3,
                      label.placer = label_placer_flattest(), color = "gray40") +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 1)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 1)) +
    labs(x = paste("Affinity to", arch_labels[xcol]), y = paste("Affinity to", arch_labels[ycol])) +
    theme_cowplot() +
    theme(
      panel.grid.major = element_line(linetype = 3, colour = "gray80"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.text = element_text(colour = "black"),
      axis.ticks = element_line(colour = "black")
    )
}
pltC = plot_arch_contour_gg(sim_wide, "AltaiNeandertal", "Denisova")

# d
res = read.table(file.path(SUMM, "coverage_by_sample_size_1KGP.txt"), header = TRUE, sep = "\t")
res$pop = factor(res$pop, levels = c("EUROPE", "EAST_ASIA", "PUR", "CLM", "MXL", "MXB", "PEL"))
colors = c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00")
shapes = c(16, 17, 15, 18, 25, 7, 8)
sizes = c(1.5, 1.5, 2.5, 2.5, 2.5, 2.5, 2.5)

pltD = ggplot(res, aes(x = sample_size, y = mean_total_mb, color = pop, shape = pop, fill = pop, size = pop)) +
  geom_point() +
  geom_line(linewidth = 0.2) +
  geom_ribbon(aes(ymin = mean_total_mb - sd_total_mb, ymax = mean_total_mb + sd_total_mb),
              alpha = 0.1, color = NA, show.legend = FALSE) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = shapes) +
  scale_size_manual(values = sizes) +
  scale_x_continuous(breaks = c(1, 20, 40, 60, 80, 100, 120, 150, 200)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(y = "Total length introgressed (Mb)", x = "Sample size") +
  theme_cowplot() +
  theme(
    legend.title = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.text = element_text(size = 10),
    legend.key.size = unit(0.4, "cm")
  ) +
  guides(colour = guide_legend(ncol = 2))

plt = ((pltA | pltB) / (pltC | pltD)) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(size = 16, face = "bold", margin = margin(r = 4)),
    plot.tag.position = "topleft"
  )

ggsave(file.path(FIG_MAIN, "Fig1.png"), plt, width = 11, height = 9, dpi = 600)
