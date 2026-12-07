### Written by Valeria Anorve-Garibay
# Supp. Fig. 6: density of affinity to Vindija and Chagyrskaya Neanderthals vs the Altai Denisovan

library(data.table)
library(MASS)
library(ggplot2)
library(cowplot)
library(metR)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/archaic_affinity")
FIG_SUPP = file.path(THESIS, "figures/supp")

sim_wide = fread(file.path(OUT, "affinity_representative_tracts.txt"))

arch_labels = c(AltaiNeandertal = "Altai Neanderthal",
                Vindija33.19 = "Vindija Neanderthal",
                Denisova = "Altai Denisovan",
                `Chagyrskaya-Phalanx` = "Chagyrskaya Neanderthal")

# 2D kernel density of affinity to two archaic genomes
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

plt = (plot_arch_contour_gg(sim_wide, "Vindija33.19", "Denisova") |
       plot_arch_contour_gg(sim_wide, "Chagyrskaya-Phalanx", "Denisova")) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(file.path(FIG_SUPP, "S6.png"), plt, width = 10, height = 4, units = "in", dpi = 600)
