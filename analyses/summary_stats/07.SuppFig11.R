### Written by Valeria Anorve-Garibay
# Supp. Fig. 11: total archaic sequence recovered as a function of sample size, including HGDP American groups

library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/summary_stats")
FIG_SUPP = file.path(THESIS, "figures/supp")

res = read.table(file.path(OUT, "coverage_by_sample_size_HGDP.txt"), header = TRUE, sep = "\t")
res$pop = factor(res$pop, levels = c("EUROPE", "EAST_ASIA", "PUR", "CLM", "MXL", "MXB", "PEL",
                                     "Pima", "Maya", "Colombian", "Karitiana", "Surui"))

colors = c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
           "#D55E00", "#CC79A7", "#332288", "#882255", "#999933", "#AA4499")
shapes = c(16, 17, 15, 18, 25, 7, 8, 3, 4, 10, 11, 12)
sizes = c(1.5, 1.5, rep(2.5, 10))

plt = ggplot(res, aes(x = sample_size, y = mean_total_mb, color = pop, shape = pop, fill = pop, size = pop)) +
  geom_point() +
  geom_line(linewidth = 0.2) +
  geom_ribbon(aes(ymin = mean_total_mb - sd_total_mb, ymax = mean_total_mb + sd_total_mb),
              alpha = 0.1, color = NA, show.legend = FALSE) +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  scale_shape_manual(values = shapes) +
  scale_size_manual(values = sizes) +
  scale_x_continuous(breaks = c(1, 5, 10, 20)) +
  coord_cartesian(xlim = c(1, 20)) +
  labs(y = "Total length introgressed (Mb)", x = "Sample size") +
  theme_cowplot() +
  theme(
    legend.title = element_blank(),
    text = element_text(size = 12),
    axis.text = element_text(size = 10)
  )

ggsave(file.path(FIG_SUPP, "S11.png"), plt, width = 6, height = 4, dpi = 600)
