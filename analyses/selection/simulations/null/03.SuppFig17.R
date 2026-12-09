### Written by Valeria Anorve-Garibay
# Supp. Fig. 17: density of U20 (a) and archaic-tract frequency (b) across simulated windows under neutrality
# Dashed red lines are the empirical thresholds

library(data.table)
library(ggplot2)
library(cowplot)
library(ggpubr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
NULL_WINDOWS = file.path(BASE, "output/selection/simulations/pooled_null_U20_tractfreq.csv")
FIG_SUPP = file.path(THESIS, "figures/supp")

U20_THRESHOLD = 6
FREQ_THRESHOLD = 0.2

null = fread(NULL_WINDOWS)

# densities closed at zero on both ends so the curve starts and ends on the x-axis
d_u = density(null$U20, from = 0, adjust = 1)
d_f = density(null$freq, from = 0, to = 1, adjust = 0.3)
da_u = data.frame(x = c(0, d_u$x, max(d_u$x)), y = c(0, d_u$y, 0))
da_f = data.frame(x = c(0, d_f$x, max(d_f$x)), y = c(0, d_f$y, 0))

plt1 = ggplot(da_u, aes(x, y)) +
  geom_line(linewidth = 0.3, color = "black") +
  geom_vline(xintercept = U20_THRESHOLD, color = "red", linetype = "dashed") +
  labs(y = "Density", x = "Value", title = expression(U["AFR,MX,NEA"] * "(1%,20%,100%)")) +
  theme_cowplot()

plt2 = ggplot(da_f, aes(x, y)) +
  geom_line(linewidth = 0.3, color = "black") +
  geom_vline(xintercept = FREQ_THRESHOLD, color = "red", linetype = "dashed") +
  scale_x_continuous(breaks = seq(0, 1, 0.2)) +
  labs(y = "Density", x = "Value", title = "Archaic-Tract Frequency") +
  theme_cowplot() +
  theme(plot.title = element_text(face = "plain"))

plt = ggarrange(plt1, plt2, labels = c("a", "b"))
ggsave(file.path(FIG_SUPP, "S17.png"), plt, width = 8, height = 4, units = "in", dpi = 600)
