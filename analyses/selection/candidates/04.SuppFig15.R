### Written by Valeria Anorve-Garibay
# Supp. Fig. 15: archaic-tract frequency vs U20 of all non-overlapping 40 kb windows
# Dashed red lines are the thresholds used to identify candidates for adaptive introgression

library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/selection")
FIG_SUPP = file.path(THESIS, "figures/supp")

FREQ_THRESHOLD = 0.2

regions = read.delim(file.path(OUT, "U20_tract_freq_40kb_windows.txt"))
U20_THRESHOLD = quantile(regions$U, probs = 0.99, na.rm = TRUE)
U20_THRESHOLD # 6

plt = ggplot(regions, aes(x = freq, y = U)) +
  geom_point(size = 0.6, alpha = 0.2, color = "gray30") +
  geom_vline(xintercept = FREQ_THRESHOLD, color = "red", linetype = "dashed") +
  geom_hline(yintercept = U20_THRESHOLD, color = "red", linetype = "dashed") +
  labs(x = "Archaic-tract frequency", y = "U20") +
  theme_cowplot()

ggsave(file.path(FIG_SUPP, "S15.png"), plt, width = 6, height = 5, dpi = 600)
