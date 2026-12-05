### Written by Valeria Anorve-Garibay
# Supp. Fig. 12: total archaic sequence per individual across geographic regions in Mexico

library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/recent_admixture")
FIG_SUPP = file.path(THESIS, "figures/supp")

meta = read.delim(file.path(OUT, "per_individual_geography.txt"), stringsAsFactors = FALSE)
meta$arch_region = factor(meta$arch_region, levels = c("North of Mexico", "North of Mesoamerica", "Western Mexico",
                                                       "Gulf of Mexico", "Central Mexico", "Oaxaca", "Mayan region"))

region_cols = c(
  "North of Mexico" = rgb(0, 158, 115, max = 255),
  "North of Mesoamerica" = rgb(230, 159, 0, max = 255),
  "Western Mexico" = rgb(0, 114, 178, max = 255),
  "Gulf of Mexico" = rgb(204, 121, 167, max = 255),
  "Central Mexico" = rgb(86, 180, 233, max = 255),
  "Oaxaca" = rgb(240, 228, 66, max = 255),
  "Mayan region" = rgb(213, 94, 0, max = 255)
)

scale_factor = max(meta$total_length / 1e6) / max(meta$pct)

plt = ggplot(meta, aes(x = arch_region, y = total_length / 1e6, fill = arch_region)) +
  geom_violin(color = "black", linewidth = 0.5) +
  labs(x = "") +
  scale_y_continuous(
    name = "Total length introgressed (Mb)",
    sec.axis = sec_axis(~ . / scale_factor, name = "% of genome introgressed")
  ) +
  scale_fill_manual(values = region_cols) +
  coord_cartesian(ylim = c(NA, 120)) +
  theme_cowplot() +
  theme(
    text = element_text(size = 14),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.position = "none"
  )

ggsave(file.path(FIG_SUPP, "S12.pdf"), plt, width = 8, height = 6, device = cairo_pdf)
