### Written by Valeria Anorve-Garibay
# Supp. Fig. 9: private and shared archaic sequence across global regions
# Supp. Fig. 10: private and shared archaic sequence across American groups, a all individuals, b downsampled

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(ggpubr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/summary_stats")
FIG_SUPP = file.path(THESIS, "figures/supp")

pop_order = c("PUR", "CLM", "MXL", "MXB", "PEL", "Pima", "Maya", "Colombian", "Karitiana", "Surui")

# stacked bars of shared and private Mb per group
to_long = function(da) {
  da %>%
    dplyr::select(group, private_bp, shared_bp, pct_private) %>%
    pivot_longer(c(private_bp, shared_bp), names_to = "type", values_to = "bp") %>%
    mutate(type = factor(sub("_bp$", "", type), levels = c("shared", "private")))
}

plot_private_shared = function(da_long) {
  ggplot(da_long, aes(x = group, y = bp / 1e6, fill = type)) +
    geom_col(width = 0.8) +
    geom_text(data = subset(da_long, type == "private"), aes(x = group, y = bp / 1e6, label = label),
              vjust = -0.5, size = 3, color = "black", inherit.aes = FALSE) +
    scale_fill_manual(values = c(shared = "grey80", private = "#56B4E9"), labels = c("Shared", "Private")) +
    labs(x = NULL, y = "Archaic Sequence (Mb)", fill = NULL) +
    theme_cowplot()
}

# Supp. Fig. 9
regions = read.table(file.path(OUT, "private_shared_regions.txt"), header = TRUE, sep = "\t")
regions$group = factor(regions$group, levels = regions$group[order(-regions$total_bp)])
regions_long = to_long(regions)
regions_long$label = sprintf("%.2f%%", regions_long$pct_private)
plt = plot_private_shared(regions_long) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "top")
ggsave(file.path(FIG_SUPP, "S9.png"), plt, width = 7, height = 5.5, units = "in", dpi = 600)

# Supp. Fig. 10a
amr = read.table(file.path(OUT, "private_shared_america.txt"), header = TRUE, sep = "\t")
amr$group = factor(amr$group, levels = pop_order)
amr_long = to_long(amr)
amr_long$label = sprintf("%.2f%%", amr_long$pct_private)
p_full = plot_private_shared(amr_long) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")

# Supp. Fig. 10b
amr_ds = read.table(file.path(OUT, "private_shared_america_downsampled.txt"), header = TRUE, sep = "\t")
amr_ds$group = factor(amr_ds$group, levels = pop_order)
amr_ds_long = to_long(amr_ds) %>%
  left_join(amr_ds[, c("group", "sd_pct")], by = "group")
amr_ds_long$label = sprintf("%.2f%% ± %.2f", amr_ds_long$pct_private, amr_ds_long$sd_pct)
p_downsampled = plot_private_shared(amr_ds_long) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = sprintf("n = %d", amr_ds$n[1])) +
  theme(text = element_text(size = 14), legend.position = "none")

plt = ggarrange(p_full, p_downsampled, ncol = 1, labels = c("a", "b"), font.label = list(size = 14),
                align = "v", heights = c(0.8, 1))
ggsave(file.path(FIG_SUPP, "S10.png"), plt, width = 10, height = 8, units = "in", dpi = 600)
