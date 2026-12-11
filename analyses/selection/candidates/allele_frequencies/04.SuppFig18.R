### Written by Valeria Anorve-Garibay
# Supp. Fig. 18: archaic allele frequencies in MXB-WGS, MXB, MXL, EAS and EUR
# at the 10 candidate regions with the highest proportion of introgressed haplotypes inferred by JA-Net
# black crosses are the median per group

library(data.table)
library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
SEL = file.path(BASE, "output/selection")
DIR = file.path(SEL, "allele_frequencies")
FIG_SUPP = file.path(THESIS, "figures/supp")

N_TOP = 10
GROUPS = c("MXB_WGS", "MXB", "MXL", "EAS", "EUR")

regions = unique(fread(file.path(SEL, "AI_merged_candidate_regions_JA-Net.txt"))[, .(genomic_region, genes, average_prop)])
top = regions[order(-average_prop)][1:N_TOP]

freq_da = fread(file.path(DIR, "archaic_allele_freq_by_group.txt"))
freq_top = freq_da[genomic_region %in% top$genomic_region]

# shorter label for the region with many overlapping genes
freq_top[grepl("ALOX12", genes), genes := "ALOX12;SLC16A11"]
top[grepl("ALOX12", genes), genes := "ALOX12;SLC16A11"]
freq_top[, genes := factor(genes, levels = top$genes)]
freq_top[, group := factor(group, levels = GROUPS)]

group_colors = c(EUR = "#0072B2", EAS = "#E69F00", MXL = "#009E73", MXB = "#D55E00", MXB_WGS = "#CC79A7")

plt = ggplot(freq_top, aes(group, archaic_freq, colour = group)) +
  geom_jitter(alpha = 0.2, width = 0.25, size = 1.5) +
  stat_summary(fun = median, geom = "point", shape = 4, size = 1, stroke = 1.2, colour = "black", show.legend = FALSE) +
  scale_colour_manual(values = group_colors) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 3))) +
  facet_wrap(~ genes, ncol = 5) +
  labs(y = "Archaic allele frequency", x = NULL, colour = NULL) +
  theme_cowplot() +
  theme(
    strip.text = element_text(face = "bold.italic", size = 6),
    legend.position = "bottom",
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )

ggsave(file.path(FIG_SUPP, "S18.png"), plt, width = 12, height = 8, units = "in", dpi = 600)
