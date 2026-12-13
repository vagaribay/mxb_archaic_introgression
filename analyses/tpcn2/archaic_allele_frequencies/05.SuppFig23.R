### Written by Valeria Anorve-Garibay
# Supplementary Figure 23: archaic allele frequency at the 16 Neanderthal-specific TPCN2 SNPs in ancient and present-day groups (SI 10.2, SI 10.3)
# One point per SNP, ancient and present-day groups in different colors
# From supp_tables/SuppTable6.R

library(data.table)
library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
TABLES = file.path(THESIS, "tables")
FIG_SUPP = file.path(THESIS, "figures/supp")

ANCIENT = c("Asia", "AMR North", "AMR Central", "AMR South") # ancient, the caption says so
PRESENT = c("Pima + Maya", "Karitiana + Surui", "MXB", "MXL", "PEL", "CLM", "PUR", "AFR", "EAS", "EUR")

supp6 = fread(file.path(TABLES, "Supplementary_Table_6.csv"))
setnames(supp6, c("Ancient Asia", "Ancient AMR North (95% CI)", "Ancient AMR Central (95% CI)", "Ancient AMR South (95% CI)",
                  "Indigenous AMR North (Pima+Maya)", "Indigenous AMR South (Karitiana+Surui)"),
         c(ANCIENT, PRESENT[1:2]))

da = melt(supp6, id.vars = "POS (GRCh38)", measure.vars = c(ANCIENT, PRESENT), variable.name = "group", value.name = "freq")
# the ancient columns carry the 95% CI next to the frequency
da[, freq := as.numeric(sub(" .*", "", freq))]
da[, group := factor(group, levels = c(ANCIENT, PRESENT))]
da[, age := factor(fifelse(group %in% ANCIENT, "Ancient", "Present-day"), levels = c("Ancient", "Present-day"))]

p = ggplot(da, aes(group, freq, color = age)) +
  geom_jitter(width = 0.15, height = 0, size = 2, alpha = 0.5) +
  scale_color_manual(values = c(Ancient = "#E69F00", `Present-day` = "#0072B2")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = NULL, y = "Archaic allele frequency", color = NULL) +
  theme_cowplot() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")

ggsave(file.path(FIG_SUPP, "S23.png"), p, width = 8, height = 4.5, dpi = 300)
