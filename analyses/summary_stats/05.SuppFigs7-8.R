### Written by Valeria Anorve-Garibay
# Supp. Fig. 7: total archaic sequence per individual in MXB, 1KGP and HGDP
# Supp. Fig. 8: American groups only

library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/summary_stats")
FIG_SUPP = file.path(THESIS, "figures/supp")

summaries = read.table(file.path(OUT, "per_individual_summary.txt"), header = TRUE, sep = "\t")

summaries$pop = factor(summaries$pop, levels = c(
  c("GBR", "FIN", "IBS", "CEU", "TSI", "French", "Sardinian", "Orcadian", "Russian",
    "BergamoItalian", "Tuscan", "Basque", "Adygei"),
  c("CHS", "CDX", "KHV", "CHB", "JPT", "Cambodian", "Japanese", "Han", "Yakut", "Tujia",
    "Yi", "Miao", "Oroqen", "Daur", "Mongolian", "Hezhen", "Xibo", "NorthernHan",
    "Dai", "Lahu", "She", "Naxi", "Tu"),
  c("Druze", "Bedouin", "Palestinian", "Mozabite"),
  c("PJL", "BEB", "STU", "ITU", "GIH", "Brahui", "Balochi", "Hazara", "Makrani",
    "Sindhi", "Pathan", "Kalash", "Burusho", "Uygur"),
  c("Pima", "Maya", "Colombian", "Karitiana", "Surui", "PEL", "MXB", "MXL", "CLM", "PUR"),
  c("Bougainville", "PapuanSepik", "PapuanHighlands")
))
summaries$region = factor(summaries$region,
  levels = c("EUROPE", "EAST_ASIA", "MIDDLE_EAST", "CENTRAL_SOUTH_ASIA", "AMERICA", "OCEANIA"))

color_mapping = c(
  "EUROPE" = "#1f77b4",
  "EAST_ASIA" = "#ff7f0e",
  "MIDDLE_EAST" = "#2ca02c",
  "CENTRAL_SOUTH_ASIA" = "#d62728",
  "AMERICA" = "#9467bd",
  "OCEANIA" = "#8c564b"
)

# boxplot of total length per group with % of genome on the second axis
plot_by_pop = function(da, fill_by_region = TRUE) {
  scale_factor = max(da$total_length / 1e6) / max(da$aut_pb * 100)
  plt = ggplot(da, aes(x = pop, y = total_length / 1e6)) +
    labs(x = "") +
    scale_y_continuous(
      name = "Total length introgressed (Mb)",
      sec.axis = sec_axis(~ . / scale_factor, name = "% of genome introgressed")
    ) +
    theme_cowplot() +
    theme(
      text = element_text(size = 12),
      axis.text = element_text(size = 10),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
      legend.position = "none"
    )
  if (fill_by_region) {
    plt = plt + geom_boxplot(aes(fill = region)) + scale_fill_manual(values = color_mapping)
  } else {
    plt = plt + geom_boxplot()
  }
  plt
}

# Supp. Fig. 7
ggsave(file.path(FIG_SUPP, "S7.png"), plot_by_pop(summaries), width = 10, height = 6, dpi = 600)

# Supp. Fig. 8
amr = droplevels(summaries[which(summaries$region == "AMERICA"), ])
ggsave(file.path(FIG_SUPP, "S8.png"), plot_by_pop(amr, fill_by_region = FALSE), width = 8, height = 4, dpi = 600)
