### Written by Valeria Anorve-Garibay

# Supplementary Figure 2
# a. % of high-confidence WGS archaic segments recovered in the unfiltered imputed genomes (03.FragmentRecovery.R)
# b. total length introgressed and % of the genome introgressed in WGS and imputed genomes, before and after filtering
# filtered: WGS >= 40 kb and >= 10 archaic variants; imputed >= 40 kb and similarity > 0.95 (individual level)
# also prints the mean number of segments per individual in WGS and imputed genomes (1,992 vs 2,186)

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(ggpubr)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"
out_file = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1/figures/supp/S2.png"

# hg38 callable genome (bp); segments are per haplotype, so the diploid genome is 2 x 2,550,757,832
callable_genome = 2550757832

# imputed and WGS archaic segments
mxb_imputed = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_imputed = mxb_imputed[which(mxb_imputed$state == "Archaic"),]
mxb_wgs = read.table(file.path(hmmix_dir, "hg38_MXB-WGS_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_wgs = mxb_wgs[which(mxb_wgs$state == "Archaic"),]
# high-confidence WGS set: segments >= 40 kb long and with >= 10 archaic variants
mxb_wgs_hc = mxb_wgs[which(mxb_wgs$length >= 40000 & mxb_wgs$admixpopvariants >= 10),]

# a. % of WGS HC segments recovered by imputation
frag_recovery = read.table(file.path(hmmix_dir, "WGS-Imputed-Comparison/FinalVSFiles/frag_recovery_da_wgs_hc_imputed_raw.txt"), sep = "\t", header = TRUE)
summary_long = frag_recovery %>%
  group_by(ind) %>%
  mutate(unique_wgs = prop_recovered == 0) %>%
  summarise(
    frac_recovered = mean(overlap),
    frac_unique_wgs = mean(unique_wgs),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = starts_with("frac_"),
    names_to = "category",
    values_to = "fraction"
  )
summary_long$category = factor(summary_long$category, levels = c("frac_unique_wgs", "frac_recovered"))
recovered = summary_long[which(summary_long$category == "frac_recovered"),]

plt1 = ggplot() +
  geom_col(data = recovered, aes(x = ind, y = fraction*100), width = 0.8, show.legend = FALSE, fill = "gray70") +
  geom_hline(yintercept = round(mean(recovered$fraction), 3)*100, color = "red", linetype = "dashed") +
  theme_cowplot() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    text = element_text(size = 12, color = "black"),
    legend.position = "right"
  ) +
  labs(x = "", y = "% of WGS introgressed segments recovered", fill = "")

# b. % of the genome introgressed in WGS and imputed genomes
summarise_segments = function(da, version, geno_type) {
  da %>%
    group_by(name) %>%
    summarise(
      n_fragments = n(),
      len = sum(length),
      aut_pbp = len / (2 * callable_genome),
      .groups = "drop"
    ) %>%
    mutate(version = version, geno_type = geno_type)
}

raw_wgs = summarise_segments(mxb_wgs, "raw", "WGS")
filtered_wgs = summarise_segments(mxb_wgs_hc, "filtered", "WGS")
raw_imputed = summarise_segments(mxb_imputed, "raw", "Imputed")
raw_imputed = raw_imputed[raw_imputed$name %in% raw_wgs$name,]

# filtered imputed segments: >= 40 kb and similarity > 0.95, individual level (08.FilterImputedSegments.R)
filtered_imputed = read.table(file.path(hmmix_dir, "MXB_all_kept_fragments_xind_len_sim_filtered.txt"), header = TRUE, sep = "\t")
filtered_imputed$name = filtered_imputed$ind
filtered_imputed.plt = summarise_segments(filtered_imputed, "filtered", "Imputed")
filtered_imputed.plt = filtered_imputed.plt[filtered_imputed.plt$name %in% raw_wgs$name,]

da.plt = bind_rows(raw_wgs, filtered_wgs, raw_imputed, filtered_imputed.plt)
da.plt$geno_type = factor(da.plt$geno_type, levels = c("WGS", "Imputed"))
da.plt$version = factor(da.plt$version, levels = c("raw", "filtered"))

# mean number of segments per individual (1,992 WGS vs 2,186 imputed)
mean(da.plt$n_fragments[which(da.plt$version == "raw" & da.plt$geno_type == "WGS")])
mean(da.plt$n_fragments[which(da.plt$version == "raw" & da.plt$geno_type == "Imputed")])

scale_factor = max(da.plt$len / 1e6) / max(da.plt$aut_pbp * 100)

plt2 = ggplot(da.plt, aes(x = name, y = len / 1e6, group = geno_type, fill = geno_type, alpha = version, color = version)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, show.legend = FALSE) +
  theme_cowplot() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 90, size = 10, hjust = 1, vjust = 0.5, color = "black"),
    text = element_text(size = 12),
    axis.text = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(color = "black", size = 12)
  ) +
  labs(x = "", y = "Total length introgressed (Mb)") +
  scale_y_continuous(
    name = "Total length introgressed (Mb)",
    sec.axis = sec_axis(~ . / scale_factor, name = "% of genome introgressed")
  ) +
  scale_fill_manual(values = c("WGS" = "#332288", "Imputed" = "#AA4499")) +
  scale_alpha_manual(values = c("raw" = 0.5, "filtered" = 1), guide = "none") +
  scale_color_manual(values = c("raw" = "transparent", "filtered" = "black"))

plt = ggarrange(plt1, plt2, ncol = 1, align = "v", heights = c(0.8, 1), labels = c("a", "b"))
ggsave(
  out_file,
  plt,
  width = 10,
  height = 10,
  units = "in",
  dpi = 600
)
