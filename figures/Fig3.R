### Written by Valeria Anorve-Garibay
# Figure 3
# a: U20 vs archaic-tract frequency of candidate windows for adaptive introgression (analyses/selection/candidates/02.CandidateWindows.R, 03.AnnotateCandidates.R)
# b: continental ancestry of introgressed and non-introgressed haplotypes at candidate regions (analyses/selection/candidates/07.AncestryBackgrounds.R)

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)
library(ggrepel)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/selection")
FIG_MAIN = file.path(THESIS, "figures/main")

# genes discussed in the main text or previously reported as candidates
curated_genes = c("SLC16A11", "LARS1", "FAP", "IFIH1", "FARP2", "MUC19", "LRRK2", "NMUR2", "EYS", "NT5DC3",
                  "GPD1L", "HDLBP", "VPS13D", "PBX1", "PASK;ANO7", "HSD17B3", "PASK", "SEPT2", "STK25", "SH3RF2",
                  "IRF6", "WARS2", "ONECUT2", "ALOX12/MIR195", "ATF3", "CRYL1", "GCG", "PPARGC1B", "SCARB1", "SPTLC2",
                  "TPCN2")

candidates = read.delim(file.path(OUT, "AI_candidate_windows_annotated.txt"))
candidates$label = factor(candidates$label, levels = c("Denisovan-specific", "Neanderthal-specific", "Shared"))

# one label per gene: curated genes if the window has any, otherwise all genes of highlighted windows
# each gene is labeled once, at its window with the highest U20
da_label = candidates %>%
  filter(!is.na(gene_name) & gene_name != "") %>%
  separate_rows(gene_name, sep = ";") %>%
  mutate(is_curated = gene_name %in% curated_genes) %>%
  group_by(window_id) %>%
  filter(if (any(is_curated)) is_curated else highlight) %>%
  ungroup() %>%
  group_by(gene_name) %>%
  slice_max(U, n = 1, with_ties = FALSE) %>%
  ungroup()

# a
pltA = ggplot(candidates, aes(x = freq, y = U, color = label, shape = label)) +
  geom_point(size = 2.5, alpha = 0.3) +
  geom_text_repel(data = data.frame(da_label), aes(label = gene_name, x = freq, y = U),
                  size = 4, max.overlaps = 20, box.padding = 0.2, point.padding = 0.2,
                  segment.color = "transparent", fontface = "bold.italic", min.segment.length = 0,
                  inherit.aes = FALSE) +
  scale_color_manual(values = c("#D55E00", "#AA4499", "#6a3d9a")) +
  scale_shape_manual(values = c(18, 17, 15)) +
  scale_x_continuous(breaks = seq(0.2, 0.6, 0.05)) +
  scale_y_sqrt(name = "U20 (square-root scale)", breaks = c(5, 10, 20, 40, 60, 80, 100, 120)) +
  labs(x = "Archaic-tract frequency") +
  guides(color = guide_legend(override.aes = list(size = 4))) +
  theme_cowplot() +
  theme(legend.title = element_blank(), text = element_text(size = 14), legend.position = "top")

# b
ancestry_summary = read.delim(file.path(OUT, "AI_merged_candidate_regions_JA-Net.txt"))
hm = ancestry_summary %>%
  pivot_longer(cols = c(prop_AFR, prop_EUR, prop_AMR), names_to = "ancestry", names_prefix = "prop_", values_to = "prop") %>%
  mutate(
    type = ifelse(status == "introgressed", "Introgressed haplotypes", "Non-introgressed haplotypes"),
    ancestry = factor(ancestry, levels = c("AFR", "EUR", "AMR"))
  )
# display label for the region with many overlapping genes
hm$genes[grepl("ALOX12", hm$genes)] = "ALOX12;BACC1;BCL6B;SLC16A11;SLC16A13"
# regions ordered by average proportion of introgressed haplotypes
hm$genes = factor(hm$genes, levels = unique(hm$genes[order(hm$average_prop, decreasing = TRUE)]))

pltB = ggplot(hm, aes(x = genes, y = ancestry, fill = prop)) +
  geom_tile() +
  scale_fill_viridis_c(limits = c(0, 1), breaks = seq(0, 1, 0.5), option = "turbo", name = "Average proportion") +
  facet_wrap(. ~ type, ncol = 1) +
  labs(x = "", y = "Ancestry Background") +
  theme_cowplot() +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = 9.5, angle = 90, hjust = 1, vjust = 0.5, margin = margin(t = 0)),
    text = element_text(size = 14)
  )

plt = (pltA / pltB) +
  plot_layout(heights = c(0.8, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(size = 18, face = "bold", margin = margin(r = 4)),
    plot.tag.position = "topleft"
  )

ggsave(file.path(FIG_MAIN, "Fig3.png"), plt, width = 14, height = 12, dpi = 300)
