### Written by Valeria Anorve-Garibay

# Supplementary Figures 3, 4 and 5 and Extended Data Figure 1b,c
# input: ImputedFragments_Raw_data_with_sim_and_dist.txt (07.SimilarityDistance.R)
# and MXB_all_kept_fragments_xind_len_sim_filtered.txt (08.FilterImputedSegments.R)
# Supplementary Fig. 3: length of Archaic Shared and Archaic New segments, before and after filtering
# Supplementary Fig. 4: similarity vs length, Archaic Shared and Archaic New
# Supplementary Fig. 5: proportion of archaic segments per hexagonal bin of similarity and distance, before and after filtering
# Extended Data Fig. 1b: similarity per class, before and after filtering
# Extended Data Fig. 1c: similarity vs distance for Non-archaic and Archaic segments, before and after filtering
# also prints the % of archaic segments in the high-similarity, low-distance region after filtering (66.5%)
# and the % of Archaic New segments before and after filtering (22% -> 1.73%)

library(ggplot2)
library(cowplot)
library(dplyr)
library(hexbin)
library(ggpubr)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"
fig_dir = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1/figures"

# high-similarity, low-distance region
sim_thresh = 0.95
dist_thresh = 0.2

# before filtering: Archaic Shared, Archaic New and Non-archaic segments with similarity and distance
dat = read.table(file.path(hmmix_dir, "WGS-Imputed-Comparison/ImputedFragments_Raw_data_with_sim_and_dist.txt"), sep = "\t", header = TRUE)
dat$label = factor(dat$label, levels = c("Human", "Shared", "New"))
dat$new_label = factor(dat$new_label, levels = c("Non-Archaic", "Archaic (Before Filtering)"))

# after filtering: kept segments of the 50 individuals with WGS
filtered = read.table(file.path(hmmix_dir, "MXB_all_kept_fragments_xind_len_sim_filtered.txt"), sep = "\t", header = TRUE)
inds = unique(dat$ind[!is.na(dat$ind)])
filtered.subset = filtered[filtered$ind %in% inds,]
filtered = NULL
# similarity computed on the imputed genotypes is renamed *_imputed; the WGS similarity and distance come from dat
colnames(filtered.subset) = ifelse(
  grepl("similarity", colnames(filtered.subset)),
  paste0(colnames(filtered.subset), "_imputed"),
  colnames(filtered.subset)
)
filtered.subset.new = filtered.subset[, c("SEGMENT_ID", "ind",
                                          "similarity_AltaiNeandertal_imputed",
                                          "similarity_Vindija33.19_imputed",
                                          "similarity_Denisova_imputed",
                                          "nearest_similarity_imputed")] %>%
  left_join(dat, by = c("SEGMENT_ID", "ind"))
filtered.subset.new$new_label = "Archaic (After Filtering)"

# % of segments in the high-similarity, low-distance region, per class
quadrant_summary = function(da) {
  da %>%
    filter(!is.na(nearest_similarity), !is.na(closest_distance_wgs)) %>%
    mutate(in_quadrant = nearest_similarity >= sim_thresh & closest_distance_wgs <= dist_thresh) %>%
    group_by(new_label) %>%
    summarise(
      n_in = sum(in_quadrant),
      n_total = n(),
      prop_in = n_in / n_total,
      .groups = "drop"
    ) %>%
    mutate(label_text = paste0(round(prop_in * 100, 1), "%"))
}
quad_lab = quadrant_summary(dat)
quad_lab_filtered = quadrant_summary(filtered.subset.new)
quad_lab
quad_lab_filtered

# Supplementary Fig. 4: similarity vs length, Archaic Shared and Archaic New
df.plt = dat %>%
  filter(label %in% c("Shared", "New"), !is.na(nearest_similarity), !is.na(len), len > 0) %>%
  mutate(label = factor(label, levels = c("Shared", "New")))
mean_sim = df.plt %>%
  group_by(label) %>%
  summarise(mean_sim = mean(nearest_similarity, na.rm = TRUE), .groups = "drop") %>%
  mutate(label_text = paste0("mean = ", round(mean_sim, 3)))

s4 = ggplot(df.plt, aes(x = nearest_similarity, y = len)) +
  geom_hex(bins = 80, alpha = 0.8) +
  geom_text(data = mean_sim,
            aes(x = 0.3, y = 1e+06, label = label_text),
            hjust = 1, size = 4, fontface = "bold", show.legend = FALSE) +
  geom_hline(yintercept = 40000, color = "black", linetype = "dashed") +
  scale_y_log10() +
  scale_fill_viridis_c(
    option = "turbo",
    trans = "log",
    breaks = c(1, 10, 100, 1000),
    labels = c("1", "10", "100", "1000")
  ) +
  facet_wrap(.~label, scales = "free_x") +
  labs(y = "Length (bp, log-scaled)", x = "Highest similarity of WGS to archaic reference genome") +
  theme_cowplot() +
  theme(
    text = element_text(size = 15),
    legend.position = "top")
ggsave(file.path(fig_dir, "supp/S4.png"), s4, width = 10, height = 6, units = "in", dpi = 600)

# Extended Data Fig. 1c: similarity vs distance hexbins with the % of segments in the high-similarity, low-distance region
hex_panel = function(da, lab) {
  ggplot(da, aes(x = nearest_similarity, y = log1p(closest_distance_wgs))) +
    geom_hex(bins = 1000, alpha = 0.6) +
    scale_fill_viridis_c(
      option = "turbo",
      trans = "log",
      breaks = c(1, 10, 100, 1000, 10000),
      labels = c("1", "10", "100", "1000", "10000")
    ) +
    theme_cowplot() +
    theme(
      text = element_text(size = 14),
      legend.position = "top",
      plot.margin = margin(t = 20, r = 10, b = 10, l = 10)) +
    labs(x = "", y = "", fill = "Counts (log-scaled)", caption = "") +
    coord_cartesian(xlim = c(0.90, 1), ylim = c(0, 1)) +
    geom_vline(xintercept = sim_thresh, linetype = "dashed", color = "black", linewidth = 0.5) +
    geom_hline(yintercept = log1p(dist_thresh), linetype = "dashed", color = "black", linewidth = 0.5) +
    geom_label(
      data = lab,
      aes(label = label_text),
      x = 0.952, y = 0.178,
      inherit.aes = FALSE,
      hjust = 0, vjust = 1, size = 5,
      fill = "white", alpha = 0.7, label.size = 0,
      fontface = "bold"
    ) +
    facet_grid(.~new_label)
}
p1 = hex_panel(dat[which(dat$new_label == "Non-Archaic"),], quad_lab[which(quad_lab$new_label == "Non-Archaic"),])
p2 = hex_panel(dat[which(dat$new_label != "Non-Archaic"),], quad_lab[which(quad_lab$new_label != "Non-Archaic"),])
p3 = hex_panel(filtered.subset.new, quad_lab_filtered)

p = ggarrange(p1, p2, p3, ncol = 3, common.legend = TRUE, legend = "right")
pEXT = annotate_figure(
  p,
  bottom = text_grob("Highest similarity of WGS to archaic reference genome", size = 14, vjust = -2),
  left = text_grob("Lowest distance of WGS to archaic reference genome (log-scaled)", rot = 90, size = 14, vjust = 1.5)
) + theme(plot.margin = margin(t = 20, r = 10, b = 10, l = 10))

# Supplementary Fig. 5: proportion of archaic segments per hexagonal bin
# bin segments into hex cells and, per cell, compute the fraction that are archaic (bins with n >= min_n)
make_hex_da = function(da, xbins = 50, min_n = 10) {
  dat = da %>%
    mutate(
      x = nearest_similarity,
      y = log1p(closest_distance_wgs),
      archaic = new_label != "Non-Archaic"
    ) %>%
    filter(is.finite(x), is.finite(y), !is.na(x), !is.na(y), !is.na(archaic), x >= 0.9, y <= 1.0)

  hb = hexbin(dat$x, dat$y, xbins = xbins, IDs = TRUE)

  hex_da = data.frame(
    hcell = hb@cID,
    archaic = dat$archaic
  ) %>%
    group_by(hcell) %>%
    summarise(
      n = n(),
      n_arch = sum(archaic),
      prop_archaic = n_arch/n,
      .groups = "drop"
    ) %>%
    filter(n >= min_n)

  data.frame(hcell = hb@cell, x = hb@xcm, y = hb@ycm) %>%
    inner_join(hex_da, by = "hcell")
}

hex_prop_panel = function(da, title) {
  ggplot(da, aes(x, y, color = prop_archaic, alpha = log10(n))) +
    geom_point(size = 1.5) +
    scale_color_viridis_c(option = "turbo", breaks = c(0, 0.5, 1), limits = c(0, 1)) +
    geom_hline(yintercept = dist_thresh, linetype = "dashed") +
    geom_vline(xintercept = sim_thresh, linetype = "dashed") +
    scale_alpha_continuous(
      range = c(0.2, 1),
      name = "n",
      breaks = log10(c(100, 1000, 10000)),
      labels = c("100", "1000", "10000")
    ) +
    theme_cowplot() +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    scale_x_continuous(breaks = seq(0.9, 1, 0.02)) +
    labs(x = "", y = "", title = title, color = "archaic prop") +
    theme(
      text = element_text(size = 14),
      legend.position = "right",
      axis.title.y = element_text(margin = margin(r = 10)))
}

plot_da_unfiltered = make_hex_da(dat, xbins = 50, min_n = 20)
dat_f = bind_rows(dat[which(dat$new_label == "Non-Archaic"),], filtered.subset.new)
plot_da_filtered = make_hex_da(dat_f, xbins = 50, min_n = 20)

p_hex = ggarrange(hex_prop_panel(plot_da_unfiltered, "Before filtering"),
                  hex_prop_panel(plot_da_filtered, "After filtering"),
                  ncol = 2, common.legend = TRUE, legend = "right", labels = c("a", "b"), font.label = list(size = 14))
s5 = annotate_figure(
  p_hex,
  bottom = text_grob("Highest similarity of WGS to archaic reference genome", size = 14, vjust = -2),
  left = text_grob("Lowest distance of WGS to archaic reference genome (log-scaled)", rot = 90, size = 14, vjust = 1.5)
)
ggsave(file.path(fig_dir, "supp/S5.png"), s5, width = 10, height = 6.5, units = "in", dpi = 600)

# Extended Data Fig. 1b: highest similarity per class, before and after filtering
dat$tag = "Before filtering"
filtered.subset.new$tag = "After filtering"
da.plt = bind_rows(dat, filtered.subset.new)
da.plt$label = factor(da.plt$label, levels = c("Human", "Shared", "New"), labels = c("Non-Archaic", "Archaic Shared", "Archaic New"))
da.plt$tag = factor(da.plt$tag, levels = c("Before filtering", "After filtering"))
da.plt.means = da.plt %>%
  group_by(label, tag) %>%
  summarise(n = n(),
            mean_sim = mean(nearest_similarity, na.rm = TRUE),
            .groups = "drop")

psim = ggplot(da.plt, aes(x = label, y = nearest_similarity, alpha = tag, fill = label)) +
  geom_boxplot(outlier.size = 0.2) +
  scale_fill_manual(values = c("gray70", "#0072B2", "#E69F00")) +
  scale_alpha_discrete(range = c(0.5, 1.0)) +
  theme_cowplot() +
  theme(text = element_text(size = 14),
        plot.margin = margin(t = 20, r = 20, b = 20, l = 30)) +
  labs(y = "Highest Similarity of WGS to Archaic Reference Genome", x = "", fill = "", alpha = "") +
  geom_text(data = da.plt.means,
            aes(x = label, y = 1.02, label = round(mean_sim, 3), group = tag),
            position = position_dodge(width = 0.75),
            size = 3.5, inherit.aes = FALSE, color = "black") +
  guides(fill = "none",
         alpha = guide_legend(override.aes = list(fill = "gray40")))

# Extended Data Fig. 1 (panel a is the framework schematic, added outside R)
empty = ggplot() + theme_void()
ptop = ggarrange(empty, psim, ncol = 2, labels = c("a", "b"), font.label = list(size = 14))
ed1 = ggarrange(ptop, empty, pEXT, ncol = 1, heights = c(0.5, 0.001, 0.6), labels = c("", "c"), font.label = list(size = 14))
ggsave(file.path(fig_dir, "templates/e1-tmp.svg"), ed1, width = 14, height = 12)

# Supplementary Fig. 3: length of Archaic Shared and Archaic New segments, before and after filtering
da.plt$length = da.plt$end - da.plt$start
mean_da = da.plt %>%
  filter(new_label != "Non-Archaic") %>%
  group_by(tag, label) %>%
  summarise(
    n = n(),
    mean_len = mean(length),
    .groups = "drop"
  ) %>%
  group_by(tag) %>%
  mutate(
    pct = 100 * n / sum(n),
    mean_label = paste0("mean = ", round(mean_len / 1000, 1), " kb", "\nn = ", n, " (", round(pct, 1), "%)")
  ) %>%
  ungroup()
# % of Archaic New segments before and after filtering (22% -> 1.73%)
mean_da

s3 = ggplot(da.plt[da.plt$new_label != "Non-Archaic", ], aes(x = length, color = label)) +
  geom_histogram(fill = "white", boundary = log10(40000), closed = "left") +
  geom_vline(data = mean_da,
             aes(xintercept = mean_len, color = label),
             linetype = "dashed", linewidth = 0.7,
             inherit.aes = FALSE,
             show.legend = FALSE) +
  geom_text(data = mean_da,
            aes(x = Inf, y = Inf, label = mean_label, color = label),
            hjust = 1.05, vjust = c(1.5, 3.5, 1.5, 3.5),
            size = 3, inherit.aes = FALSE, show.legend = FALSE) +
  facet_grid(. ~ tag) +
  scale_x_log10() +
  theme_cowplot() +
  theme(text = element_text(size = 12), legend.position = "top") +
  labs(y = "Counts", x = "Length (bp, log-scaled)", color = "") +
  scale_color_manual(values = c("#0072B2", "#E69F00"))
ggsave(file.path(fig_dir, "supp/S3.png"), s3, width = 8, height = 4.5, units = "in", dpi = 600)
