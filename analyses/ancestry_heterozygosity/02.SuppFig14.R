### Written by Valeria Anorve-Garibay
# Supp. Fig. 14: observed vs expected diploid ancestry backgrounds and P(introgressed | ancestry background) in northern and southern Mexico
# Same plot as Fig. 2c (figures/Fig2.R)

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/ancestry_heterozygosity")
FIG_SUPP = file.path(THESIS, "figures/supp")

pair_order = c("AFR/AFR", "AFR/EUR", "AFR/AMR", "EUR/EUR", "EUR/AMR", "AMR/AMR")

p_to_stars = function(p) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
}

# observed (gray) vs expected (white) proportion of each diploid ancestry background
# black stars: deviation in the proportion of windows, blue stars: deviation in P(introgressed | ancestry background), both Bonferroni corrected
# percentages below the bars: observed (dark blue) and expected (light blue) P(introgressed | ancestry background)
make_pairs_plot = function(df, text_size = 12, facet_by = NULL) {
  df$pair = factor(paste0(df$anc1_label, "/", df$anc2_label), levels = pair_order)
  df$pair_num = as.numeric(df$pair)
  # stars from Bonferroni-corrected p-values across the 6 ancestry backgrounds, within each group and test
  df = df %>%
    group_by(across(any_of(facet_by))) %>%
    mutate(p_cont_bonf = p.adjust(p_cont, "bonferroni"), p_arc_bonf = p.adjust(p_arc, "bonferroni")) %>%
    ungroup() %>%
    as.data.frame()
  df$stars_cont = p_to_stars(df$p_cont_bonf)
  df$stars_arc = p_to_stars(df$p_arc_bonf)
  
  plot_pairs = df %>%
    dplyr::select(pair, prop_cont, mean_cont, dplyr::any_of(facet_by)) %>%
    pivot_longer(cols = c(prop_cont, mean_cont), names_to = "type", values_to = "prop") %>%
    mutate(type = factor(type, levels = c("prop_cont", "mean_cont"), labels = c("Observed", "Expected")))
  
  p = ggplot(plot_pairs, aes(x = pair, y = prop, fill = type)) +
    geom_col(position = position_dodge(width = 0.9), color = "black", width = 0.7) +
    geom_errorbar(data = df, aes(x = pair, ymin = mean_cont - sd_cont, ymax = mean_cont + sd_cont),
                  inherit.aes = FALSE, width = 0.08, position = position_nudge(x = 0.22)) +
    geom_text(data = df, aes(x = pair, y = pmax(prop_cont, mean_cont + sd_cont) + 0.03, label = stars_cont),
              inherit.aes = FALSE, size = 5) +
    geom_text(data = df, aes(x = pair, y = pmax(prop_cont, mean_cont + sd_cont) + 0.06, label = stars_arc),
              inherit.aes = FALSE, size = 5, color = "#003399") +
    geom_text(data = df, aes(x = pair_num - 0.22, y = -0.02, label = paste0(round(obs_intro_by_pair * 100, 2), "%")),
              inherit.aes = FALSE, size = text_size / 4, color = "#003399") +
    geom_text(data = df, aes(x = pair_num + 0.22, y = -0.02, label = paste0(round(mean_arc * 100, 2), "%")),
              inherit.aes = FALSE, size = text_size / 4, color = "#56B4E9") +
    scale_fill_manual(values = c("Observed" = "gray70", "Expected" = "white")) +
    labs(y = "Proportion", x = "Local ancestry background", fill = "") +
    theme_cowplot() +
    theme(
      legend.position = "top",
      text = element_text(size = text_size),
      axis.text = element_text(size = 14),
      plot.margin = margin(b = 20)
    )
  if (!is.null(facet_by)) {
    p = p + facet_wrap(as.formula(paste("~", facet_by)), ncol = 1)
  }
  p
}

df_ns = read.delim(file.path(OUT, "ancestry_pairs_north_south.txt"))
plt = make_pairs_plot(df_ns, text_size = 16, facet_by = "group")
ggsave(file.path(FIG_SUPP, "S14.png"), plt, width = 10, height = 10, dpi = 600)

# Bonferroni check across the 6 ancestry backgrounds, within each group (alpha = 0.05 / 6)
df_ns %>%
  group_by(group) %>%
  mutate(p_cont_bonf = p.adjust(p_cont, "bonferroni"), p_arc_bonf = p.adjust(p_arc, "bonferroni")) %>%
  ungroup() %>%
  mutate(sig_cont_bonf = p_cont_bonf < 0.05, sig_arc_bonf = p_arc_bonf < 0.05) %>%
  dplyr::select(group, anc1_label, anc2_label, p_cont, p_cont_bonf, sig_cont_bonf, p_arc, p_arc_bonf, sig_arc_bonf) %>%
  as.data.frame()
