### Written by Valeria Anorve-Garibay
# Figure 2
# a: mean percentage of the genome inferred as archaic per municipality (analyses/recent_admixture/02.ArchaicByGeography.R)
# panel a is saved separately (Fig2a.pdf) and placed in Illustrator
# b: proportion of introgressed sequence by continental ancestry (analyses/ancestry_heterozygosity/01.AncestryPairs.py)
# c: observed vs expected diploid ancestry backgrounds (analyses/ancestry_heterozygosity/01.AncestryPairs.py)

library(mxmaps)
library(dplyr)
library(ggplot2)
library(sf)
library(scico)
library(tidyr)
library(cowplot)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
DATA = file.path(BASE, "data")
OUT = file.path(BASE, "output/recent_admixture")
HET = file.path(BASE, "output/ancestry_heterozygosity")
FIG_MAIN = file.path(THESIS, "figures/main")

region_order = c("Norte de Mexico", "Norte de Mesoamerica", "Occidente de Mexico", "Golfo de Mexico",
                 "Centro de Mexico", "Oaxaca", "Mayan region")

mxmun = read.delim(file.path(DATA, "MX_RegionsMapData.txt"), colClasses = c(region = "character"))
mun_summ = read.delim(file.path(OUT, "municipality_summary.txt"), colClasses = c(region = "character"))

# a
# municipality polygons
data(mxmunicipio.map)
mun_sf = mxmunicipio.map %>%
  arrange(group, order) %>%
  mutate(region = sprintf("%05d", as.numeric(region))) %>%
  st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
  group_by(region, group) %>%
  summarise(geometry = st_cast(st_combine(geometry), "POLYGON"), .groups = "drop") %>%
  st_make_valid() %>%
  left_join(mxmun %>% dplyr::select(region, macro_region), by = "region") %>%
  left_join(mun_summ %>% dplyr::select(region, value, n), by = "region")

# geographic region outlines, simplified to smooth municipality edges
reg_sf = mun_sf %>%
  group_by(macro_region) %>%
  summarise(geometry = st_union(st_buffer(geometry, 0)), .groups = "drop") %>%
  st_make_valid() %>%
  st_simplify(dTolerance = 0.005) %>%
  filter(!is.na(macro_region)) %>%
  mutate(reg_num = match(macro_region, region_order)) %>%
  arrange(reg_num)

# point on surface instead of centroid since some regions are concave and the centroid falls outside
reg_lab = st_point_on_surface(reg_sf)

pltA = ggplot() +
  geom_sf(data = mun_sf, fill = "white", color = NA, linewidth = 0.02) +
  geom_sf(data = filter(mun_sf, !is.na(value)), aes(fill = value), linewidth = 0.1) +
  geom_sf(data = reg_sf, fill = NA, color = "black", linewidth = 0.55) +
  geom_label(data = reg_lab, aes(geometry = geometry, label = reg_num), stat = "sf_coordinates",
             size = 6, fontface = "bold", label.size = 0.5, label.r = unit(0.5, "lines"), fill = "white") +
  scale_fill_scico(palette = "roma", direction = 1, labels = function(x) sprintf("%.1f%%", x),
                   name = "Average archaic ancestry") +
  coord_sf(crs = 6372) +
  theme_void() +
  theme(
    legend.position = c(0.18, 0.15),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18),
    legend.key.height = unit(1.5, "lines"),
    plot.background = element_rect(fill = NA, color = NA),
    panel.background = element_rect(fill = NA, color = NA),
    legend.background = element_rect(fill = NA, color = NA),
    legend.key = element_rect(fill = NA, color = NA)
  )

# b
by_anc = read.delim(file.path(HET, "introgression_by_ancestry_MXB.txt"))
by_anc$anc = factor(by_anc$anc, levels = c("AFR", "EUR", "AMR"))

pltB = ggplot(by_anc, aes(x = anc, y = P_A_given_I, fill = anc)) +
  geom_col(color = "black") +
  scale_fill_manual(values = c("#0072B2", "#D55E00", "#661100")) +
  ylim(0, 1) +
  labs(x = "", y = "Introgressed proportion") +
  theme_cowplot() +
  theme(text = element_text(size = 16), legend.position = "none", axis.text = element_text(size = 14))

# c (same plot as analyses/ancestry_heterozygosity/02.SuppFig14.R)
pair_order = c("AFR/AFR", "AFR/EUR", "AFR/AMR", "EUR/EUR", "EUR/AMR", "AMR/AMR")

p_to_stars = function(p) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
}

make_pairs_plot = function(df, text_size = 12) {
  df$pair = factor(paste0(df$anc1_label, "/", df$anc2_label), levels = pair_order)
  df$pair_num = as.numeric(df$pair)
  # stars from Bonferroni-corrected p-values across the 6 ancestry backgrounds, within each test
  df$stars_cont = p_to_stars(p.adjust(df$p_cont, "bonferroni"))
  df$stars_arc = p_to_stars(p.adjust(df$p_arc, "bonferroni"))

  plot_pairs = df %>%
    dplyr::select(pair, prop_cont, mean_cont) %>%
    pivot_longer(cols = c(prop_cont, mean_cont), names_to = "type", values_to = "prop") %>%
    mutate(type = factor(type, levels = c("prop_cont", "mean_cont"), labels = c("Observed", "Expected")))

  ggplot(plot_pairs, aes(x = pair, y = prop, fill = type)) +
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
    labs(y = "Proportion", x = "", fill = "") +
    theme_cowplot() +
    theme(
      legend.position = "top",
      text = element_text(size = text_size),
      axis.text = element_text(size = 14),
      plot.margin = margin(b = 20)
    )
}

df_pairs = read.delim(file.path(HET, "ancestry_pairs_MXB.txt"))
pltC = make_pairs_plot(df_pairs, text_size = 16)

# Bonferroni check across the 6 ancestry backgrounds (alpha = 0.05 / 6)
df_pairs %>%
  mutate(p_cont_bonf = p.adjust(p_cont, "bonferroni"), p_arc_bonf = p.adjust(p_arc, "bonferroni"),
         sig_cont_bonf = p_cont_bonf < 0.05, sig_arc_bonf = p_arc_bonf < 0.05) %>%
  dplyr::select(anc1_label, anc2_label, p_cont, p_cont_bonf, sig_cont_bonf, p_arc, p_arc_bonf, sig_arc_bonf)

ggsave(file.path(FIG_MAIN, "Fig2a.pdf"), pltA, width = 10, height = 7, device = cairo_pdf)

# empty space for panel a
top_row = (ggplot() + theme_void() | plot_spacer() | pltB) +
  plot_layout(widths = c(1, 0.4, 1))

plt = (top_row / plot_spacer() / pltC) +
  plot_layout(heights = c(1, 0.2, 1.2)) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(size = 16, face = "bold", margin = margin(r = 4)),
    plot.tag.position = "topleft"
  )

ggsave(file.path(FIG_MAIN, "Fig2.pdf"), plt, width = 12, height = 10)
