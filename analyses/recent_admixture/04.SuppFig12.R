### Written by Valeria Anorve-Garibay
# Supp. Fig. 12: total archaic sequence per individual across geographic regions in Mexico
# Map of Mexico colored by geographic region shown on top

library(mxmaps)
library(dplyr)
library(sf)
library(ggplot2)
library(cowplot)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
DATA = file.path(BASE, "data")
OUT = file.path(BASE, "output/recent_admixture")
FIG_SUPP = file.path(THESIS, "figures/supp")

region_order = c("Norte de Mexico", "Norte de Mesoamerica", "Occidente de Mexico", "Golfo de Mexico",
                 "Centro de Mexico", "Oaxaca", "Mayan region")
region_labels = c("North of Mexico", "North of Mesoamerica", "Western Mexico", "Gulf of Mexico",
                  "Central Mexico", "Oaxaca", "Mayan region")

region_cols = c(
  "North of Mexico" = rgb(0, 158, 115, max = 255),
  "North of Mesoamerica" = rgb(230, 159, 0, max = 255),
  "Western Mexico" = rgb(0, 114, 178, max = 255),
  "Gulf of Mexico" = rgb(204, 121, 167, max = 255),
  "Central Mexico" = rgb(86, 180, 233, max = 255),
  "Oaxaca" = rgb(240, 228, 66, max = 255),
  "Mayan region" = rgb(213, 94, 0, max = 255)
)

# polygons from the mxmaps point tables
to_sf = function(map_df) {
  map_df %>%
    arrange(group, order) %>%
    st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
    group_by(region, group) %>%
    summarise(geometry = st_cast(st_combine(geometry), "POLYGON"), .groups = "drop") %>%
    st_make_valid()
}

# map: municipalities colored by geographic region, with state borders
mxmun = read.delim(file.path(DATA, "MX_RegionsMapData.txt"), colClasses = c(region = "character"))
data(mxmunicipio.map)
data(mxstate.map)
mun_sf = to_sf(mxmunicipio.map %>% mutate(region = sprintf("%05d", as.numeric(region)))) %>%
  left_join(mxmun %>% dplyr::select(region, macro_region), by = "region") %>%
  mutate(arch_region = factor(macro_region, levels = region_order, labels = region_labels))
state_sf = to_sf(mxstate.map)

map = ggplot() +
  geom_sf(data = mun_sf, aes(fill = arch_region), color = NA) +
  geom_sf(data = state_sf, fill = NA, color = "gray20", linewidth = 0.1) +
  scale_fill_manual(values = region_cols) +
  theme_void() +
  theme(legend.position = "none")

# violins
meta = read.delim(file.path(OUT, "per_individual_geography.txt"), stringsAsFactors = FALSE)
meta$arch_region = factor(meta$arch_region, levels = region_labels)
scale_factor = max(meta$total_length / 1e6) / max(meta$pct)

violin = ggplot(meta, aes(x = arch_region, y = total_length / 1e6, fill = arch_region)) +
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

plt = violin + inset_element(map, left = 0.05, bottom = 0.55, right = 0.95, top = 1)

ggsave(file.path(FIG_SUPP, "S12.png"), plt, width = 8, height = 6, dpi = 600)
