### Written by Valeria Anorve-Garibay
# Supp. Fig. 20: Pearson correlations of haplotype-level archaic calls between JA-Net subwindows in each metabolic candidate region (SI 9.2)
# Subwindows from 04.ArchaicDosage.R
# red x-axis labels: subwindows overlapping the gene, *: selected subwindow for archaic dosage

library(data.table)
library(ggplot2)
library(cowplot)
library(ggtext)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
FIG_SUPP = file.path(THESIS, "figures/supp")

core = fread(file.path(OUT, "metabolic_regions_JA-Net_subwindows.txt"))
picked = fread(file.path(OUT, "metabolic_regions_selected_subwindow.txt"))
info_cols = c("genomic_region", "metabolic_gene", "chrom", "spos", "epos", "in_gene", "prop_introgressed")
hap_cols = setdiff(names(core), info_cols)

plot_region = function(r, show_legend = FALSE) {
  sub_r = core[genomic_region == r][order(spos)]
  m = as.matrix(sub_r[, lapply(.SD, function(x) as.integer(sub(".*:", "", x) == "1")), .SDcols = hap_cols])
  cm = cor(t(m))
  is_pick = sub_r$spos == picked[genomic_region == r]$spos
  n = nrow(sub_r)
  
  # subwindows numbered by position, x labels colored by gene overlap
  x_lab = sprintf("<span style='color:%s'>%d%s</span>", ifelse(sub_r$in_gene, "red", "black"), seq_len(n), ifelse(is_pick, "*", ""))
  y_lab = sprintf("%d%s", seq_len(n), ifelse(is_pick, "*", ""))
  d = data.table(x = factor(rep(seq_len(n), each = n), labels = x_lab),
                 y = factor(rep(seq_len(n), times = n), labels = y_lab),
                 r = as.vector(cm))
  
  ggplot(d, aes(x, y, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_viridis_c(option = "viridis", limits = c(0, 1), breaks = seq(0, 1, 0.2), name = "r") +
    labs(title = sprintf("%s (%s)", r, unique(sub_r$metabolic_gene)), x = NULL, y = NULL) +
    coord_fixed() +
    theme_cowplot() +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(size = 9, face = "bold"),
      axis.text.x = element_markdown(size = 9),
      axis.text.y = element_text(size = 9),
      legend.position = if (show_legend) "right" else "none"
    )
}

# regions by chromosome and position: VPS13D, GCG, HDLBP, TPCN2, SCARB1, SLC16A11
regions = unique(core[, .(genomic_region, chrom, spos)][, .(spos = min(spos)), by = .(genomic_region, chrom)])
regions = regions[order(as.integer(sub("chr", "", chrom)), spos)]$genomic_region

leg = get_legend(plot_region(regions[1], show_legend = TRUE))
grid = plot_grid(plotlist = lapply(regions, plot_region), ncol = 3, labels = "auto", label_size = 10)
fig = plot_grid(grid, leg, ncol = 2, rel_widths = c(1, 0.08))
ggsave(file.path(FIG_SUPP, "S20.png"), fig, width = 10, height = 7, dpi = 600)
