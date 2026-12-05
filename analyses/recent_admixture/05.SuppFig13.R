### Written by Valeria Anorve-Garibay
# Supp. Fig. 13: percentage of the genome inferred as archaic vs global AFR, EUR and AMR ancestries

library(ggplot2)
library(cowplot)
library(ggpubr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/recent_admixture")
FIG_SUPP = file.path(THESIS, "figures/supp")

summ_stats = read.delim(file.path(OUT, "archaic_vs_global_ancestry.txt"))
cor_res = read.delim(file.path(OUT, "archaic_vs_global_ancestry_cor.txt"))

anc_cols = c(AFR = "#0072B2", EUR = "#D55E00", AMR = "#661100")

plot_anc = function(anc) {
  r = cor_res$r[cor_res$ancestry == anc]
  p = cor_res$p[cor_res$ancestry == anc]
  ggplot(summ_stats, aes(x = .data[[anc]] * 100, y = aut_pb * 100)) +
    geom_point(color = anc_cols[[anc]], size = 1) +
    geom_smooth(method = "lm", color = "black") +
    labs(x = paste0("% of ", anc, " ancestries"), y = "% of genome introgressed",
         caption = sprintf("r = %.2f, p-value %s", r, ifelse(p < 2.2e-16, "< 2.2e-16", sprintf("= %.2g", p)))) +
    xlim(0, 100) +
    theme_cowplot() +
    theme(text = element_text(size = 16), axis.title = element_text(color = "black"))
}

plt = ggarrange(plot_anc("AFR"), plot_anc("EUR"), plot_anc("AMR"), ncol = 3)
ggsave(file.path(FIG_SUPP, "S13.png"), plt, width = 8, height = 4, dpi = 600)
