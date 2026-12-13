### Written by Valeria Anorve-Garibay
# Supp. Fig. 21: continental ancestry background of introgressed and non-introgressed haplotypes at the six metabolic candidate regions (SI 9.3)
# From the JA-Net calls at the selected subwindow of each region (04.DefineArchaicDosage.R)
# Also prints the correlation between archaic dosage and genome-wide AMR ancestries (Fig. 4b)

library(data.table)
library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
FIG_SUPP = file.path(THESIS, "figures/supp")

dat = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))

# regions by chromosome and position
reg = unique(dat[, .(genomic_region, metabolic_gene)])
reg[, `:=`(chr = as.integer(sub("chr(\\d+):.*", "\\1", genomic_region)), start = as.numeric(sub(".*:(\\d+)-.*", "\\1", genomic_region)))]
setorder(reg, chr, start)
dat[, metabolic_gene := factor(metabolic_gene, levels = reg$metabolic_gene)]

# haplotypes on each ancestry background, introgressed and non-introgressed
bg = dat[, .(intro_AMR = sum(ag_inAMR), intro_EUR = sum(ag_inEUR), intro_AFR = sum(ag_inAFR),
             nonintro_AMR = sum(n_AMR_local - ag_inAMR),
             nonintro_EUR = sum(n_EUR_local - ag_inEUR),
             nonintro_AFR = sum(n_AFR_local - ag_inAFR)), by = metabolic_gene]
bl = melt(bg, id.vars = "metabolic_gene", variable.name = "group_anc", value.name = "n")
bl[, c("group", "local_anc") := tstrsplit(group_anc, "_", fixed = TRUE)]
bl[, group := factor(group, levels = c("intro", "nonintro"), labels = c("Introgressed", "Non-introgressed"))]
bl[, local_anc := factor(local_anc, levels = c("AFR", "EUR", "AMR"))]
bl[, prop := 100 * n / sum(n), by = .(metabolic_gene, group)]

# SI 9.3: introgressed haplotypes on AMR backgrounds, 91.4% to 99.9%
dcast(bl, metabolic_gene ~ group + local_anc, value.var = "prop")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 1) else x)]

anc_cols = c(AMR = "#661100", EUR = "#D55E00", AFR = "#0072B2")

plt = ggplot(bl, aes(x = local_anc, y = prop, fill = local_anc)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = anc_cols, guide = "none") +
  facet_grid(group ~ metabolic_gene) +
  labs(x = "", y = "Haplotypes (%)") +
  theme_cowplot() +
  theme(strip.background = element_rect(fill = "grey90"))
ggsave(file.path(FIG_SUPP, "S21.png"), plt, width = 10, height = 5, dpi = 600)

# SI 9.3 and Fig. 4b: archaic dosage vs genome-wide AMR ancestries, r = 0.32 to 0.40
dat[, .(r_AMR = round(cor(ag, AMR, use = "complete.obs"), 2)), by = metabolic_gene][order(metabolic_gene)]
