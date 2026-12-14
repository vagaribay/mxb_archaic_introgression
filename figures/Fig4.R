### Written by Valeria Anorve-Garibay
# Figure 4
# a: archaic dosage effect on each metabolic trait, Model 1 vs Model 2 (analyses/associations/09.CombineResults.R)
# b: correlation between archaic dosage and genome-wide AMR ancestries (analyses/associations/06.AssocInput.R)
# c: mean total cholesterol at TPCN2 by local ancestry background and archaic dosage
# d: carrier effect at TPCN2 across the ladder models (analyses/associations/tpcn2/03.CombineLadder.R)

library(data.table)
library(ggplot2)
library(cowplot)
library(patchwork)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
META = file.path(BASE, "data/MX_PopData_RegionsMapData.txt")
META_2023 = file.path(BASE, "data/metadata_all_MXB_clean.txt")
LADDER = file.path(OUT, "results_tpcn2")
FIG_MAIN = file.path(THESIS, "figures/main")

MIN_N = 40
anc_order = c("AFR/AFR", "AFR/EUR", "AFR/AMR", "EUR/EUR", "EUR/AMR", "AMR/AMR")
trait_cols = c(Cholesterol = "#E69F00", HDL = "#CC79A7", LDL = "#009E73", Triglycerides = "#D55E00", Glucose = "#0072B2")

dat = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))
results = fread(file.path(OUT, "assoc_results_grm.txt"))
carrier = fread(file.path(LADDER, "ladder_carrier.tsv"))

# regions by chromosome and position
reg = unique(dat[, .(genomic_region, metabolic_gene)])
reg[, `:=`(chr = as.integer(sub("chr(\\d+):.*", "\\1", genomic_region)), start = as.numeric(sub(".*:(\\d+)-.*", "\\1", genomic_region)))]
setorder(reg, chr, start)
dat[, metabolic_gene := factor(metabolic_gene, levels = reg$metabolic_gene)]
results[, metabolic_gene := factor(metabolic_gene, levels = reg$metabolic_gene)]

# same individuals as the models
dat = dat[complete.cases(dat[, .(ag, age, sex, BMI_INT, AMR)])]

# local ancestry background at the selected subwindow, e.g. "AMR:1/EUR:0" -> "AMR/EUR"
dat[, local_anc := gsub(":[01]", "", hap_config)]
dat[local_anc == "AMR/AFR", local_anc := "AFR/AMR"]
dat[local_anc == "AMR/EUR", local_anc := "EUR/AMR"]
dat[local_anc == "EUR/AFR", local_anc := "AFR/EUR"]
dat[, local_anc := factor(local_anc, levels = anc_order)]

# a: Model 1 vs Model 2
wide = dcast(results, metabolic_gene + trait ~ model, value.var = c("beta", "se", "p_bonf"))
setnames(wide, c("beta_M1_unadjusted", "beta_M2_ancestry_adj", "se_M1_unadjusted", "se_M2_ancestry_adj", "p_bonf_M1_unadjusted", "p_bonf_M2_ancestry_adj"),
         c("beta1", "beta2", "se1", "se2", "pb1", "pb2"))
wide[, `:=`(xlo = beta1 - 1.96 * se1, xhi = beta1 + 1.96 * se1, ylo = beta2 - 1.96 * se2, yhi = beta2 + 1.96 * se2)]
wide[, significance := factor(fifelse(pb1 < 0.05 & pb2 >= 0.05, "Model 1 only", "Neither"), levels = c("Neither", "Model 1 only"))]
wide[, trait_lab := factor(sub("_INT", "", trait), levels = names(trait_cols))]

pA = ggplot(wide, aes(beta1, beta2, colour = trait_lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.4, colour = "grey70") +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_segment(aes(x = xlo, xend = xhi, yend = beta2), linewidth = 0.35, alpha = 0.45) +
  geom_segment(aes(xend = beta1, y = ylo, yend = yhi), linewidth = 0.35, alpha = 0.45) +
  geom_point(aes(shape = significance), size = 3, stroke = 1) +
  scale_colour_manual(values = trait_cols, name = "Trait") +
  scale_shape_manual(values = c(Neither = 1, `Model 1 only` = 16), name = "Bonferroni significant") +
  coord_cartesian(xlim = c(-0.15, 0.1), ylim = c(-0.15, 0.1)) +
  labs(x = expression(beta["archaic dosage"] ~ "(age + sex + BMI)"), y = expression(beta["archaic dosage"] ~ "(+ AMR ancestries)")) +
  theme_cowplot(font_size = 10)

# b: archaic dosage vs genome-wide AMR ancestries
corr = dat[, .(r_AMR = cor(ag, AMR, use = "complete.obs")), by = metabolic_gene]

pB = ggplot(corr, aes(metabolic_gene, r_AMR)) +
  geom_segment(aes(xend = metabolic_gene, y = 0, yend = r_AMR), colour = "grey75", linewidth = 0.7) +
  geom_point(size = 3, colour = "#661100") +
  coord_flip() +
  scale_y_continuous(limits = c(0, 0.5), breaks = seq(0, 0.5, 0.1)) +
  labs(x = NULL, y = "Pearson's r (archaic dosage, AMR ancestries)") +
  theme_cowplot(font_size = 10)

# c: total cholesterol at TPCN2 by local ancestry background and archaic dosage
# same individuals and covariates as the ladder models in d (01.TPCN2LadderInput.R)
tp = dat[metabolic_gene == "TPCN2"]
meta = fread(META)[name %in% tp$name, .(name, IID = as.character(SAMPLE_ID), inegi_loc)]
meta_2023 = fread(META_2023, colClasses = "character")[, .(IID, estrato1, index2)]
meta = merge(meta, meta_2023, by = "IID", all.x = TRUE)
tp = merge(tp, meta, by = "name", all.x = TRUE)
tp[, `:=`(altitude_km = altitud / 1000,
          locality_id = factor(inegi_loc),
          lang = factor(index2, levels = c("0", "1"), labels = c("Spanish", "Indigenous")),
          living = factor(estrato1, levels = c("0", "1"), labels = c("Rural", "Urban")))]
ladder_vars = c("Cholesterol", "Cholesterol_INT", "age", "sex", "BMI_INT", "altitude_km", "state_name", "locality_id", "lang", "living")
tp = tp[complete.cases(tp[, ..ladder_vars])]
stopifnot(tp[local_anc == "AMR/AMR", .N] == carrier$n[1]) # 2,365
s_tp = tp[, .(mean = mean(Cholesterol), se = sd(Cholesterol) / sqrt(.N), n = .N), by = .(local_anc, g = factor(ag, levels = 0:2))][n >= MIN_N]
pd = position_dodge(0.55)

pC = ggplot(s_tp, aes(local_anc, mean, colour = g)) +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), position = pd, size = 0.5, fatten = 2.6) +
  geom_text(aes(y = mean + se, label = n), position = pd, vjust = -0.9, size = 2.5, show.legend = FALSE) +
  scale_colour_manual(values = c("0" = "black", "1" = "#E6855E", "2" = "#B2182B"), name = "Archaic dosage") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
  labs(x = "Local ancestry background", y = "Mean ± SE (mg/dL)") +
  theme_cowplot(font_size = 10)

# d: carrier effect across the ladder models, BH-adjusted p within each model
step_cols = c("Baseline", "+ Geography", "+ Sociocultural")
stp = carrier[, .(model, beta, p = fdr, lo = beta - 1.96 * se, hi = beta + 1.96 * se)]
stp[, model := factor(model, levels = rev(step_cols))]
stp[, plab := fifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))]

pD = ggplot(stp, aes(beta, model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.15, linewidth = 0.6) +
  geom_point(size = 3.5) +
  geom_text(aes(x = 0.03, label = plab), hjust = 0, size = 3) +
  scale_x_continuous(limits = c(-0.3, 0.3), breaks = seq(-0.3, 0.3, 0.1), labels = function(x) sprintf("%.1f", x)) +
  coord_cartesian(clip = "off") +
  labs(x = "Effect size of archaic haplotype", y = "") +
  theme_cowplot(font_size = 10)

fig4 = ((pA | pB) + plot_layout(widths = c(1.3, 1.1))) /
  ((pC | pD) + plot_layout(widths = c(1.3, 1.1))) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 11, face = "bold"), plot.tag.location = "plot", plot.tag.position = "topleft")

ggsave(file.path(FIG_MAIN, "Figure4.png"), fig4, width = 9, height = 7, dpi = 300)
