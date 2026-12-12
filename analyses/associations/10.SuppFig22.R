### Written by Valeria Anorve-Garibay
# Supp. Fig. 22: mean trait values by local ancestry background and archaic dosage for the Bonferroni-significant associations in Model 1 (SI 9.4)
# Local ancestry and archaic dosage at the selected JA-Net subwindow (04.ArchaicDosage.R), traits in mg/dL (not transformed)
# Same individuals as the models (complete cases for archaic dosage, age, sex, BMI and AMR, 07.FitLMM.R)
# Only groups with at least 40 individuals are shown

library(data.table)
library(ggplot2)
library(cowplot)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
FIG_SUPP = file.path(THESIS, "figures/supp")

MIN_N = 40
anc_order = c("AMR/AMR", "AMR/EUR", "AFR/AMR", "EUR/EUR", "AFR/EUR", "AFR/AFR")

dat = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))
results = fread(file.path(OUT, "assoc_results_grm.txt"))

# same individuals as the models
dat = dat[complete.cases(dat[, .(ag, age, sex, BMI_INT, AMR)])]

# local ancestry background at the selected subwindow, e.g. "AMR:1/EUR:0" -> "AMR/EUR"
dat[, local_anc := gsub(":[01]", "", hap_config)]
dat[local_anc == "AMR/AFR", local_anc := "AFR/AMR"]
dat[local_anc == "EUR/AMR", local_anc := "AMR/EUR"]
dat[local_anc == "EUR/AFR", local_anc := "AFR/EUR"]
dat[, local_anc := factor(local_anc, levels = anc_order)]
table(dat$local_anc, dat$ag, useNA = "ifany")

# Bonferroni-significant associations in Model 1 (8)
hits = results[model == "M1_unadjusted" & p_bonf < 0.05, .(metabolic_gene, trait, p_bonf)][order(p_bonf)]
hits[, raw := sub("_INT$", "", trait)]
hits[, panel := paste0(metabolic_gene, " — ", raw)]
hits

# mean and SE of the trait (mg/dL) by local ancestry and archaic dosage
s = rbindlist(lapply(seq_len(nrow(hits)), function(i) {
  h = hits[i]
  dat[metabolic_gene == h$metabolic_gene & !is.na(get(h$raw)),
      .(mean = mean(get(h$raw)), se = sd(get(h$raw)) / sqrt(.N), n = .N),
      by = .(local_anc, g = factor(ag, levels = 0:2))][, `:=`(gene = h$metabolic_gene, raw = h$raw, panel = h$panel)]
}))
# individuals per panel, the same as the model n (4,407 total and HDL cholesterol, 4,378 LDL)
merge(s[, .(n_plot = sum(n)), by = .(gene, raw)], results[model == "M1_unadjusted", .(gene = metabolic_gene, raw = sub("_INT$", "", trait), n_model = n)], by = c("gene", "raw"))

ss = s[n >= MIN_N]
ss[, panel := factor(panel, levels = hits$panel)]

pd = position_dodge(0.55)
plt = ggplot(ss, aes(local_anc, mean, colour = g)) +
  geom_pointrange(aes(ymin = mean - se, ymax = mean + se), position = pd, size = 0.5, fatten = 2.6) +
  geom_text(aes(y = mean + se, label = n), position = pd, vjust = -0.9, size = 2.5, show.legend = FALSE) +
  facet_wrap(~ panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = c("0" = "black", "1" = "#E6855E", "2" = "#B2182B"), name = "Archaic dosage") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
  labs(x = "", y = "Mean ± SE (mg/dL)") +
  theme_cowplot() +
  theme(legend.position = "top", strip.text = element_text(face = "bold.italic"))
ggsave(file.path(FIG_SUPP, "S22.png"), plt, width = 12, height = 3.5 * ceiling(nrow(hits) / 2), dpi = 300)

# checks for SI 9.4
means = dcast(ss, gene + raw + local_anc ~ g, value.var = "mean")
setnames(means, c("0", "1", "2"), c("dosage0", "dosage1", "dosage2"), skip_absent = TRUE)

# local ancestry alone: AMR/AMR lowest mean
s[, .(mean = sum(mean * n) / sum(n)), by = .(panel, local_anc)][order(panel, mean)][, .SD[1], by = panel]

# within AMR/AMR: two introgressed haplotypes lower than non-carriers in all eight
means[local_anc == "AMR/AMR", .(gene, raw, dosage0 = round(dosage0, 1), dosage1 = round(dosage1, 1), dosage2 = round(dosage2, 1), two_lower = dosage2 < dosage0)]

# outside AMR/AMR: carriers (1) vs non-carriers (0)
means[local_anc != "AMR/AMR", .(gene, raw, local_anc, diff_1_vs_0 = round(dosage1 - dosage0, 1))]

ss[gene == "TPCN2" & raw == "Cholesterol"][order(local_anc, g), .(local_anc, g, mean = round(mean, 1), n)]
