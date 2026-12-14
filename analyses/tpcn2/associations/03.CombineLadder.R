### Written by Valeria Anorve-Garibay
# Combines the three TPCN2 models from 02.FitLadder.R (SI 9.4)
# Type II Wald chi-square test per fixed-effect term (car::Anova), state as one term
# Benjamini-Hochberg FDR across the fixed-effect terms within each model (4, 6 and 8 terms)
# Run after the 3 tasks finish

library(data.table)

# paths
DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/linear_models"
OUTDIR = file.path(DIR, "results_tpcn2")
FULL = file.path(OUTDIR, "full")

read_all = function(suffix) {
  f = sort(list.files(FULL, pattern = paste0("^step\\d_.*_", suffix, "\\.tsv$"), full.names = TRUE))
  stopifnot(length(f) == 3) # catches failed tasks
  setorder(rbindlist(lapply(f, fread)), step)
}

coefs = read_all("coefs")
anova = read_all("anova")
varcomp = read_all("varcomp")
fitst = read_all("fit")

# same individuals in all three models (2,307 individuals from 724 localities)
stopifnot(uniqueN(fitst$n) == 1)
fitst[, .(step, model, n, n_localities, singular, conv_messages)]

# Wald chi-square tests per term with Benjamini-Hochberg FDR within each model
anova[, fdr := p.adjust(p, method = "BH"), by = step]
anova[, .(n_terms = .N), by = .(step, model)] # 4, 6 and 8
anova[, .(model, term, chisq, df, p, fdr, sig_fdr = fdr < 0.05)]

# carrier effect across the three models
carrier = coefs[term == "carrier1", .(step, model, beta, se, t, p)]
carrier = merge(carrier, anova[term == "carrier", .(step, chisq, p_anova = p, fdr)], by = "step")
carrier = merge(carrier, fitst[, .(step, n, n_localities, singular)], by = "step")
carrier = merge(carrier, dcast(varcomp, step ~ component, value.var = "variance"), by = "step")
setorder(carrier, step)
carrier[, attenuation_pct := round(100 * (1 - beta / beta[step == 1]), 1)]
carrier

fwrite(coefs, file.path(OUTDIR, "ladder_all_coefs.tsv"), sep = "\t") # every term, every model
fwrite(anova, file.path(OUTDIR, "ladder_all_anova.tsv"), sep = "\t") # Wald chi-square per term, with FDR
fwrite(varcomp, file.path(OUTDIR, "ladder_varcomp.tsv"), sep = "\t")
fwrite(fitst, file.path(OUTDIR, "ladder_fit_stats.tsv"), sep = "\t")
fwrite(carrier, file.path(OUTDIR, "ladder_carrier.tsv"), sep = "\t") # carrier only, with attenuation
