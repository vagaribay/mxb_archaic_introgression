### Written by Valeria Anorve-Garibay
# Combines the 30 model results from 07.FitLMM.R and applies Bonferroni correction (SI 9.3, Supp Table 4)
# Bonferroni across the 30 tests (6 candidate regions x 5 traits), separately in each model
# Run after all 30 jobs finish

library(data.table)

# paths
DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/linear_models"
RESULTS = file.path(DIR, "results")

files = list.files(RESULTS, pattern = "\\.tsv$", full.names = TRUE)
stopifnot(length(files) == 30) # catches failed jobs

results = rbindlist(lapply(files, fread))
results[, p_bonf := p.adjust(p, method = "bonferroni"), by = model]

# GRM variance at 0, the model is the same as a linear model
results[singular == TRUE]

# SI 9.3: individuals per trait, the same in both models (4,407 total and HDL cholesterol, 4,378 LDL, 4,406 triglycerides, 4,349 glucose)
unique(results[, .(trait, model, n)])[order(trait, model)]

# Bonferroni significant: 8 in Model 1, none in Model 2
results[p_bonf < 0.05, .(metabolic_gene, trait, model, beta, se, p, p_bonf)][order(model, p)]
results[, .(n_sig = sum(p_bonf < 0.05)), by = model]

# strongest association in Model 1 (TPCN2 and total cholesterol, beta = -0.100, p = 7.24e-06)
results[model == "M1_unadjusted"][which.min(p)]

fwrite(results, file.path(DIR, "assoc_results_grm.txt"), sep = "\t")
