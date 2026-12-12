#!/usr/bin/env Rscript
### Written by Valeria Anorve-Garibay
# Linear mixed-effects models of archaic dosage and metabolic traits with lme4qtl (SI 9.3)
# One task = one (candidate region, trait) pair, 6 x 5 = 30 tasks
# Both models are fitted on the same individuals:
# Model 1: trait ~ ag + age + sex + BMI_INT + (1|ID), with a GRM random effect
# Model 2: trait ~ ag + age + sex + BMI_INT + AMR + (1|ID), with a GRM random effect
# p-values for archaic dosage from Wald tests
# usage: Rscript 07.FitLMM.R <task 1-30> <input_dir> <output_dir>
# input_dir has assoc_input.rds and grm.rds from 06.AssocInput.R
# output per model in <output_dir>/full/<gene>_<trait>_<model>*: .RData (model), _summary.txt, _anova.txt (car::Anova), _coefs.tsv (all fixed effects), _diagnostics.pdf
# plus one row per model in <output_dir>/<gene>_<trait>.tsv for 08.CombineResults.R

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(lme4)
  library(lme4qtl)
  library(car)
})

args = commandArgs(trailingOnly = TRUE)
task = as.integer(args[1])
indir = args[2]
outdir = args[3]
fulldir = file.path(outdir, "full")
dir.create(fulldir, showWarnings = FALSE, recursive = TRUE)

PHENO = c("LDL_INT", "HDL_INT", "Cholesterol_INT", "Triglycerides_INT", "Glucose_INT")

dat = readRDS(file.path(indir, "assoc_input.rds"))
GENES = levels(dat$metabolic_gene)

grid = CJ(gene = GENES, trait = PHENO, sorted = FALSE)
g = grid$gene[task]
ph = grid$trait[task]
cat("task", task, ":", g, ph, "\n")

# complete cases for the variables of both models, so both use the same individuals
vars = c(ph, "ag", "age", "sex", "BMI_INT", "AMR")
d = dat[metabolic_gene == g]
d = d[complete.cases(d[, ..vars])]

# GRM for these individuals
grm_full = readRDS(file.path(indir, "grm.rds"))
ids = intersect(d$ID, rownames(grm_full))
d = d[ID %in% ids]
K = grm_full[ids, ids]
rm(grm_full)
invisible(gc())
stopifnot(!anyDuplicated(d$ID))
cat("n =", nrow(d), "\n")

fit = function(covars, model) {
  f = as.formula(sprintf("%s ~ ag + %s + (1|ID)", ph, covars))
  tag = file.path(fulldir, sprintf("%s_%s_%s", g, ph, model))
  rdata = paste0(tag, ".RData")

  # reuse a model saved by an earlier run of this same job (only within one output_dir)
  if (file.exists(rdata)) {
    load(rdata)
    stopifnot(nobs(m) == nrow(d))
    cat(model, "loaded from", rdata, "\n")
  } else {
    t0 = Sys.time()
    m = relmatLmer(f, data = d, relmat = list(ID = K))
    cat(model, "done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
    save(m, file = rdata)
  }

  sm = summary(m)
  capture.output(sm, file = paste0(tag, "_summary.txt"))

  # Wald chi-square tests (type II)
  q = tryCatch(car::Anova(m), error = function(e) paste("Anova failed:", conditionMessage(e)))
  capture.output(q, file = paste0(tag, "_anova.txt"))

  # all fixed effects, Wald p-values
  s = sm$coefficients
  coefs = data.table(metabolic_gene = g, trait = ph, model = model, term = rownames(s), as.data.table(s))
  setnames(coefs, c("Estimate", "Std. Error", "t value"), c("beta", "se", "t"))
  coefs[, p := 2 * pnorm(-abs(t))]
  fwrite(coefs, paste0(tag, "_coefs.tsv"), sep = "\t")

  # diagnostics
  r = residuals(m)
  pdf(paste0(tag, "_diagnostics.pdf"))
  qqnorm(r, main = sprintf("%s %s %s", g, ph, model))
  qqline(r)
  hist(r, breaks = 30, main = "Residuals", xlab = "")
  plot(fitted(m), r, pch = 16, cex = 0.4, xlab = "Fitted", ylab = "Residual")
  abline(h = 0, lty = 2)
  dev.off()

  # archaic dosage row for the combined table
  vc = as.data.frame(VarCorr(m))
  data.table(metabolic_gene = g, trait = ph, model = model, n = nobs(m),
             beta = s["ag", "Estimate"],
             se = s["ag", "Std. Error"],
             p = 2 * pnorm(-abs(s["ag", "t value"])),
             var_grm = vc$vcov[vc$grp == "ID"],
             var_res = vc$vcov[vc$grp == "Residual"],
             singular = isSingular(m))
}

res = rbind(fit("age + sex + BMI_INT", "M1_unadjusted"),
            fit("age + sex + BMI_INT + AMR", "M2_ancestry_adj"))

fwrite(res, file.path(outdir, sprintf("%s_%s.tsv", g, ph)), sep = "\t")
cat("finished\n")
