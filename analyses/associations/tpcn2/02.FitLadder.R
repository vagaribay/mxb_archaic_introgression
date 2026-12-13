#!/usr/bin/env Rscript
### Written by Valeria Anorve-Garibay
# TPCN2 carrier status and total cholesterol within AMR/AMR local ancestry, one model per task (SI 9.4)
# All models include the GRM random effect (1|ID) and use the same individuals (01.TPCN2LadderInput.R)
# Fitted by REML, the default, as in 07.FitLMM.R
# 1 Baseline: carrier + sex + age + BMI
# 2 Geography: + altitude + state + (1|locality)
# 3 Sociocultural: + Indigenous language + rural/urban residence
# usage: Rscript 02.FitLadder.R <task 1-3> <tpcn2_amr_ladder_input.rds> <grm.rds> <output_dir>
# output per model in <output_dir>/full/<model>*:
# .RData (model), _data.rds (data used), _formula.txt, _summary.txt, _coefs.tsv (all fixed effects, Wald p),
# _anova.txt and _anova.tsv (car::Anova type II, one test per term, e.g. state), _varcomp.tsv (GRM, locality, residual),
# _fit.tsv (n, localities, singular, convergence messages), _diagnostics.pdf

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(lme4)
  library(lme4qtl)
  library(car)
})

args = commandArgs(trailingOnly = TRUE)
task = as.integer(args[1])
infile = args[2]
grmfile = args[3]
outdir = args[4]
dir.create(file.path(outdir, "full"), showWarnings = FALSE, recursive = TRUE)

tp_amr = readRDS(infile)
grm_full = readRDS(grmfile)
tp_amr = tp_amr[ID %in% rownames(grm_full)]
tp_amr[, locality_id := droplevels(locality_id)]
K = grm_full[tp_amr$ID, tp_amr$ID]
rm(grm_full)
invisible(gc())

# the three models
base = "carrier + sex + age + BMI_INT"
geo = paste(base, "altitude_km + state_name + (1 | locality_id)", sep = " + ")
social = paste(geo, "lang + living", sep = " + ")
specs = data.table(step = 1:3,
                   model = c("Baseline", "+ Geography", "+ Sociocultural"),
                   mkey = c("baseline", "geography", "sociocultural"),
                   rhs = c(base, geo, social))

s = specs[step == task]
fstr = paste("Cholesterol_INT ~", s$rhs, "+ (1 | ID)")
cat("task", task, ":", s$model, "\n", fstr, "\n")
cat("n =", nrow(tp_amr), "| localities =", uniqueN(tp_amr$locality_id), "\n")
print(tp_amr[, .N, by = carrier])

# reuse a model saved by an earlier run of this same task (only within one output_dir)
tag = file.path(outdir, "full", sprintf("step%d_%s", s$step, s$mkey))
rdata = paste0(tag, ".RData")
if (file.exists(rdata)) {
  load(rdata)
  stopifnot(nobs(m) == nrow(tp_amr))
  cat("loaded", rdata, "\n")
} else {
  t0 = Sys.time()
  m = relmatLmer(as.formula(fstr), data = tp_amr, relmat = list(ID = K))
  cat("done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  save(m, file = rdata)
}

id = data.table(step = s$step, model = s$model)

# data and formula to refit: relmatLmer(formula, data, relmat = list(ID = grm[ID, ID]))
saveRDS(tp_amr, paste0(tag, "_data.rds"))
writeLines(fstr, paste0(tag, "_formula.txt"))
capture.output(summary(m), file = paste0(tag, "_summary.txt"))

# all fixed effects, Wald p-values
co = summary(m)$coefficients
coefs = cbind(id, data.table(term = rownames(co), beta = co[, "Estimate"], se = co[, "Std. Error"], t = co[, "t value"]))
coefs[, p := 2 * pnorm(-abs(t))]
fwrite(coefs, paste0(tag, "_coefs.tsv"), sep = "\t")

# Wald chi-square test per term (type II)
an = tryCatch(car::Anova(m), error = function(e) NULL)
if (!is.null(an)) {
  capture.output(an, file = paste0(tag, "_anova.txt"))
  an = cbind(id, data.table(term = rownames(an), chisq = an[, "Chisq"], df = an[, "Df"], p = an[, "Pr(>Chisq)"]))
  fwrite(an, paste0(tag, "_anova.tsv"), sep = "\t")
}

# variance components
vc = as.data.frame(VarCorr(m))
varcomp = cbind(id, data.table(component = vc$grp, variance = vc$vcov, sd = vc$sdcor))
varcomp[, prop := variance / sum(variance)]
fwrite(varcomp, paste0(tag, "_varcomp.tsv"), sep = "\t")

# fit statistics
ng = ngrps(m)
fitstats = cbind(id, data.table(
  formula = fstr, n = nobs(m),
  n_localities = if ("locality_id" %in% names(ng)) ng[["locality_id"]] else NA_integer_,
  singular = isSingular(m),
  conv_messages = paste(c(m@optinfo$conv$lme4$messages, m@optinfo$message), collapse = " | ")))
fwrite(fitstats, paste0(tag, "_fit.tsv"), sep = "\t")

# diagnostics
r = residuals(m)
pdf(paste0(tag, "_diagnostics.pdf"))
qqnorm(r, main = s$model)
qqline(r)
hist(r, breaks = 30, main = "Residuals", xlab = "")
plot(fitted(m), r, pch = 16, cex = 0.4, xlab = "Fitted", ylab = "Residual")
abline(h = 0, lty = 2)
dev.off()

print(coefs[term == "carrier1"])
cat("finished\n")
