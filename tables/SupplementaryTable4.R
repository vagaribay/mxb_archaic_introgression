### Written by Valeria Anorve-Garibay
# Supplementary Table 4: associations between archaic dosage and metabolic traits (SI 9.3)
# Model 1 (age, sex and BMI) and Model 2 (also AMR ancestries) from 07.FitLMM.R and 09.CombineResults.R
# One row per candidate region, trait and model, ordered by chromosome and position, then trait and model

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
TABLES = file.path(THESIS, "tables")

traits = c(Cholesterol_INT = "Total cholesterol", HDL_INT = "HDL cholesterol", LDL_INT = "LDL cholesterol",
           Triglycerides_INT = "Triglycerides", Glucose_INT = "Glucose")
models = c(M1_unadjusted = "Model 1 (age, sex, BMI)", M2_ancestry_adj = "Model 2 (age, sex, BMI, AMR ancestries)")

res = fread(file.path(OUT, "assoc_results_grm.txt"))
dosage = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))
reg = unique(dosage[, .(metabolic_gene, genomic_region, selected_subwindow)])
reg[, `:=`(chr = as.integer(sub("chr(\\d+):.*", "\\1", genomic_region)), start = as.numeric(sub(".*:(\\d+)-.*", "\\1", genomic_region)))]

da = merge(res, reg, by = "metabolic_gene")
da[, `:=`(trait = factor(trait, levels = names(traits)), model = factor(model, levels = names(models)))]
setorder(da, chr, start, trait, model)

supp4 = da[, .(
  `Genomic region (GRCh38)` = genomic_region,
  `Selected JA-Net subwindow (GRCh38)` = selected_subwindow,
  `Metabolic gene` = metabolic_gene,
  `Trait` = traits[as.character(trait)],
  `Model (covariates)` = models[as.character(model)],
  `Individuals (n)` = n,
  `β` = round(beta, 3),
  `SE` = round(se, 3),
  `P` = signif(p, 3),
  `Bonferroni-corrected P` = signif(pmin(p_bonf, 1), 3)
)]
supp4 # 60 rows

fwrite(supp4, file.path(TABLES, "Supplementary_Table_4.csv"))

caption = paste(
  "Supplementary Table 4. Associations between archaic dosage at candidate regions for adaptive introgression and metabolic traits in MXB.",
  "Each row is a linear mixed-effects model of one metabolic trait on archaic dosage at one candidate region (SI 9.3).",
  "Archaic dosage is the number of archaic haplotypes (0, 1 or 2) an individual carries at the region.",
  "The selected JA-Net subwindow is the subwindow used to define archaic dosage (SI 9.2).",
  "Traits were inverse normal transformed before analysis.",
  "Model 1 adjusts for age, sex and BMI. Model 2 also adjusts for AMR ancestries.",
  "Both models include a random effect with covariance proportional to a genetic relationship matrix (GRM).",
  "P values for archaic dosage are from Wald tests.",
  "Rows are ordered by chromosome and position of the candidate region, then by trait and model.",
  "β and SE give the change in the transformed trait per additional archaic haplotype.",
  "Bonferroni correction was applied separately across the 30 tests in each model (six candidate regions × five traits), and corrected P values are capped at 1.",
  "n is the number of individuals included in each test."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 4")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp4), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 110)
writeData(wb, 1, supp4, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
addStyle(wb, 1, createStyle(numFmt = "0.000"), rows = 4:(nrow(supp4) + 3), cols = which(names(supp4) %in% c("β", "SE")), gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:ncol(supp4), widths = c(26, 26, 14, 18, 34, 12, 10, 10, 12, 14))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_4.xlsx"), overwrite = TRUE)
