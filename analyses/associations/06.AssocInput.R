### Written by Valeria Anorve-Garibay
# Input for the linear mixed-effects models of archaic dosage and metabolic traits (SI 9.3)
# Archaic dosage, covariates and phenotypes from 04.ArchaicDosage.R
# GRM from the MXB GWAS (ref. 2): GENESIS kinship from PC-AiR (4 PCs, KING threshold 0.044) and PC-Relate
# The GRM uses SAMPLE_ID, relabeled here to the MXB names

library(data.table)
library(Matrix)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/association")
META = file.path(BASE, "data/MX_PopData_RegionsMapData.txt")
GRM = "/Users/valeriaanorve-garibay/Downloads/mxb_grm.4pcs.pcair_kinobj_divobj_kinthres0.044"

PHENO = c("LDL_INT", "HDL_INT", "Cholesterol_INT", "Triglycerides_INT", "Glucose_INT")

dat = fread(file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"))
meta = fread(META)[, .(name, SAMPLE_ID = as.character(SAMPLE_ID))]
dat = merge(dat, meta, by = "name", all.x = TRUE)

# GRM (object grm)
load(GRM)
dim(grm) # full MXB
range(diag(grm))

# the GRM uses SAMPLE_ID
head(rownames(grm))
mean(rownames(grm) %in% dat$SAMPLE_ID) # ~1

# name <-> SAMPLE_ID is one-to-one
map = unique(dat[!is.na(SAMPLE_ID), .(SAMPLE_ID, name)])
map[, any(duplicated(SAMPLE_ID))] # FALSE
map[, any(duplicated(name))] # FALSE

# GRM rows and columns relabeled to name
keep = rownames(grm) %in% map$SAMPLE_ID
grm = grm[keep, keep]
rownames(grm) = colnames(grm) = map$name[match(rownames(grm), map$SAMPLE_ID)]

# one row per individual and region, regions ordered by position
assoc = dat[, c("name", "metabolic_gene", "genomic_region", "ag", "age", "sex", "BMI_INT", "AMR", PHENO), with = FALSE]
reg = unique(assoc[, .(genomic_region, metabolic_gene)])
reg[, `:=`(chr = as.integer(sub("chr(\\d+):.*", "\\1", genomic_region)), start = as.numeric(sub(".*:(\\d+)-.*", "\\1", genomic_region)))]
setorder(reg, chr, start)
assoc[, metabolic_gene := factor(metabolic_gene, levels = reg$metabolic_gene)]
assoc[, genomic_region := NULL]
assoc[, ID := name]

# individuals in the GRM
ids = intersect(unique(assoc$ID), rownames(grm))
grm = grm[ids, ids]
assoc = assoc[ID %in% ids]

dim(grm)
assoc[, anyDuplicated(ID), by = metabolic_gene] # all 0
assoc[, .N, by = metabolic_gene]

saveRDS(assoc, file.path(OUT, "assoc_input.rds"))
saveRDS(grm, file.path(OUT, "grm.rds"))
