### Written by Valeria Anorve-Garibay
# Table 1: archaic allele frequencies at the 16 Neanderthal-specific TPCN2 SNPs (SI 10.2, SI 10.3)
# Same inputs as SuppTable6.R, ancient individuals pooled by geographic area (Americas)
# 95% CI with the exact binomial method (Clopper-Pearson)

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
TABLES = file.path(THESIS, "tables")
ARCHAIC = file.path(BASE, "output/tpcn2/TPCN2_MXB_28452_archaic_haplotype_table.txt") # copied from the cluster
PRESENT = file.path(BASE, "output/tpcn2/TPCN2_neanderthal_snps_archaic_freq.txt") # copied from the cluster
ANCIENT = file.path(OUT, "TPCN2_neanderthal_snps_ancient_GT.txt") # copied from the cluster
HG19 = file.path(OUT, "TPCN2_neanderthal_snps_hg19.txt") # from 01.IdentifyArchaicSNPs.R
AFR = file.path(OUT, "TPCN2_archaic_snps.txt") # from 01.IdentifyArchaicSNPs.R

snps = fread(HG19)
afr = fread(AFR)
arch = fread(ARCHAIC)
present = fread(PRESENT)
gt = fread(ANCIENT)
meta = fread(file.path(TABLES, "Supplementary_Table_7.csv"))

# ancient archaic allele frequency in the Americas
setnames(gt, "POS", "POS_hg19")
gt = merge(snps[, .(POS, POS_hg19)], gt[, -1], by = "POS_hg19") # first column is CHROM
long = melt(gt, id.vars = c("POS_hg19", "POS", "REF", "ALT"), variable.name = "ID", value.name = "GT")
long[, ID := as.character(ID)]
long = merge(long, meta[, .(ID = as.character(`Used ID`), `Macro Area`)], by = "ID")
long = long[`Macro Area` == "America"]
uniqueN(long$ID) # 41
long[, `:=`(a1 = as.numeric(substr(GT, 1, 1)), a2 = as.numeric(substr(GT, 3, 3)))]
anc = long[, .(AC = sum(a1, a2, na.rm = TRUE), AN = sum(!is.na(a1)) + sum(!is.na(a2))), by = POS]
anc[, ancient := sapply(seq_len(.N), function(i) {
  ci = binom.test(AC[i], AN[i])$conf.int
  sprintf("%.2f (%.2f-%.2f)", AC[i] / AN[i], ci[1], ci[2])
})]

# archaic genotypes as alleles
d = merge(snps[, .(POS, REF, ALT, archaic_allele)], arch[, .(POS, Altai, Denisova, Chagyrskaya, Vindija)], by = "POS")
for (g in c("Altai", "Denisova", "Chagyrskaya", "Vindija")) {
  d[, (g) := fifelse(get(g) == "./.", "./.", paste(fifelse(substr(get(g), 1, 1) == "1", ALT, REF), fifelse(substr(get(g), 3, 3) == "1", ALT, REF), sep = "/"))]
}

d = merge(d, afr[, .(POS, archaic_freq_afr = round(archaic_freq_afr, 4))], by = "POS")
d = merge(d, anc[, .(POS, ancient)], by = "POS")
d = merge(d, present[, .(POS, HGDP_Indigenous, MXB, MXL, PEL, CLM, PUR)], by = "POS")
d = d[order(POS)]
nrow(d) # 16

table1 = d[, .(
  `Position (GRCh38)` = paste0(POS, " ", REF, "→", archaic_allele),
  `Altai N.` = Altai,
  `Den.` = Denisova,
  `Chag. N.` = Chagyrskaya,
  `Vind. N.` = Vindija,
  AFR = archaic_freq_afr,
  `Ancient AMR (95% CI)` = ancient,
  `AMR (HGDP)` = HGDP_Indigenous,
  MXB = MXB,
  MXL = MXL,
  PEL = PEL,
  CLM = CLM,
  PUR = PUR
)]
table1

fwrite(table1, file.path(TABLES, "Table_1.csv"))
