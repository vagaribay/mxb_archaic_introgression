### Written by Valeria Anorve-Garibay
# Supplementary Table 6: archaic allele frequencies at the 16 Neanderthal-specific TPCN2 SNPs in ancient and present-day individuals (SI 10.2, SI 10.3)
# Archaic genotypes from tpcn2/archaic_allele_frequencies/02.ArchaicHaplotypeTable.py
# Present-day frequencies from tpcn2/archaic_allele_frequencies/03.ArchaicAlleleFrequencies.py
# Ancient genotypes from tpcn2/archaic_allele_frequencies/04.AncientGenotypes.sh (hg19, the Neanderthal allele is the ALT)
# 95% CI with the exact binomial method (Clopper-Pearson)

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
TABLES = file.path(THESIS, "tables")
ARCHAIC = file.path(BASE, "output/tpcn2/TPCN2_MXB_28452_archaic_haplotype_table.txt") 
PRESENT = file.path(BASE, "output/tpcn2/TPCN2_neanderthal_snps_archaic_freq.txt") 
ANCIENT = file.path(OUT, "TPCN2_neanderthal_snps_ancient_GT.txt") # copied from the cluster
HG19 = file.path(OUT, "TPCN2_neanderthal_snps_hg19.txt")

snps = fread(HG19)
arch = fread(ARCHAIC)
present = fread(PRESENT)
gt = fread(ANCIENT)
meta = fread(file.path(TABLES, "Supplementary_Table_7.csv"))

# ancient archaic allele frequencies by region
setnames(gt, "POS", "POS_hg19")
gt = merge(snps[, .(POS, POS_hg19)], gt[, -1], by = "POS_hg19") # first column is CHROM
long = melt(gt, id.vars = c("POS_hg19", "POS", "REF", "ALT"), variable.name = "ID", value.name = "GT")
long[, ID := as.character(ID)]
long = merge(long, meta[, .(ID = as.character(`Used ID`), Region)], by = "ID")
long[, `:=`(a1 = as.numeric(substr(GT, 1, 1)), a2 = as.numeric(substr(GT, 3, 3)))]
anc = long[, .(AC = sum(a1, a2, na.rm = TRUE), AN = sum(!is.na(a1)) + sum(!is.na(a2))), by = .(POS, Region)]
anc[, AF := AC / AN]
anc[, CI := sapply(seq_len(.N), function(i) paste(sprintf("%.3f", binom.test(AC[i], AN[i])$conf.int), collapse = "-"))]
anc[, value := fifelse(Region == "NorthEastAsia", sprintf("%.3f", AF), sprintf("%.3f (%s)", AF, CI))]
anc = dcast(anc, POS ~ Region, value.var = "value")

# one row per SNP
supp6 = merge(snps[, .(CHROM, POS, REF, ALT, archaic_allele)], arch[, .(POS, Altai, Denisova, Chagyrskaya, Vindija)], by = "POS")
supp6 = merge(supp6, anc, by = "POS")
supp6 = merge(supp6, present[, !c("CHROM", "REF", "ALT")], by = "POS")
supp6 = supp6[order(POS)]
nrow(supp6) # 16

supp6 = supp6[, .(
  CHROM = CHROM,
  `POS (GRCh38)` = POS,
  REF = REF,
  ALT = ALT,
  `Archaic allele` = archaic_allele,
  `Altai N.` = Altai,
  `Den.` = Denisova,
  `Chag. N.` = Chagyrskaya,
  `Vind. N.` = Vindija,
  AFR = AFR,
  `Ancient Asia` = NorthEastAsia,
  `Ancient AMR North (95% CI)` = NorthAmerica,
  `Ancient AMR Central (95% CI)` = CentralAmerica,
  `Ancient AMR South (95% CI)` = SouthAmerica,
  `Indigenous AMR North (Pima+Maya)` = HGDP_North,
  `Indigenous AMR South (Karitiana+Surui)` = HGDP_South,
  MXB = MXB,
  `MXB-WGS` = MXB_WGS,
  MXL = MXL,
  PEL = PEL,
  CLM = CLM,
  PUR = PUR,
  EAS = EAS,
  EUR = EUR
)]

fwrite(supp6, file.path(TABLES, "Supplementary_Table_6.csv"))

caption = paste(
  "Supplementary Table 6. Archaic allele frequencies at the 16 Neanderthal-specific TPCN2 SNPs in ancient and present-day individuals.",
  "Each row is one SNP. Positions are in GRCh38.",
  "Genotypes of the four high-coverage archaic genomes: Altai N., Altai Neanderthal; Den., Denisova; Chag. N., Chagyrskaya Neanderthal; Vind. N., Vindija Neanderthal. ./., no genotype call.",
  "Values are the frequency of the archaic allele.",
  "AFR, EAS, EUR, MXL, PEL, CLM and PUR are from 1KGP.",
  "Indigenous AMR North pools the Pima and Maya, and Indigenous AMR South pools the Karitiana and Surui from HGDP.",
  "MXB includes all 5,833 MXB individuals (MXB-imputed), and MXB-WGS the 50 whole-genome sequenced individuals.",
  "Ancient individuals are pooled by region as in Supplementary Table 7: Asia (NorthEastAsia, n = 4), AMR North (NorthAmerica, n = 25), AMR Central (CentralAmerica, n = 4), and AMR South (SouthAmerica, n = 12).",
  "95% confidence intervals were calculated with the exact binomial method (Clopper-Pearson)."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 6")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp6), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 110)
writeData(wb, 1, supp6, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
addStyle(wb, 1, createStyle(halign = "center"), rows = 4:(nrow(supp6) + 3), cols = 2:ncol(supp6), gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:ncol(supp6), widths = c(8, 12, 6, 6, 9, 8, 8, 8, 8, 8, 10, 22, 22, 22, 14, 14, 8, 8, 8, 8, 8, 8, 8, 8))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_6.xlsx"), overwrite = TRUE)
