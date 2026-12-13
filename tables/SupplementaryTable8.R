### Written by Valeria Anorve-Garibay
# Supplementary Table 8: archaic allele frequency at the 16 Neanderthal-specific TPCN2 SNPs in each ancient individual (SI 10.3)
# Genotypes from tpcn2/archaic_allele_frequencies/04.AncientGenotypes.sh (hg19), reported in hg38
# The Neanderthal allele is the ALT at all 16 SNPs

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
TABLES = file.path(THESIS, "tables")

gt = fread(file.path(OUT, "TPCN2_neanderthal_snps_ancient_GT.txt"))
pos = fread(file.path(OUT, "TPCN2_neanderthal_snps_hg19.txt")) # from 01.IdentifyArchaicSNPs.R
meta = fread(file.path(TABLES, "Supplementary_Table_7.csv"))

# hg19 to hg38 positions
setnames(gt, "POS", "POS_hg19")
gt = merge(pos[, .(POS, POS_hg19)], gt[, -1], by = "POS_hg19") # first column is CHROM
nrow(gt) # 16

# archaic allele frequency per individual: 0, 0.5 or 1
long = melt(gt, id.vars = c("POS_hg19", "POS", "REF", "ALT"), variable.name = "ID", value.name = "GT")
long[, freq := (as.numeric(substr(GT, 1, 1)) + as.numeric(substr(GT, 3, 3))) / 2]
wide = dcast(long, ID ~ POS, value.var = "freq")
wide[, ID := as.character(ID)]

# same individuals and order as Supplementary Table 7
meta = meta[, .(ID = as.character(`Used ID`), `Macro area` = `Macro Area`, Region, Country)]
supp8 = merge(meta, wide, by = "ID")[match(meta$ID, ID)]
nrow(supp8) # 45

fwrite(supp8, file.path(TABLES, "Supplementary_Table_8.csv"))

caption = paste(
  "Supplementary Table 8. Archaic allele frequency at the 16 Neanderthal-specific TPCN2 SNPs in each ancient individual.",
  "Each row is one of the 45 ancient individuals described in Supplementary Table 7.",
  "Columns 69053358 to 69112484 are the SNP positions in GRCh38.",
  "Values are the frequency of the archaic allele in that individual: 0 for no copies, 0.5 for one copy, and 1 for two copies."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 8")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp8), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 60)
writeData(wb, 1, supp8, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", halign = "center"))
setColWidths(wb, 1, cols = 1:ncol(supp8), widths = c(14, 12, 16, 12, rep(10, ncol(supp8) - 4)))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_8.xlsx"), overwrite = TRUE)
