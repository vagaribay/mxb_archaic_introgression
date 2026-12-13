### Written by Valeria Anorve-Garibay
# Supplementary Table 5: positions in the TPCN2 candidate region where one MXB-WGS individual homozygous for the archaic haplotype carries at least one non-reference allele (SI 10.1)
# From tpcn2/archaic_allele_frequencies/02.ArchaicHaplotypeTable.py
# Archaic SNPs (SI 4.3) in bold

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
IN = file.path(BASE, "output/tpcn2/TPCN2_MXB_28452_archaic_haplotype_table.txt") # copied from the cluster
TABLES = file.path(THESIS, "tables")

IND = "MXB_28452"

da = fread(IN)
da = da[order(POS)]

supp5 = da[, .(
  `Position (GRCh38)` = paste0("chr11:", POS),
  `REF` = REF,
  `ALT` = ALT,
  `MXB_28452 genotype` = get(paste(IND, "genotype")),
  `ALT frequency in AFR` = `ALT frequency in AFR (1KGP)`,
  `Altai N.` = Altai,
  `Den.` = Denisova,
  `Chag. N.` = Chagyrskaya,
  `Vind. N.` = Vindija,
  `Archaic SNP` = fifelse(`Archaic SNP`, "Yes", "No"),
  `Absent or rare in AFR, not archaic SNP` = fifelse(`Absent or rare in AFR, not archaic SNP`, "Yes", "No")
)]

# SI 10.1: 76 positions, 17 archaic SNPs, 21 additional alleles absent or rare in Africans
nrow(supp5)
supp5[, .N, by = .(`Archaic SNP`, `Absent or rare in AFR, not archaic SNP`)]

fwrite(supp5, file.path(TABLES, "Supplementary_Table_5.csv"))

caption = paste(
  "Supplementary Table 5. Archaic haplotype at TPCN2 in one MXB-WGS individual homozygous for it.",
  "Each row is a position in the TPCN2 candidate region for adaptive introgression (chr11:69,040,001-69,120,000, GRCh38) where MXB_28452 carries at least one non-reference allele (SI 10.1).",
  "MXB_28452 was selected at random among the MXB-WGS individuals homozygous for the archaic allele at all 16 Neanderthal-specific SNPs.",
  "ALT frequency in AFR is the frequency of the non-reference allele in African individuals from 1KGP.",
  "Genotypes of the four high-coverage archaic genomes: Altai N., Altai Neanderthal; Den., Denisova; Chag. N., Chagyrskaya Neanderthal; Vind. N., Vindija Neanderthal. ./., no genotype call.",
  "Archaic SNPs (SI 4.3) are shown in bold.",
  "Absent or rare in AFR, not archaic SNP: non-reference alleles with frequency < 1% in African individuals that are not archaic SNPs."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 5")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp5), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 110)
writeData(wb, 1, supp5, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
addStyle(wb, 1, createStyle(halign = "center"), rows = 4:(nrow(supp5) + 3), cols = 2:ncol(supp5), gridExpand = TRUE)
addStyle(wb, 1, createStyle(numFmt = "0.0000", halign = "center"), rows = 4:(nrow(supp5) + 3), cols = which(names(supp5) == "ALT frequency in AFR"), gridExpand = TRUE)

# archaic SNPs in bold
arch_rows = which(supp5$`Archaic SNP` == "Yes") + 3
addStyle(wb, 1, createStyle(textDecoration = "bold"), rows = arch_rows, cols = 1:ncol(supp5), gridExpand = TRUE, stack = TRUE)

setColWidths(wb, 1, cols = 1:ncol(supp5), widths = c(18, 8, 8, 14, 14, 10, 10, 10, 10, 10, 18))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_5.xlsx"), overwrite = TRUE)
