### Written by Valeria Anorve-Garibay
# Supplementary Table 2: candidate regions for adaptive introgression (SI 8.3, SI 8.4)
# Formats the table from 03 (ancestry backgrounds from candidates/07, U20 within each region and archaic allele frequencies)

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
SEL = file.path(BASE, "output/selection")
TABLES = file.path(THESIS, "tables")

GROUPS = c("MXB_WGS", "MXB", "MXL", "EAS", "EUR")
GROUP_LABELS = c(MXB_WGS = "MXB-WGS", MXB = "MXB", MXL = "MXL", EAS = "EAS", EUR = "EUR")

da = fread(file.path(SEL, "SuppTable2_AI_candidate_regions.txt"))
nrow(da) # 109

# by chromosome and position
da[, c("chrom", "region_start") := tstrsplit(genomic_region, "[:-]", keep = 1:2)]
da = da[order(as.integer(sub("chr", "", chrom)), as.integer(region_start))]

# mean (min-max)
fmt_rng = function(m, lo, hi, d = 2) {
  sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), m, lo, hi)
}

supp2 = da[, .(
  `Genomic region (GRCh38)` = genomic_region,
  `Overlapping genes` = gsub(";", "/", genes),
  `U20: Neanderthal-specific` = n_uniq,
  `U20: Denisovan-specific` = d_uniq,
  `U20: shared` = shared,
  `Introgressed haplotypes (JA-Net): mean (min–max)` = fmt_rng(average_prop, min_prop, max_prop),
  `Introgressed haplotypes on AFR background` = round(prop_AFR_introgressed, 2),
  `Introgressed haplotypes on EUR background` = round(prop_EUR_introgressed, 2),
  `Introgressed haplotypes on AMR background` = round(prop_AMR_introgressed, 2),
  `Non-introgressed haplotypes on AFR background` = round(prop_AFR_not_introgressed, 2),
  `Non-introgressed haplotypes on EUR background` = round(prop_EUR_not_introgressed, 2),
  `Non-introgressed haplotypes on AMR background` = round(prop_AMR_not_introgressed, 2),
  `Archaic SNPs (n) for allele frequencies` = n_snps
)]
for (g in GROUPS) {
  col = paste0("Archaic allele frequency in ", GROUP_LABELS[g], ": median (min–max)")
  supp2[, (col) := fmt_rng(da[[paste0("archaic_freq_median_", g)]], da[[paste0("archaic_freq_min_", g)]], da[[paste0("archaic_freq_max_", g)]])]
}

fwrite(supp2, file.path(TABLES, "Supplementary_Table_2.csv"))

caption = paste(
  "Supplementary Table 2. Candidate regions for adaptive introgression in MXB.",
  sprintf("Each row is one of %d candidate regions overlapping RefSeq genes.", nrow(supp2)),
  "Regions combine candidate 40 kb windows that are adjacent, overlapping or overlap the same gene.",
  "Only regions with JA-Net support are included (SI 8.3). Regions are listed by chromosome and position (GRCh38).",
  "U20 is the number of archaic alleles at <1% frequency in Africans and >20% frequency in MXB, computed within the boundaries of each region.",
  "It is split into Neanderthal-specific, Denisovan-specific and shared alleles.",
  "Introgressed haplotypes is the proportion of MXB haplotypes inferred as introgressed by JA-Net.",
  "We report the mean across JA-Net subwindows with ≥10% introgressed haplotypes, with the range in parentheses.",
  "Ancestry backgrounds give the proportion of introgressed and non-introgressed haplotypes on AFR, EUR or AMR backgrounds, averaged across the same subwindows.",
  "Archaic allele frequencies are computed across all archaic SNPs in each region that were genotyped in all five groups (n shown), not only the U20 alleles.",
  "We report the median, with the range in parentheses (SI 8.4).",
  "MXB-WGS includes 50 MXB individuals with >95% AMR ancestries. MXB includes the remaining MXB individuals (68% AMR ancestries on average).",
  "MXL (49% AMR ancestries on average), East Asian (EAS) and European (EUR) individuals are from 1KGP."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 2")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp2), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 150)
writeData(wb, 1, supp2, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
anc_cols = grep("haplotypes on", names(supp2))
addStyle(wb, 1, createStyle(numFmt = "0.00"), rows = 4:(nrow(supp2) + 3), cols = anc_cols, gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:ncol(supp2), widths = 18)
setColWidths(wb, 1, cols = 2, widths = 30)
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_2.xlsx"), overwrite = TRUE)
