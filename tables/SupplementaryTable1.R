### Written by Valeria Anorve-Garibay
# Supplementary Table 1: diploid continental ancestry backgrounds and archaic ancestry within them (SI 7.3)
# From 01.AncestryPairs.py: all MXB (ancestry_pairs_MXB.txt) and northern and southern Mexico (ancestry_pairs_north_south.txt)
# Bonferroni correction across the 6 diploid ancestry backgrounds within each region (same as Fig. 2c and Supp. Fig. 14)

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/ancestry_heterozygosity")
TABLES = file.path(THESIS, "tables")

pair_order = c("AMR/AMR", "EUR/AMR", "AFR/AMR", "EUR/EUR", "AFR/EUR", "AFR/AFR")

mxb = fread(file.path(OUT, "ancestry_pairs_MXB.txt"))
mxb[, group := "All MXB"]
ns = fread(file.path(OUT, "ancestry_pairs_north_south.txt"))
unique(ns$group) # north and south labels
ns[, group := fifelse(tolower(group) %like% "north", "North", "South")]
da = rbind(mxb, ns, fill = TRUE)

# Bonferroni within each region
da[, `:=`(p_cont_bonf = p.adjust(p_cont, "bonferroni"), p_arc_bonf = p.adjust(p_arc, "bonferroni")), by = group]

da[, pair := factor(paste0(anc1_label, "/", anc2_label), levels = pair_order)]
da[, group := factor(group, levels = c("All MXB", "North", "South"))]
da = da[order(group, pair)]

supp1 = da[, .(
  `Region` = as.character(group),
  `Diploid ancestry background` = as.character(pair),
  `Genome in background: observed (%)` = round(prop_cont * 100, 2),
  `Genome in background: expected (%)` = round(mean_cont * 100, 2),
  `Genome in background: SD (%)` = round(sd_cont * 100, 2),
  `Genome in background: z` = round(z_cont, 2),
  `Genome in background: P` = signif(p_cont, 3),
  `Genome in background: P (Bonferroni)` = signif(p_cont_bonf, 3),
  `Archaic within background: observed (%)` = round(obs_intro_by_pair * 100, 2),
  `Archaic within background: expected (%)` = round(mean_arc * 100, 2),
  `Archaic within background: SD (%)` = round(sd_arc * 100, 2),
  `Archaic within background: z` = round(z_arc, 2),
  `Archaic within background: P` = signif(p_arc, 3),
  `Archaic within background: P (Bonferroni)` = signif(p_arc_bonf, 3)
)]
supp1

fwrite(supp1, file.path(TABLES, "Supplementary_Table_1.csv"))

caption = paste(
  "Supplementary Table 1. Diploid continental ancestry backgrounds and archaic ancestry within them.",
  "Observed proportions are compared with expectations under a null model for all MXB, northern Mexico and southern Mexico (SI 7.3).",
  "AFR, African; EUR, European; AMR, Indigenous American.",
  "Diploid ancestry backgrounds are from JA-Net joint ancestry calls (SI 7.2.2).",
  "Genome in background is the proportion of the genome in each diploid ancestry background.",
  "Archaic within background is the proportion of windows in each background in which at least one haplotype is inferred as archaic.",
  "Expected values and SD are the mean and standard deviation across null replicates.",
  "Each replicate pairs haploid ancestries at random, given the genome-wide ancestry proportions of each region (SI 7.3).",
  "z = (observed − expected) / SD. P values are two-sided, from the standard normal.",
  "Bonferroni P values are corrected for the six diploid ancestry backgrounds tested within each region.",
  "All MXB includes 5,783 individuals.",
  "North includes Baja California, Baja California Sur, Sonora, Chihuahua, Coahuila, Nuevo León, Tamaulipas, Sinaloa and Durango (n = 1,277).",
  "South includes Veracruz, Guerrero, Puebla, Oaxaca, Tabasco, Chiapas, Campeche, Yucatán and Quintana Roo (n = 2,005)."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 1")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp1), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 150)
writeData(wb, 1, supp1, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
num_cols = grep("%|: z", names(supp1))
addStyle(wb, 1, createStyle(numFmt = "0.00"), rows = 4:(nrow(supp1) + 3), cols = num_cols, gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:ncol(supp1), widths = 18)
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_1.xlsx"), overwrite = TRUE)
