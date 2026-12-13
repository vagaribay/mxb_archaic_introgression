### Written by Valeria Anorve-Garibay
# Supplementary Table 7: metadata of the ancient individuals (SI 10.3)
# 41 pre-European contact individuals from the Americas and four ancient individuals from Northeast Asia

library(data.table)
library(readxl)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
META = file.path(BASE, "data/METADATA_VALERIA_01-12-2026.xlsx")
TABLES = file.path(THESIS, "tables")

supp7 = as.data.table(read_excel(META))
supp7 = supp7[!is.na(`Used ID`)] # empty rows at the end of the file

# 45 individuals: NorthAmerica 25, CentralAmerica 4, SouthAmerica 12, NorthEastAsia 4
nrow(supp7)
supp7[, .N, by = .(`Macro Area`, Region)]

fwrite(supp7, file.path(TABLES, "Supplementary_Table_7.csv"))

caption = paste(
  "Supplementary Table 7. Ancient individuals used in this study (n = 45). Each row is one individual.",
  "Used ID is the identifier used throughout this study, and Alias/Other ID gives the identifier used in the original publication.",
  "Post-processing coverage is the mean coverage after processing, before imputation.",
  "Dates are given as the mean and standard deviation in years before present (BP, before 1950 CE), and as calibrated dates in calBCE/CE with their error, calibrated against IntCal20, SHCal20, or Marine20.",
  "Latitude, longitude, site, state, and country give the sampling location.",
  "Region and Macro Area are the groupings used in Supplementary Table 6: NorthAmerica (n = 25), CentralAmerica (n = 4), SouthAmerica (n = 12), and NorthEastAsia (n = 4), within the macro areas America (n = 41) and Asia (n = 4).",
  "Study and DOI give the original publication for each individual.",
  "Genotypes were imputed as described in SI 10.3."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 7")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp7), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 110)
writeData(wb, 1, supp7, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
setColWidths(wb, 1, cols = 1:ncol(supp7), widths = c(14, 14, 12, 14, 12, 14, 14, 11, 11, 28, 24, 12, 16, 10, 28, 40))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_7.xlsx"), overwrite = TRUE)
