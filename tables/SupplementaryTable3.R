### Written by Valeria Anorve-Garibay
# Supplementary Table 3: candidate regions for adaptive introgression with genes related to lipid or glucose metabolism (SI 9.1)
# Only genes found by both GO annotations and GWAS Catalog associations, from 01.MetabolicGenes.R

library(data.table)
library(openxlsx)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
THESIS = "/Users/valeriaanorve-garibay/desktop/comp_bio_phd/thesis_work/aim1"
OUT = file.path(BASE, "output/association")
TABLES = file.path(THESIS, "tables")

supp = fread(file.path(OUT, "AI_metabolic_candidates_for_assoc.txt"))[criterion == "both"]
ncbi = fread(file.path(OUT, "metabolic_genes_NCBI_summary.txt"))
da = merge(supp, ncbi, by.x = "metabolic_gene", by.y = "gene", all.x = TRUE)

# by chromosome and position
da[, c("chrom", "region_start") := tstrsplit(genomic_region, "[:-]", keep = 1:2)]
da = da[order(as.integer(sub("chr", "", chrom)), as.integer(region_start))]

supp3 = da[, .(
  `Genomic region (GRCh38)` = genomic_region,
  `Overlapping genes` = gsub(";", "/", genes),
  `Metabolic gene` = metabolic_gene,
  `Gene name` = GENENAME,
  `GO annotations` = go_annotations,
  `GWAS Catalog associations` = gwas_annotations,
  `NCBI Gene summary` = NCBI_summary
)]
supp3

fwrite(supp3, file.path(TABLES, "Supplementary_Table_3.csv"))

# evidence codes in the table, to check against the caption
sort(unique(unlist(regmatches(da$go_annotations, gregexpr("(?<=, )[A-Z/]+(?=\\))", da$go_annotations, perl = TRUE)))))

caption = paste(
  "Supplementary Table 3. Candidate regions for adaptive introgression overlapping genes involved in lipid or glucose metabolism.",
  "Each row is one of six candidate regions overlapping a gene identified through both GO annotations and GWAS Catalog associations (SI 9.1).",
  "Regions are listed by chromosome and position (GRCh38).",
  "GO annotations are Biological Process terms related to lipid or glucose metabolism, including descendant terms.",
  "Each term is followed by its GO ID and evidence codes.",
  "IBA, inferred from biological aspect of ancestor; IDA, inferred from direct assay; IEA, inferred from electronic annotation; IEP, inferred from expression pattern; IMP, inferred from mutant phenotype; ISS, inferred from sequence or structural similarity.",
  "GWAS Catalog associations are with total cholesterol, HDL cholesterol, LDL cholesterol, triglycerides, glucose or type 2 diabetes.",
  "Each trait is followed by the number of publications (pub) reporting an association mapped to the gene and the minimum reported P value.",
  "Gene names and summaries are from NCBI Gene."
)

wb = createWorkbook()
addWorksheet(wb, "Supplementary Table 3")
writeData(wb, 1, caption, startRow = 1, startCol = 1)
mergeCells(wb, 1, cols = 1:ncol(supp3), rows = 1)
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 1, cols = 1)
setRowHeights(wb, 1, rows = 1, heights = 80)
writeData(wb, 1, supp3, startRow = 3,
          headerStyle = createStyle(textDecoration = "bold", wrapText = TRUE, valign = "center", halign = "center"))
addStyle(wb, 1, createStyle(wrapText = TRUE, valign = "top"), rows = 4:(nrow(supp3) + 3), cols = 1:ncol(supp3), gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:ncol(supp3), widths = c(22, 22, 14, 25, 60, 50, 80))
saveWorkbook(wb, file.path(TABLES, "Supplementary_Table_3.xlsx"), overwrite = TRUE)
