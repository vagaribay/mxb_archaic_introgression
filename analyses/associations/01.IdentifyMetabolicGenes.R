### Written by Valeria Anorve-Garibay
# Genes related to lipid or glucose metabolism in the candidate regions for adaptive introgression (SI 9.1, Supp Table 3)
# Two approaches: GO annotations (Biological Process) and associations in the GWAS Catalog
# Genes found by both approaches are used for the association analyses

library(data.table)
library(dplyr)
library(purrr)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(GO.db)
library(rentrez)
library(xml2)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SEL = file.path(BASE, "output/selection")
OUT = file.path(BASE, "output/association")
REGIONS = file.path(SEL, "AI_merged_candidate_regions_JA-Net.txt")
GWAS_CATALOG = "~/Downloads/gwas-catalog-download-associations-alt-full.tsv" # All associations v1.0.2, accessed November 2, 2026

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# candidate regions retained after the JA-Net filter (selection/candidates/07)
candidates = fread(REGIONS)[status == "introgressed"]
nrow(candidates) # 109

# genes overlapping the candidate regions
genes = unique(trimws(unlist(strsplit(candidates$genes, ";"))))
length(genes)

# GO: each term and all its descendants in the Biological Process ontology
get_descendants = function(go_id) {
  unique(c(go_id, GOBPOFFSPRING[[go_id]]))
}

go_terms = c(
  "lipid metabolism" = "GO:0006629",
  "lipid metabolism regulation" = "GO:0019216",
  "lipid transport" = "GO:0006869",
  "lipid homeostasis" = "GO:0055088",
  "glucose metabolism" = "GO:0006006",
  "glucose metabolism regulation" = "GO:0010906",
  "glucose transport" = "GO:0015758",
  "glucose homeostasis" = "GO:0042593"
)
go_sets = lapply(go_terms, get_descendants)
metabolic_go_terms = unique(unlist(go_sets))

# GO annotations of the candidate genes
genes_go = AnnotationDbi::select(org.Hs.eg.db, keys = genes, keytype = "SYMBOL", columns = c("ENTREZID", "GENENAME", "GO", "ONTOLOGY", "EVIDENCE"))
genes_go$GO_TERM = NA_character_
go_idx = !is.na(genes_go$GO)
genes_go$GO_TERM[go_idx] = Term(GOTERM[genes_go$GO[go_idx]])

# genes annotated to at least one of the metabolic terms
metabolic_genes_go = as.data.table(genes_go)[ONTOLOGY == "BP" & GO %in% metabolic_go_terms]
metabolic_genes_go[, categories := sapply(GO, function(g) paste(names(go_sets)[sapply(go_sets, function(s) g %in% s)], collapse = "; "))]
go_genes = unique(metabolic_genes_go$SYMBOL)
length(go_genes)

go_summary = metabolic_genes_go[, .(evid = paste(sort(unique(EVIDENCE)), collapse = "/")), by = .(gene = SYMBOL, GO, GO_TERM)][
  , .(go_annotations = paste0(GO_TERM, " (", GO, ", ", evid, ")", collapse = "; ")), by = gene]

# GWAS Catalog
cat_raw = fread(GWAS_CATALOG, sep = "\t", quote = "", colClasses = "character")
dim(cat_raw)

# mapped genes (assigned from genomic coordinates), split when a hit maps to several genes
uniq_genes = unique(cat_raw$MAPPED_GENE)
map = data.table(MAPPED_GENE = rep(uniq_genes, lengths(strsplit(uniq_genes, " - |, "))),
                 gene = trimws(unlist(strsplit(uniq_genes, " - |, "))))
keep = map[gene %chin% genes]
gene_hits = cat_raw[keep, on = "MAPPED_GENE", allow.cartesian = TRUE]
length(unique(gene_hits$gene)) # candidate genes with any GWAS Catalog entry

# associations with the metabolic traits
my_traits = c("total cholesterol measurement",
              "high density lipoprotein cholesterol measurement",
              "low density lipoprotein cholesterol measurement",
              "triglyceride measurement",
              "glucose measurement",
              "type 2 diabetes mellitus")
my_uri = unique(gene_hits[MAPPED_TRAIT %chin% my_traits]$MAPPED_TRAIT_URI)
selected_hits = gene_hits[grepl(paste(my_uri, collapse = "|"), MAPPED_TRAIT_URI)]
selected_hits[, P := as.numeric(`P-VALUE`)]

# drop responses to pharmacological treatments
drug_pat = "response to|in response to|antipsychotic|antidepressant|statin|diuretic|escitalopram|citalopram|serotonin reuptake|medication"
unique(selected_hits[grepl(drug_pat, MAPPED_TRAIT, ignore.case = TRUE)]$MAPPED_TRAIT) # dropped
selected_hits = selected_hits[!grepl(drug_pat, MAPPED_TRAIT, ignore.case = TRUE)]
gwas_genes = unique(selected_hits$gene)
length(gwas_genes)

# one row per association and trait
trait_lookup = data.table(
  uri = c("EFO_0004574", "EFO_0004612", "EFO_0004611", "EFO_0004530", "EFO_0004468", "MONDO_0005148"),
  lab = c("total cholesterol", "HDL cholesterol", "LDL cholesterol", "triglycerides", "glucose", "type 2 diabetes")
)
selected_hits[, rid := .I]
long = selected_hits[, .(trait = trait_lookup$lab[sapply(trait_lookup$uri, grepl, x = MAPPED_TRAIT_URI)]), by = .(rid, gene, PUBMEDID, P)]

gwas_summary = long[, .(n_pubs = uniqueN(PUBMEDID), min_p = min(P, na.rm = TRUE)), by = .(gene, trait)][
  , .(gwas_annotations = paste0(trait, " (", n_pubs, " pub", fifelse(n_pubs > 1, "s", ""),
                                ", min p=", formatC(min_p, format = "e", digits = 0), ")", collapse = "; ")), by = gene]

# combine both approaches and map back to the candidate regions
cw = candidates[, .(genomic_region, genes)]
cw_long = cw[, .(metabolic_gene = trimws(unlist(strsplit(genes, ";")))), by = .(genomic_region, genes)]
cw_long[, `:=`(go = metabolic_gene %chin% go_genes, gwas = metabolic_gene %chin% gwas_genes)]
cw_long = cw_long[go | gwas]
cw_long[, criterion := fifelse(go & gwas, "both", fifelse(go, "GO", "GWAS"))]

# SI 9.1: genes by approach (73 total: 8 GO only, 59 GWAS Catalog only, 6 both with 107 regions)
unique(cw_long[, .(metabolic_gene, criterion)])[, .N, by = criterion]
uniqueN(cw_long$metabolic_gene)

supp = merge(cw_long, go_summary, by.x = "metabolic_gene", by.y = "gene", all.x = TRUE)
supp = merge(supp, gwas_summary, by.x = "metabolic_gene", by.y = "gene", all.x = TRUE)
supp = supp[, .(genomic_region, genes, metabolic_gene, criterion, go_annotations, gwas_annotations)][
  order(factor(criterion, levels = c("both", "GO", "GWAS")), genomic_region, metabolic_gene)]
fwrite(supp, file.path(OUT, "AI_metabolic_candidates_for_assoc.txt"), sep = "\t")

# genes found by both approaches, used for the association analyses
final_metabolic_genes = unique(supp[criterion == "both"]$metabolic_gene)
final_metabolic_genes # VPS13D, TPCN2, SCARB1, SLC16A11, GCG, HDLBP

# NCBI Gene names and summaries for these genes
get_ncbi_summary = function(entrez_id) {
  x = read_xml(entrez_fetch(db = "gene", id = entrez_id, rettype = "xml", parsed = FALSE))
  node = xml_find_first(x, ".//Entrezgene_summary")
  if (inherits(node, "xml_missing")) return(NA_character_)
  xml_text(node)
}
gene_ids = as.data.table(genes_go)[SYMBOL %in% final_metabolic_genes & !is.na(ENTREZID), .(gene = SYMBOL, ENTREZID, GENENAME)] %>% unique()
gene_ids[, NCBI_summary := map_chr(ENTREZID, get_ncbi_summary)]
fwrite(gene_ids, file.path(OUT, "metabolic_genes_NCBI_summary.txt"), sep = "\t")

# candidate regions overlapping these genes, one row per region
metab_regions = cw_long[metabolic_gene %in% final_metabolic_genes]
metab_regions = merge(metab_regions, gene_ids, by.x = "metabolic_gene", by.y = "gene", all.x = TRUE)
out = metab_regions[, .(
  metabolic_gene = paste(unique(metabolic_gene), collapse = ";"),
  GENENAME = paste(GENENAME, collapse = " | "),
  ENTREZID = paste(unique(ENTREZID), collapse = ";"),
  NCBI_summary = paste(NCBI_summary, collapse = " || ")
), by = .(genomic_region, genes)]
nrow(out) # 6 regions
fwrite(out, file.path(OUT, "AI_merged_metab_candidates_for_assoc.txt"), sep = "\t")
