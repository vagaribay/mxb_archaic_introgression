### Written by Valeria Anorve-Garibay
# Archaic dosage at the six metabolic candidate regions from JA-Net calls (SI 9.2)
# Candidate regions merge candidate 40 kb windows, so for each region:
# 1. among the candidate 40 kb windows in the region that overlap the gene, the one(s) with the highest U20
# 2. among the JA-Net subwindows overlapping that window and the gene, the one with the highest proportion of introgressed haplotypes
# Archaic dosage is the number of introgressed haplotypes (0, 1 or 2) of an individual at that subwindow
# Also correlates the selected subwindow with the other subwindows in the region (Supp. Fig. 20, 05.SuppFig20.R)
# Writes the dosage with phenotypes and covariates for the association analyses

library(data.table)
library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SEL = file.path(BASE, "output/selection")
OUT = file.path(BASE, "output/association")
MSP = file.path(SEL, "AI_merged_candidate_regions.msp") # selection/candidates/06.ExtractJANetSubwindows.py
REFSEQ = file.path(SEL, "NCBI_refseq_genome.txt") # selection/candidates/03.AnnotateCandidates.R
META = file.path(BASE, "data/MX_PopData_RegionsMapData.txt")
PHENO_DIR = file.path(BASE, "data/MXB_pheno")
GLOBAL_ANC = file.path(BASE, "output/joint_lai/joint_anc/global_ancestry_props.csv") # JA-Net, without the 50 MXB-WGS

PHENO = c("LDL_INT", "HDL_INT", "Cholesterol_INT", "Triglycerides_INT", "Glucose_INT", "Diabetes",
          "LDL", "HDL", "Cholesterol", "Triglycerides", "Glucose")
COVAR = c("age", "sex", "BMI_INT", "altitud", "AMR", "AFR", "EUR")

WINDOWS = file.path(SEL, "U20_tract_freq_40kb_windows.txt") # selection/candidates/02.CandidateWindows.R

# metabolic genes found by both GO and GWAS Catalog (01.IdentifyMetabolicGenes.R)
candidate_genes = fread(file.path(OUT, "AI_metabolic_candidates_for_assoc.txt"))[criterion == "both", .(genomic_region, metabolic_gene)]
candidate_genes # 6

# gene coordinates from RefSeq (all transcripts of the gene, primary chromosomes)
refseq = as.data.table(read.table(REFSEQ, sep = "\t", header = FALSE, quote = ""))
setnames(refseq, c("t_id", "chrom", "start", "end", "gene_name", "id", "annot"))
gene_coord = refseq[gene_name %in% candidate_genes$metabolic_gene & !grepl("_", chrom),
                    .(gene_start = min(start) + 1, gene_end = max(end)), by = .(metabolic_gene = gene_name)]
gene_coord

# JA-Net subwindows within the core of each region
# msp cells are "continental ancestry:archaic", continental 0 = AFR, 1 = EUR, 2 = AMR and archaic 1 = introgressed
msp = fread(MSP, header = TRUE, sep = "\t")
setnames(msp, "#chrom", "chrom")
region_cols = c("chrom", "spos", "epos", "genomic_region", "genes", "region_start", "region_end", "padded_start", "padded_end")
hap_cols = setdiff(names(msp), region_cols)
cat("haplotypes:", length(hap_cols), "individuals:", length(hap_cols) / 2, "\n")

core = msp[genomic_region %in% candidate_genes$genomic_region & spos <= region_end & epos >= region_start]
msp = NULL
core[, n_introgressed := rowSums(sapply(.SD, function(x) sub(".*:", "", x) == "1")), .SDcols = hap_cols]
core[, prop_introgressed := n_introgressed / length(hap_cols)]
core = merge(core, candidate_genes, by = "genomic_region")
core = merge(core, gene_coord, by = "metabolic_gene")
core[, in_gene := spos <= gene_end & epos >= gene_start]
setorder(core, genomic_region, spos)

# region sizes and subwindows (SI 9.2: regions span 40 to 240 kb, subwindows ~15 kb on average)
core[, .(region_kb = (region_end[1] - region_start[1] + 1) / 1000, n_subwin = .N, n_in_gene = sum(in_gene),
         mean_subwin_kb = mean(epos - spos) / 1000), by = .(genomic_region, metabolic_gene)]

# haplotype-level archaic calls (0/1) of the subwindows in a region
archaic_matrix = function(r) {
  sub_r = core[genomic_region == r]
  m = as.matrix(sub_r[, lapply(.SD, function(x) as.integer(sub(".*:", "", x) == "1")), .SDcols = hap_cols])
  rownames(m) = sub_r$spos
  m
}

# 1. candidate 40 kb windows in each region that overlap the gene, and the one(s) with the highest U20 (all of them if tied)
win = fread(WINDOWS)[(is_candidate), .(chrom, win_start = start, win_end = end, U)]
reg_bounds = unique(core[, .(genomic_region, metabolic_gene, chrom_r = sub(":.*", "", genomic_region), region_start, region_end, gene_start, gene_end)])
reg_win = win[reg_bounds, on = .(chrom = chrom_r, win_start >= region_start, win_end <= region_end), nomatch = 0,
              .(genomic_region, metabolic_gene, win_start = x.win_start, win_end = x.win_end, U, gene_start, gene_end)]
reg_win[, win_in_gene := win_start <= gene_end & win_end >= gene_start]
reg_win[, .(genomic_region, metabolic_gene, win_start, win_end, U, win_in_gene)] # all candidate windows per region
top_win = reg_win[(win_in_gene)][, .SD[U == max(U)], by = genomic_region]
top_win[, .(genomic_region, metabolic_gene, win_start, win_end, U)] # top U20 window(s) overlapping the gene
core[, in_top_u20 := mapply(function(r, a, b) any(top_win[genomic_region == r, a <= win_end & b >= win_start]), genomic_region, spos, epos)]

# 2. among the subwindows overlapping that window and the gene, the highest proportion of introgressed haplotypes
picked = core[(in_gene) & (in_top_u20)][order(-prop_introgressed, spos)][, .SD[1], by = genomic_region]
stopifnot(nrow(picked) == uniqueN(core$genomic_region)) # every gene overlaps its top U20 window
picked[, .(genomic_region, metabolic_gene, spos, epos, n_introgressed, prop_introgressed)]

# subwindows of TPCN2, numbered by position
core[metabolic_gene == "TPCN2", .(sw = paste0("sw", .I), spos, epos, in_gene, in_top_u20, prop_introgressed)]

# Pearson correlations between the selected subwindow and the other subwindows (SI 9.2)
cor_long = rbindlist(lapply(picked$genomic_region, function(r) {
  m = archaic_matrix(r)
  cm = cor(t(m))
  p = picked[genomic_region == r]
  i = which(rownames(m) == as.character(p$spos))
  data.table(genomic_region = r, metabolic_gene = p$metabolic_gene, spos = as.integer(rownames(m))[-i], r = cm[i, -i])
}))
cor_long = merge(cor_long, core[, .(genomic_region, spos, in_gene)], by = c("genomic_region", "spos"))

cor_report = cor_long[, .(
  n_subwin = .N + 1,
  median_r = median(r, na.rm = TRUE),
  min_r = min(r, na.rm = TRUE),
  min_r_in_gene = if (any(in_gene)) min(r[in_gene], na.rm = TRUE) else NA_real_,
  min_r_subwin_in_gene = in_gene[which.min(r)]
), by = .(genomic_region, metabolic_gene)]
cor_report # median r per gene, and whether the lowest r is in a subwindow outside the gene

fwrite(core[, c("genomic_region", "metabolic_gene", "chrom", "spos", "epos", "in_gene", "prop_introgressed", hap_cols), with = FALSE],
       file.path(OUT, "metabolic_regions_JA-Net_subwindows.txt"), sep = "\t")
fwrite(picked[, .(genomic_region, metabolic_gene, spos, epos, prop_introgressed)], file.path(OUT, "metabolic_regions_selected_subwindow.txt"), sep = "\t")

# archaic dosage at the selected subwindow
calls = melt(picked[, c("genomic_region", "metabolic_gene", hap_cols), with = FALSE],
             id.vars = c("genomic_region", "metabolic_gene"), variable.name = "hap_id", value.name = "call")
calls[, `:=`(
  archaic = as.integer(sub(".*:", "", call) == "1"),
  ancestry = factor(sub(":.*", "", call), levels = c("0", "1", "2"), labels = c("AFR", "EUR", "AMR")),
  individual = sub("_[12]$", "", hap_id),
  hap_number = sub(".*_([12])$", "\\1", hap_id)
)]
calls[, hap_call := paste0(ancestry, ":", archaic)]

genotypes = calls[order(genomic_region, individual, hap_number), .(
  ag = sum(archaic),
  ag_inAFR = sum(archaic == 1 & ancestry == "AFR"),
  ag_inEUR = sum(archaic == 1 & ancestry == "EUR"),
  ag_inAMR = sum(archaic == 1 & ancestry == "AMR"),
  n_AFR_local = sum(ancestry == "AFR"),
  n_EUR_local = sum(ancestry == "EUR"),
  n_AMR_local = sum(ancestry == "AMR"),
  hap1 = hap_call[1],
  hap2 = hap_call[2]
), by = .(genomic_region, metabolic_gene, individual)]
genotypes[, hap_config := paste(sort(c(hap1, hap2)), collapse = "/"), by = .(genomic_region, metabolic_gene, individual)]

# selected subwindow next to the genomic region
genotypes = merge(genotypes, picked[, .(genomic_region, selected_subwindow = paste0(sub(":.*", "", genomic_region), ":", spos, "-", epos))], by = "genomic_region")
setcolorder(genotypes, c("genomic_region", "selected_subwindow"))

nrow(genotypes) # 6 regions x 5,783 individuals = 34,698
genotypes[, .N, by = .(metabolic_gene, ag)][order(metabolic_gene, ag)]
genotypes[, .(n_archaic = sum(ag),
              pct_AMR = round(100 * sum(ag_inAMR) / sum(ag), 1),
              pct_EUR = round(100 * sum(ag_inEUR) / sum(ag), 1),
              pct_AFR = round(100 * sum(ag_inAFR) / sum(ag), 1)), by = metabolic_gene]

# phenotypes, covariates and global ancestry
mxb_meta = read.table(META, sep = "\t", header = TRUE)
read_pheno = function(f) {
  pheno = read.table(f, header = TRUE, sep = " ")
  pheno$name = paste0("MXB_", sapply(strsplit(pheno[, 2], "_"), `[`, 2))
  pheno %>% dplyr::select(-c(FID, IID))
}
mxb_data = data.frame(name = unique(mxb_meta$name))
for (f in list.files(PHENO_DIR, full.names = TRUE, pattern = ".phen")) {
  mxb_data = left_join(mxb_data, read_pheno(f), by = "name")
}
mxb_data = merge(mxb_data, mxb_meta, by = "name")
mxb_data$arch_region = factor(mxb_data$macro_region,
                              levels = c("Norte de Mexico", "Norte de Mesoamerica", "Occidente de Mexico", "Golfo de Mexico", "Centro de Mexico", "Oaxaca", "Mayan region"),
                              labels = c("North of Mexico", "North of Mesoamerica", "Western Mexico", "Gulf of Mexico", "Central Mexico", "Oaxaca", "Mayan region"))
mxb_data$age = mxb_data$edad
mxb_data$sex = factor(mxb_data$sexo, levels = c("hombre", "mujer"), labels = c("Male", "Female"))

global_anc = read.csv(GLOBAL_ANC)
colnames(global_anc) = c("AFR", "EUR", "AMR", "name")
mxb_data = merge(mxb_data, global_anc, by = "name")
nrow(mxb_data) # 5,783
sapply(mxb_data[, c("Glucose_INT", "Cholesterol_INT", "HDL_INT", "LDL_INT", "Triglycerides_INT")], function(x) sum(!is.na(x))) / nrow(mxb_data) # fraction with phenotype

dat = genotypes %>%
  dplyr::rename(name = individual) %>%
  left_join(mxb_data %>% dplyr::select(name, arch_region, state_name, lat_dd, lon_dd, all_of(COVAR), all_of(PHENO)), by = "name")
fwrite(dat, file.path(OUT, "MXB_pheno_archaic_dosage_data_assoc.txt"), sep = "\t")


