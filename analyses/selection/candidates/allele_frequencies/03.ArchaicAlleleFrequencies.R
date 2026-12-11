### Written by Valeria Anorve-Garibay
# Archaic allele frequencies at candidate regions in MXB-WGS, MXB, MXL, EUR and EAS (main text, SI 8.4, Supp. Table 2)
# Frequencies oriented to the archaic allele, only sites genotyped in all five groups
# Each region is summarized by the median, min and max archaic allele frequency across its sites

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SEL = file.path(BASE, "output/selection")
DIR = file.path(SEL, "allele_frequencies")
ANCESTRY_TABLE = file.path(SEL, "SuppTable2_AI_candidate_regions_ancestry.txt")

GROUPS = c("MXB_WGS", "MXB", "MXL", "EAS", "EUR")

snps_regions = fread(file.path(DIR, "archaic_snps_in_candidate_regions.txt"))
freqs = rbindlist(lapply(GROUPS, function(g) {
  fread(file.path(DIR, paste0(g, "_archaic_snps_freq.txt")), col.names = c("CHROM", "POS", "REF", "ALT", "AC", "AN", "AF"))[, group := g]
}))
# same chromosome names for all VCFs
freqs[!grepl("^chr", CHROM), CHROM := paste0("chr", CHROM)]
freqs[, .N, by = group] # sites per group

# AF is the ALT frequency, flipped where the archaic allele is REF
freq_da = merge(freqs, snps_regions, by = c("CHROM", "POS", "REF", "ALT"))
freq_da[, archaic_freq := fifelse(archaic_allele == ALT, AF, fifelse(archaic_allele == REF, 1 - AF, NA_real_))]
sum(is.na(freq_da$archaic_freq)) # sites with unmatched archaic allele, should be 0

# sites genotyped in all five groups
freq_da[, n_groups := uniqueN(group), by = .(CHROM, POS)]
# sites missing only from MXB-WGS (its VCF has only sites variable in the 50 genomes)
uniqueN(freq_da[n_groups == length(GROUPS) - 1 & !(paste(CHROM, POS) %in% freq_da[group == "MXB_WGS", paste(CHROM, POS)]), .(CHROM, POS)])
uniqueN(freq_da[n_groups == length(GROUPS), .(CHROM, POS)]) # sites kept
uniqueN(freq_da[, .(CHROM, POS)]) # all sites
freq_da = freq_da[n_groups == length(GROUPS)]
fwrite(freq_da, file.path(DIR, "archaic_allele_freq_by_group.txt"), sep = "\t")

# median, min and max archaic allele frequency per region and group
allele_summ = freq_da[, .(n_snps = .N, median = median(archaic_freq), min = min(archaic_freq), max = max(archaic_freq)),
                      by = .(genomic_region, genes, group)]
allele_wide = dcast(allele_summ, genomic_region + genes + n_snps ~ group, value.var = c("median", "min", "max"))

# main text: frequencies lowest in EUR, then EAS, MXL, MXB and MXB-WGS
med = allele_wide[, paste0("median_", GROUPS), with = FALSE]
setnames(med, GROUPS)
round(colMeans(med), 3) # mean of region medians
med[, .(
  MXB_WGS_gt_MXB = mean(MXB_WGS > MXB),
  MXB_gt_MXL = mean(MXB > MXL),
  MXL_gt_EAS = mean(MXL > EAS),
  EAS_gt_EUR = mean(EAS > EUR),
  full_order = mean(MXB_WGS >= MXB & MXB >= MXL & MXL >= EAS & EAS >= EUR)
)] # fraction of regions

# U20 recomputed within the merged region boundaries (same definition as candidates/01.U20.R)
for (col in c("n_only", "d_only", "shared")) {
  snps_regions[[col]] = as.logical(snps_regions[[col]])
}
snps_regions[, U_site := (((1 - ALT_FREQ_afr) < 0.01) & ((1 - ALT_FREQ_ooa) > 0.2)) | ((ALT_FREQ_afr < 0.01) & (ALT_FREQ_ooa > 0.2))]
u20_regions = snps_regions[, .(
  n_uniq = sum(n_only & U_site, na.rm = TRUE),
  d_uniq = sum(d_only & U_site, na.rm = TRUE),
  shared = sum(shared & U_site, na.rm = TRUE)
), by = genomic_region]
u20_regions[, U20_region := pmax(n_uniq, d_uniq, shared)]
summary(u20_regions$U20_region)

# Supp. Table 2: ancestry backgrounds (07), U20 within each region and median, min and max archaic allele frequency per group
freq_cols = as.vector(outer(c("median", "min", "max"), GROUPS, paste, sep = "_"))
allele_wide = allele_wide[, c("genomic_region", "n_snps", freq_cols), with = FALSE]
setnames(allele_wide, freq_cols, paste0("archaic_freq_", freq_cols))
supp_table2 = merge(fread(ANCESTRY_TABLE), u20_regions, by = "genomic_region", all.x = TRUE)
supp_table2 = merge(supp_table2, allele_wide, by = "genomic_region", all.x = TRUE)
supp_table2 = supp_table2[order(-average_prop)]
nrow(supp_table2) # 109
fwrite(supp_table2, file.path(SEL, "SuppTable2_AI_candidate_regions.txt"), sep = "\t")

