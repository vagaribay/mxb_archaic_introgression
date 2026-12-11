### Written by Valeria Anorve-Garibay
# Continental ancestry backgrounds of introgressed and non-introgressed haplotypes at candidate regions (main text, SI 8.3, Fig. 3b, Supp. Table 2)
# JA-Net subwindows from 06, restricted to the core candidate region (no padding)
# Subwindows with < 10% introgressed haplotypes are removed
# Per subwindow, proportions of introgressed and non-introgressed haplotypes on AFR, EUR and AMR backgrounds, averaged per region
# msp cells are "continental ancestry:archaic", continental 0 = AFR, 1 = EUR, 2 = AMR and archaic 1 = introgressed

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/selection")
MSP = file.path(OUT, "AI_merged_candidate_regions.msp")
GENOME_WIDE = file.path(BASE, "output/ancestry_heterozygosity/introgression_by_ancestry_MXB.txt")

MIN_PROP_INTROGRESSED = 0.1

msp = fread(MSP, header = TRUE, sep = "\t")
setnames(msp, "#chrom", "chrom")
region_cols = c("chrom", "spos", "epos", "genomic_region", "genes", "region_start", "region_end", "padded_start", "padded_end")
hap_cols = setdiff(names(msp), region_cols)
length(hap_cols) # haplotypes, 2 x 5,783

# core region only
msp = msp[spos <= region_end & epos >= region_start]
length(unique(msp$genomic_region)) # candidate regions with JA-Net subwindows

# proportion of introgressed haplotypes per subwindow
msp[, prop_introgressed := rowSums(sapply(.SD, function(x) sub(".*:", "", x) == "1")) / length(hap_cols), .SDcols = hap_cols]

# keep subwindows with at least 10% introgressed haplotypes
msp = msp[prop_introgressed >= MIN_PROP_INTROGRESSED]
length(unique(msp$genomic_region)) # candidate regions retained

prop_range = msp[, .(
  n_subwin = .N,
  average_prop = mean(prop_introgressed),
  max_prop = max(prop_introgressed),
  min_prop = min(prop_introgressed)
), by = .(genomic_region, genes)]

# continental ancestry of introgressed and non-introgressed haplotypes per subwindow
ancestry = rbindlist(lapply(seq_len(nrow(msp)), function(i) {
  vals = unlist(msp[i, ..hap_cols])
  continental = as.integer(sub(":.*", "", vals))
  archaic = as.integer(sub(".*:", "", vals))
  rbindlist(lapply(c(introgressed = 1, not_introgressed = 0), function(a) {
    anc = continental[archaic == a]
    data.table(genomic_region = msp$genomic_region[i], spos = msp$spos[i], epos = msp$epos[i],
               status = ifelse(a == 1, "introgressed", "not_introgressed"),
               prop_AFR = mean(anc == 0), prop_EUR = mean(anc == 1), prop_AMR = mean(anc == 2), total_haps = length(anc))
  }))
}))

# averaged across retained subwindows per region
ancestry_summary = ancestry[, .(prop_AFR = mean(prop_AFR), prop_EUR = mean(prop_EUR), prop_AMR = mean(prop_AMR)),
                            by = .(genomic_region, status)]
ancestry_summary = merge(prop_range, ancestry_summary, by = "genomic_region")
fwrite(ancestry_summary, file.path(OUT, "AI_merged_candidate_regions_JA-Net.txt"), sep = "\t")

# mean across regions vs genome-wide (main text)
round(ancestry_summary[, .(AFR = mean(prop_AFR), EUR = mean(prop_EUR), AMR = mean(prop_AMR)), by = status][, -1] * 100, 2)
genome_wide = fread(GENOME_WIDE)
round(genome_wide[anc == "AMR", .(introgressed = P_A_given_I, not_introgressed = P_A_given_notI)] * 100, 2) # 77.49 and 67.79

# regions with mixed ancestry among introgressed haplotypes
ancestry_summary[status == "introgressed"][order(prop_AMR)][1:10, .(genes, genomic_region, prop_AFR, prop_EUR, prop_AMR)]

# Supp. Table 2 information: one row per region
supp_table2 = dcast(ancestry_summary, genes + genomic_region + n_subwin + average_prop + max_prop + min_prop ~ status,
                    value.var = c("prop_AFR", "prop_EUR", "prop_AMR"))
supp_table2 = supp_table2[order(-average_prop)]
fwrite(supp_table2, file.path(OUT, "SuppTable2_AI_candidate_regions_ancestry.txt"), sep = "\t")
