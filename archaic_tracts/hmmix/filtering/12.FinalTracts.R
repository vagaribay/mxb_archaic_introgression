### Written by Valeria Anorve-Garibay

# Final haplotype-level archaic tracts (SI 4.3)
# 1. re-apply the >= 40 kb threshold at the haplotype level
#    (merging homologous haplotypes can give individual-level segments >= 40 kb when one haplotype tract is shorter)
# 2. keep tracts with >= 10 archaic alleles (11.CountArchaicAlleles.sh)
# 3. label each tract as Neanderthal, Denisovan or Ambiguous from its archaic alleles
# output: MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt (final tracts used downstream)

library(data.table)
library(dplyr)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"
# archaic allele counts per tract (11.CountArchaicAlleles.sh)
ac_dir = file.path(hmmix_dir, "trac_arc_counts")

# haplotype tracts after the length and similarity filters (09.BackToHaplotypes.R)
haploid_tracts = read.table(file.path(hmmix_dir, "MXB_haploid_imputed_fragments_len_and_similarity_filtered.txt"), sep = "\t", header = TRUE)
haploid_tracts$segment_id = paste0(haploid_tracts$chrom, "_", haploid_tracts$start, "_", haploid_tracts$end)

# archaic allele counts per tract (11.CountArchaicAlleles.sh)
tract_files = list.files(ac_dir, full.names = TRUE, pattern = "MXB_ac_haploid_imputed_fragments_")
tract_da = rbindlist(lapply(tract_files, fread))

da_tracts = haploid_tracts %>%
  left_join(tract_da, by = c("segment_id", "id"))

# 1-2. >= 40 kb and >= 10 archaic alleles
da_tracts_filtered = da_tracts[which(da_tracts$length >= 40000 &
                                       da_tracts$n_archaic_alleles >= 10),]

# 3. Neanderthal / Denisovan / Ambiguous from Neanderthal-only, Denisovan-only and shared archaic alleles
archaic_cols = c("n_only", "d_only", "shared")
da_tracts_filtered$ND = apply(da_tracts_filtered[, archaic_cols], 1, function(x) {
  if (all(x == 0)) {
    return("None")
  }
  n = x["n_only"]
  d = x["d_only"]
  s = x["shared"]
  if (n > d && n > s) {
    return("Neanderthal")
  }
  if (d > n && d > s) {
    return("Denisovan")
  }
  return("Ambiguous")
})

write.table(da_tracts_filtered, file.path(hmmix_dir, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt"), col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
