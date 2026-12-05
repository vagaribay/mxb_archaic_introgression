### Written by Valeria Anorve-Garibay
# Correlation between the percentage of the genome inferred as archaic (hmmix) and global continental ancestries (JA-Net) (main text, Supp. Fig. 13)

library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/recent_admixture")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
GLOBAL_ANC = file.path(BASE, "output/joint_lai/joint_anc/global_ancestry_props.csv")

# callable autosomal genome size (bp)
GENOME_SIZE = 2550757832

global_anc = read.csv(GLOBAL_ANC)
colnames(global_anc) = c("AFR", "EUR", "AMR", "name")

final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
arch_prop = final %>%
  group_by(name) %>%
  summarise(aut_pb = sum(length) / (2 * GENOME_SIZE), .groups = "drop")

summ_stats = inner_join(global_anc, arch_prop, by = "name")
nrow(summ_stats)
round(colMeans(summ_stats[, c("AMR", "EUR", "AFR")]) * 100, 2) # mean global ancestries

cor_res = do.call(rbind, lapply(c("AFR", "EUR", "AMR"), function(anc) {
  ct = cor.test(summ_stats[[anc]], summ_stats$aut_pb)
  data.frame(ancestry = anc, r = unname(ct$estimate), p = ct$p.value)
}))
cor_res

write.table(summ_stats, file.path(OUT, "archaic_vs_global_ancestry.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
write.table(cor_res, file.path(OUT, "archaic_vs_global_ancestry_cor.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
