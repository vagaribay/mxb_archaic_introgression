### Written by Valeria Anorve-Garibay
# Correlation between the percentage of the genome inferred as archaic (hmmix) and global continental ancestries (JA-Net) (main text, Supp. Fig. 13)
# Global ancestries are read from the JA-Net plot_data.pkl, in the sample order of lai_header.txt (VCF order)

library(dplyr)
library(reticulate)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
JANET = file.path(BASE, "output/janet_output")
OUT = file.path(BASE, "output/recent_admixture")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
PLOT_DATA = file.path(JANET, "plot_data.pkl")
LAI_HEADER = file.path(JANET, "lai_header.txt")

# callable autosomal genome size (bp)
GENOME_SIZE = 2550757832

# global ancestries, loaded without converting since some dict keys are tuples
pickle = import("pickle", convert = FALSE)
builtins = import_builtins()
f = builtins$open(PLOT_DATA, "rb")
d = pickle$load(f)
f$close()
gp = py_to_r(py_get_item(py_get_item(d, "MXB"), "global_props"))

# sample IDs in VCF order
ids = read.csv(LAI_HEADER)[, 1]
stopifnot(all(sapply(gp, length) == length(ids)))

global_anc = data.frame(
  name = ids,
  AFR = unlist(gp[[1]]),
  EUR = unlist(gp[[2]]),
  AMR = unlist(gp[[3]])
)
nrow(global_anc)
round(colMeans(global_anc[, c("AMR", "EUR", "AFR")]) * 100, 2) # mean global ancestries

final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
arch_prop = final %>%
  group_by(name) %>%
  summarise(aut_pb = sum(length) / (2 * GENOME_SIZE), .groups = "drop")

summ_stats = inner_join(global_anc, arch_prop, by = "name")
nrow(summ_stats) # should match nrow(global_anc)

cor_res = do.call(rbind, lapply(c("AFR", "EUR", "AMR"), function(anc) {
  ct = cor.test(summ_stats[[anc]], summ_stats$aut_pb)
  data.frame(ancestry = anc, r = unname(ct$estimate), p = ct$p.value)
}))
cor_res

write.table(summ_stats, file.path(OUT, "archaic_vs_global_ancestry.txt"), quote = FALSE, sep = "\t", row.names = FALSE)
write.table(cor_res, file.path(OUT, "archaic_vs_global_ancestry_cor.txt"), quote = FALSE, sep = "\t", row.names = FALSE)

