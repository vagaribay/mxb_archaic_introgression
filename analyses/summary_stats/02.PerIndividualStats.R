### Written by Valeria Anorve-Garibay
# Per-individual archaic sequence in MXB, 1KGP and HGDP (main text, Fig. 1b, SI 6.1)
# Wilcoxon tests of MXB against each region and each American group (Bonferroni corrected)

library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/summary_stats")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
HGDP_TGP_FILTERED = file.path(OUT, "1KGP_HGDP_segments_filtered.txt")

# callable autosomal genome size (bp)
GENOME_SIZE = 2550757832

# MXB final tracts, summed over both haplotypes per individual
final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
mxb = final %>%
  group_by(name) %>%
  summarise(
    n_frag = n(),
    total_length = sum(length),
    aut_pb = total_length / (2 * GENOME_SIZE),
    aut_pb_nean = sum(length[ND == "Neanderthal"]) / (2 * GENOME_SIZE),
    aut_pb_den = sum(length[ND == "Denisovan"]) / (2 * GENOME_SIZE)
  )
mxb$pop = "MXB"
mxb$region = "AMERICA"

nrow(mxb) # individuals
round(mean(mxb$n_frag)) # mean archaic segments per individual
round(mean(mxb$total_length) / 1e6, 2) # mean Mb
round(mean(mxb$aut_pb) * 100, 2) # mean % of diploid callable genome
round(quantile(mxb$aut_pb, probs = c(0.025, 0.975)) * 100, 2) # 95% percentile interval

# Neanderthal
round(mean(mxb$aut_pb_nean) * 100, 2)
round(quantile(mxb$aut_pb_nean, probs = c(0.025, 0.975)) * 100, 2)

# Denisovan
round(mean(mxb$aut_pb_den) * 100, 2)
round(quantile(mxb$aut_pb_den, probs = c(0.025, 0.975)) * 100, 2)

# 1KGP and HGDP filtered calls
hgdp_tgp_filtered = read.table(HGDP_TGP_FILTERED, header = TRUE, sep = "\t")
tgp_hgdp = data.frame(hgdp_tgp_filtered %>%
  group_by(name, pop, region) %>%
  summarise(
    n_frag = n(),
    total_length = sum(length),
    aut_pb = total_length / (2 * GENOME_SIZE),
    aut_pb_nean = sum(length[ND_type == "Neanderthal"]) / (2 * GENOME_SIZE),
    aut_pb_den = sum(length[ND_type == "Denisova"]) / (2 * GENOME_SIZE),
    .groups = "drop"
  ))

# mean % of genome per region
round(tapply(tgp_hgdp$aut_pb, tgp_hgdp$region, mean) * 100, 2)

# MXB with 1KGP and HGDP
summaries = bind_rows(mxb, tgp_hgdp)
summaries$new_region = summaries$region
summaries[which(summaries$pop == "MXB"), "new_region"] = "MXB"
write.table(summaries, file.path(OUT, "per_individual_summary.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# MXB vs each region outside the Americas
wilcox_vs = function(focal_values, groups, group_col) {
  res = do.call(rbind, lapply(groups, function(g) {
    other_values = summaries$aut_pb[summaries[[group_col]] == g]
    data.frame(
      group = g,
      focal_mean = mean(focal_values),
      other_mean = mean(other_values),
      p_greater = wilcox.test(focal_values, other_values, alternative = "greater")$p.value,
      p_less = wilcox.test(focal_values, other_values, alternative = "less")$p.value
    )
  }))
  alpha = 0.05 / (length(groups) * 2)
  res$is_sig_greater = res$p_greater < alpha
  res$is_sig_lower = res$p_less < alpha
  res
}

focal_values = summaries$aut_pb[summaries$pop == "MXB"]
regions = setdiff(unique(summaries$region), "AMERICA")
wilcox_vs(focal_values, regions, "new_region")

# MXB vs each American group (Supp. Fig. 8)
pops = setdiff(unique(summaries$pop[summaries$region == "AMERICA"]), "MXB")
amr_tests = wilcox_vs(focal_values, pops, "pop")
amr_tests$other_mean = round(amr_tests$other_mean * 100, 2)
amr_tests[amr_tests$is_sig_greater, c("group", "other_mean")]
amr_tests[amr_tests$is_sig_lower, c("group", "other_mean")]
