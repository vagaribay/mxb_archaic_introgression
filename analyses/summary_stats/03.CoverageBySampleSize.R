### Written by Valeria Anorve-Garibay
# Total archaic sequence recovered as a function of sample size (Fig. 1d, Supp. Fig. 11)
# 100 replicates per sample size; union of segments per group

library(GenomicRanges)
library(dplyr)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/summary_stats")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
HGDP_TGP_FILTERED = file.path(OUT, "1KGP_HGDP_segments_filtered.txt")

# sample k individuals per group, return union length per group
sample_sum_len_by_pop = function(k, samples, gr) {
  eligible_pops = names(samples)[sapply(samples, length) >= k]
  sampled = do.call(rbind, lapply(eligible_pops, function(pop) {
    data.frame(pop = pop, sample_id = sample(samples[[pop]], k, replace = FALSE))
  }))
  gr_sub = gr[gr$name %in% sampled$sample_id]
  gr_list = split(gr_sub, gr_sub$pop)
  sapply(gr_list, function(x) sum(width(GenomicRanges::reduce(x))))
}

# replicates at each sample size, mean and sd in Mb
coverage_by_sample_size = function(da, n_rand_samples, nrep = 100) {
  gr = makeGRangesFromDataFrame(da, keep.extra.columns = TRUE)
  samples_by_pop = lapply(split(gr$name, gr$pop), unique)
  set.seed(3)
  res = do.call(rbind, lapply(n_rand_samples, function(k) {
    do.call(rbind, lapply(seq_len(nrep), function(r) {
      sum_by_pop = sample_sum_len_by_pop(k, samples_by_pop, gr)
      data.frame(sample_size = k, rep = r, pop = names(sum_by_pop), total_mb = as.numeric(sum_by_pop) / 1e6)
    }))
  }))
  res = res %>%
    group_by(pop, sample_size) %>%
    summarise(mean_total_mb = mean(total_mb), sd_total_mb = sd(total_mb), .groups = "drop")
  res$pop[res$pop == "MXB-imputed"] = "MXB"
  res
}

final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
final$data = "MXB"
hgdp_tgp_filtered = read.table(HGDP_TGP_FILTERED, header = TRUE, sep = "\t")
cols = c("name", "chrom", "start", "end", "pop", "region", "data")
pop_da = rbind(final[, cols], hgdp_tgp_filtered[, cols])

# EAS and EUR from 1000G pooled into one group each
pool_regions = function(da) {
  da[which(da$region == "EAST_ASIA"), "pop"] = "EAST_ASIA"
  da[which(da$region == "EUROPE"), "pop"] = "EUROPE"
  da
}

# Fig. 1d: MXB and 1000G AMR, EAS and EUR
da_1kgp = pool_regions(pop_da[which(pop_da$data %in% c("MXB", "1000G") & pop_da$region %in% c("AMERICA", "EAST_ASIA", "EUROPE")), ])
res_1kgp = coverage_by_sample_size(da_1kgp, c(1, 20, 40, 60, 80, 100, 120, 150, 200))
write.table(res_1kgp, file.path(OUT, "coverage_by_sample_size_1KGP.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# Supp. Fig. 11: adds HGDP American groups
da_hgdp = pool_regions(pop_da[which(pop_da$region == "AMERICA" | (pop_da$region %in% c("EAST_ASIA", "EUROPE") & pop_da$data == "1000G")), ])
res_hgdp = coverage_by_sample_size(da_hgdp, c(1, 5, 10, 20))
write.table(res_hgdp, file.path(OUT, "coverage_by_sample_size_HGDP.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
