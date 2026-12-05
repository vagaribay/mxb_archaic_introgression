### Written by Valeria Anorve-Garibay
# Private and shared archaic sequence across global regions and American groups (main text, SI 6.2)
# Overlapping segments are split into non-overlapping intervals (disjoin)
# An interval is private if observed in a single region (or group) and shared otherwise
# Within the Americas, all groups are also downsampled to the smallest sample size (100 replicates)

library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/summary_stats")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
HGDP_TGP_FILTERED = file.path(OUT, "1KGP_HGDP_segments_filtered.txt")

# private and shared bp per group, each interval counted once per group carrying it
private_shared = function(gr, group_col) {
  dj = disjoin(gr, with.revmap = TRUE)
  groups = endoapply(extractList(mcols(gr)[[group_col]], dj$revmap), unique)
  n_groups = elementNROWS(groups)
  total_bp = tapply(rep(width(dj), n_groups), unlist(groups), sum)
  private_bp = tapply(width(dj)[n_groups == 1], unlist(groups[n_groups == 1]), sum)
  res = data.frame(group = names(total_bp), total_bp = as.numeric(total_bp))
  res$private_bp = as.numeric(private_bp[res$group])
  res$private_bp[is.na(res$private_bp)] = 0
  res$shared_bp = res$total_bp - res$private_bp
  res$pct_private = res$private_bp / res$total_bp * 100
  res
}

# MXB final tracts with 1KGP and HGDP filtered calls (start + 1 to go from 0-based BED to GRanges)
final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
final$region = "AMERICA"
hgdp_tgp_filtered = read.table(HGDP_TGP_FILTERED, header = TRUE, sep = "\t")
cols = c("name", "chrom", "start", "end", "pop", "region")
pop_da = rbind(final[, cols], hgdp_tgp_filtered[, cols])
pop_da$pop[pop_da$pop == "MXB-imputed"] = "MXB"
pop_da$start = pop_da$start + 1
pop_da.gr = makeGRangesFromDataFrame(pop_da, keep.extra.columns = TRUE)

# global regions (Supp. Fig. 9)
regions = private_shared(pop_da.gr, "region")
regions
write.table(regions, file.path(OUT, "private_shared_regions.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# American groups, all individuals (Supp. Fig. 10a)
amr.gr = pop_da.gr[pop_da.gr$region == "AMERICA"]
amr = private_shared(amr.gr, "pop")
amr[order(-amr$pct_private), c("group", "pct_private")]
write.table(amr, file.path(OUT, "private_shared_america.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# American groups downsampled to the smallest sample size (Supp. Fig. 10b)
samples_by_pop = lapply(split(amr.gr$name, amr.gr$pop), unique)
sapply(samples_by_pop, length)
min_n = min(sapply(samples_by_pop, length))
min_n

set.seed(3)
nrep = 100
reps = do.call(rbind, lapply(seq_len(nrep), function(i) {
  keep = unlist(lapply(samples_by_pop, sample, min_n, replace = FALSE), use.names = FALSE)
  res = private_shared(amr.gr[amr.gr$name %in% keep], "pop")
  res$rep = i
  res
}))

amr_ds = data.frame(
  group = names(samples_by_pop),
  n = min_n,
  total_bp = as.numeric(tapply(reps$total_bp, reps$group, mean)[names(samples_by_pop)]),
  private_bp = as.numeric(tapply(reps$private_bp, reps$group, mean)[names(samples_by_pop)]),
  pct_private = as.numeric(tapply(reps$pct_private, reps$group, mean)[names(samples_by_pop)]),
  sd_pct = as.numeric(tapply(reps$pct_private, reps$group, sd)[names(samples_by_pop)])
)
amr_ds$shared_bp = amr_ds$total_bp - amr_ds$private_bp
amr_ds[order(-amr_ds$pct_private), c("group", "pct_private", "sd_pct")]
write.table(amr_ds, file.path(OUT, "private_shared_america_downsampled.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
