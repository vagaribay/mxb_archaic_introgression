### Written by Valeria Anorve-Garibay
# Affinity of archaic tracts to each archaic genome (main text, Fig. 1c, Supp. Fig. 6)
# Overlapping tracts are collapsed and the longest is kept as representative
# One random haplotype carrying the representative tract is kept

library(data.table)
library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/archaic_affinity")
SIM_DIR = OUT

sim_files = list.files(SIM_DIR, full.names = TRUE, pattern = "_cohort_similarity.txt$")
length(sim_files) # 22
sim_da = rbindlist(lapply(sim_files, fread))
sim_da[, chrom := sub("_\\d+_\\d+$", "", segment_id)]
sim_da[, start := as.numeric(sub(".*_(\\d+)_\\d+$", "\\1", segment_id))]
sim_da[, end := as.numeric(sub(".*_(\\d+)$", "\\1", segment_id))]
sim_da[, length := end - start]

# collapse overlapping tracts, keep longest representative
segs = unique(sim_da[, .(segment_id, chrom, start, end, length)])
gr = GRanges(seqnames = segs$chrom, ranges = IRanges(start = segs$start, end = segs$end))
gr_reduced = reduce(gr, with.revmap = TRUE)
repr_ids = sapply(seq_along(gr_reduced), function(i) {
  idx = gr_reduced$revmap[[i]]
  segs[idx][which.max(length), segment_id]
})
sim_repr = sim_da[segment_id %in% repr_ids]

# one random haplotype per representative tract
set.seed(1)
keep_haps = sim_repr[, .(id = sample(unique(id), 1)), by = segment_id]
sim_repr = merge(sim_repr, keep_haps, by = c("segment_id", "id"))

sim_wide = dcast(sim_repr, segment_id ~ archaic, value.var = "similarity")
archaic_cols = c("AltaiNeandertal", "Vindija33.19", "Denisova", "Chagyrskaya-Phalanx")
for (col in archaic_cols) sim_wide[is.infinite(get(col)), (col) := NA_real_]
nrow(sim_wide) # representative tracts

# mean affinity to each archaic genome
round(colMeans(sim_wide[, ..archaic_cols], na.rm = TRUE) * 100, 2)

fwrite(sim_wide, file.path(OUT, "affinity_representative_tracts.txt"), sep = "\t")
