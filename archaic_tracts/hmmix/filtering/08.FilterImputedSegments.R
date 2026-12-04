### Written by Valeria Anorve-Garibay

# Filtering of imputed archaic segments across all 5,833 individuals (SI 4.3)
# WGS is available for only 50 individuals, so the filters are computed on the imputed genotypes
# filters are applied at the individual level; segments are kept if they are:
# - at least 40 kb long
# - nearest_similarity > 0.95 (highest similarity to Altai Neanderthal, Vindija33.19 or Denisova), computed on the imputed genomes
# output: MXB_all_kept_fragments_xind_len_sim_filtered.txt (individual level; used for Extended Fig. 1 and Supplementary Figs. 3 and 5)

library(data.table)
library(GenomicRanges)
library(dplyr)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"

# imputed archaic segments (haploid hmmix calls, all individuals)
mxb_raw = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_raw = mxb_raw[which(mxb_raw$state == "Archaic"),]
mxb_raw.gr = makeGRangesFromDataFrame(mxb_raw, keep.extra.columns = TRUE)

# merge segments at the individual level
mxb_raw.gr.merged = mxb_raw.gr %>%
  split(.$name) %>%
  lapply(function(x) GenomicRanges::reduce(x)) %>%
  unlist()

# one data frame, tagging each segment by individual
da_all = lapply(names(mxb_raw.gr.merged), function(name) {
  gr = mxb_raw.gr.merged[[name]]
  da = as.data.frame(gr)
  da$ind = name
  da
}) %>%
  bind_rows()
da_all$length = da_all$end - da_all$start
da_all$SEGMENT_ID = paste0(da_all$seqnames, "_", da_all$start, "_", da_all$end)

# similarity computed on the imputed genomes
# to reduce computation, similarity was computed only for segments >= 40 kb (06.ArchaicSimilarity.py, mode = LenFiltered)
similarity_files = list.files(file.path(hmmix_dir, "ImputedRegionsFiltering/similarity"), full.names = TRUE, pattern = "LenFiltered_Similarity.txt")
similarity_da = rbindlist(lapply(similarity_files, fread))

# join similarity onto the segments
da_all.new = da_all[, c("SEGMENT_ID", "ind", "start", "end")] %>%
  left_join(similarity_da[, -c("start", "end", "len")], by = c("SEGMENT_ID", "ind"))
da_all.new$length = da_all.new$end - da_all.new$start

# length >= 40 kb and highest archaic similarity > 0.95
da_all.new.filtered = da_all.new[which(da_all.new$length >= 40000
                                       & da_all.new$nearest_similarity > 0.95),]

write.table(da_all.new.filtered,
            file.path(hmmix_dir, "MXB_all_kept_fragments_xind_len_sim_filtered.txt"),
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")
