### Written by Valeria Anorve-Garibay

# Return the filtered individual-level segments to haplotype-level tracts (SI 4.3)
# keep the raw haplotype tracts (hmmix) that overlap a segment kept in 08.FilterImputedSegments.R
# output: MXB_haploid_imputed_fragments_len_and_similarity_filtered.txt (input for 11, counting archaic alleles per tract)

library(GenomicRanges)
library(dplyr)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"

# imputed archaic segments (haploid hmmix calls, all individuals)
mxb_raw = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_raw = mxb_raw[which(mxb_raw$state == "Archaic"),]
mxb_raw.gr = makeGRangesFromDataFrame(mxb_raw, keep.extra.columns = TRUE)

# filtered individual-level segments
da_all.new.filtered = read.table(file.path(hmmix_dir, "MXB_all_kept_fragments_xind_len_sim_filtered.txt"), header = TRUE, sep = "\t")
filtered.gr = makeGRangesFromDataFrame(da_all.new.filtered, keep.extra.columns = TRUE)

# haplotype tracts overlapping a kept segment of the same individual
individuals = unique(filtered.gr$ind)
da_all_hap = do.call(rbind, lapply(individuals, function(ind) {
  gr_filtered = filtered.gr[filtered.gr$ind == ind]
  gr_raw = mxb_raw.gr[mxb_raw.gr$name == ind]
  hits = findOverlaps(gr_raw, gr_filtered)
  if (length(hits) > 0) {
    as.data.frame(gr_raw[queryHits(hits)])
  } else {
    NULL
  }
}))
da_all_hap$chrom = da_all_hap$seqnames
da_all_hap = subset(da_all_hap, select = -seqnames)
da_all_hap = subset(da_all_hap, select = -strand)
out = da_all_hap[, c("chrom", "start", "end", "length", "state", "mean_prob",
                     "snps", "admixpopvariants", "AltaiNeandertal", "Vindija33.19",
                     "Denisova", "Chagyrskaya.Phalanx", "name", "haplotype",
                     "pop", "region", "id")]
out$id = paste0(out$name, "_", out$haplotype)
write.table(out, file.path(hmmix_dir, "MXB_haploid_imputed_fragments_len_and_similarity_filtered.txt"), col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# sanity check: merging the haplotype tracts back per individual gives the same total length as the kept segments
da_all_hap.gr = makeGRangesFromDataFrame(out, keep.extra.columns = TRUE)
da_all_hap.gr.merged = da_all_hap.gr %>%
  split(.$name) %>%
  lapply(function(x) GenomicRanges::reduce(x)) %>%
  unlist()
da_test = lapply(names(da_all_hap.gr.merged), function(name) {
  gr = da_all_hap.gr.merged[[name]]
  da = as.data.frame(gr)
  da$name = name
  da
}) %>%
  bind_rows()
da_test$length = da_test$end - da_test$start
sum(da_test$length)
sum(da_all.new.filtered$length)
