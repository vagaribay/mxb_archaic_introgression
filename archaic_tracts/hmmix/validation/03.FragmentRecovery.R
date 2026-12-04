### Written by Valeria Anorve-Garibay

# Recovery of high-confidence WGS archaic segments in the imputed data (SI 4.1)
# high-confidence WGS segments: >= 40 kb and >= 10 archaic variants (admixpopvariants, decoded from hmmix)
# for each individual, a WGS segment is recovered if it has >= 1 bp overlap with an imputed archaic segment
# result: imputation recovers 99.8% of the high-confidence WGS segments (Supplementary Fig. 2a)

library(dplyr)
library(GenomicRanges)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"
out_file = file.path(hmmix_dir, "WGS-Imputed-Comparison/FinalVSFiles/frag_recovery_da_wgs_hc_imputed_raw.txt")

# hmmix raw segment calls from the imputed MXB data
mxb_imputed = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_imputed = mxb_imputed[which(mxb_imputed$state == "Archaic"),]

# hmmix raw segment calls from the WGS MXB data
mxb_wgs = read.table(file.path(hmmix_dir, "hg38_MXB-WGS_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_wgs = mxb_wgs[which(mxb_wgs$state == "Archaic"),]
# high-confidence WGS set: segments >= 40 kb long and with >= 10 archaic variants
mxb_wgs_hc = mxb_wgs[which(mxb_wgs$length >= 40000 & mxb_wgs$admixpopvariants >= 10),]

# For each individual, compare that individual's HC WGS archaic segments
# against their imputed archaic segments and, per WGS fragment, record how
# much of it is covered by imputed calls.
compute_fragment_recovery = function(da_wgs, da_imputed, sample_ids, overlap_thresh = 0.8) {
  # per-individual, non-overlapping (reduced) WGS ranges (segments are per haplotype)
  WGS.GR = makeGRangesFromDataFrame(da_wgs, keep.extra.columns = TRUE)
  WGS.GR.merged = WGS.GR %>%
    split(.$name) %>%
    lapply(function(x) GenomicRanges::reduce(x)) %>%
    unlist()
  # per-individual, non-overlapping (reduced) imputed ranges
  Imputed.GR = makeGRangesFromDataFrame(da_imputed, keep.extra.columns = TRUE)
  Imputed.GR.merged = Imputed.GR %>%
    split(.$name) %>%
    lapply(function(x) GenomicRanges::reduce(x)) %>%
    unlist()

  frag_recovery_list = list()
  for (ind in sample_ids) {
    wgs_ind = WGS.GR.merged[[ind]]
    imp_ind = Imputed.GR.merged[[ind]]

    frag_list = vector("list", length(wgs_ind))

    for (i in seq_along(wgs_ind)) {
      wgs_frag = wgs_ind[i]

      # all imputed fragments overlapping this WGS fragment
      hits_idx = subjectHits(findOverlaps(wgs_frag, imp_ind))
      hits = imp_ind[hits_idx]

      is_recovered = FALSE
      overlap_prop = 0
      hit_str = ""
      n_hits = 0
      extra_bp = 0
      extra_str = ""

      if (length(hits) > 0) {
        n_hits = length(hits)

        # total bp of the WGS fragment covered by imputed calls
        # imputed ranges are reduced per individual, so there is no double counting
        overlap_gr = GenomicRanges::pintersect(hits, wgs_frag)
        overlap_width = sum(width(overlap_gr))
        overlap_prop = overlap_width / width(wgs_frag)

        # flag as recovered if the covered fraction meets the threshold
        if (overlap_prop >= overlap_thresh) {
          is_recovered = TRUE
        }

        # overlapping imputed interval(s) as a comma-separated string
        hit_str = paste0(as.character(seqnames(hits)), ":", start(hits), "-", end(hits))
        if (length(hit_str) > 1) hit_str = paste(hit_str, collapse = ",")

        # imputed sequence extending beyond the WGS fragment
        extra_gr = GenomicRanges::setdiff(hits, wgs_frag)
        if (length(extra_gr) > 0) {
          extra_bp = sum(width(extra_gr))
          extra_str = paste0(as.character(seqnames(extra_gr)), ":", start(extra_gr), "-", end(extra_gr))
          if (length(extra_str) > 1) extra_str = paste(extra_str, collapse = ",")
        }
      }

      frag_list[[i]] = data.frame(
        ind = ind,
        chr = as.character(seqnames(wgs_frag)),
        start = start(wgs_frag),
        end = end(wgs_frag),
        width = width(wgs_frag),
        prop_recovered = overlap_prop,
        recovered = is_recovered,
        n_hits = n_hits,
        imputed_hit_str = hit_str,
        extra_bp = extra_bp,
        extra_str = extra_str,
        stringsAsFactors = FALSE
      )
    }
    frag_recovery_list[[ind]] = do.call(rbind, frag_list)
  }
  do.call(rbind, frag_recovery_list)
}

frag_recovery = compute_fragment_recovery(mxb_wgs_hc, mxb_imputed, unique(mxb_wgs_hc$name), 0.8)
# reported metric: a WGS fragment is recovered if it has >= 1 bp overlap with an imputed archaic segment
frag_recovery$overlap = FALSE
frag_recovery[which(frag_recovery$prop_recovered > 0), "overlap"] = TRUE
write.table(frag_recovery, out_file, col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

# % of HC WGS segments recovered, per individual and on average (99.8%)
recovery_ind = frag_recovery %>%
  group_by(ind) %>%
  summarise(frac_recovered = mean(overlap), .groups = "drop")
round(mean(recovery_ind$frac_recovered) * 100, 1)
