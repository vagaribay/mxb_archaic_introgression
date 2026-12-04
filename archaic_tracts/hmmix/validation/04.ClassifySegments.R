### Written by Valeria Anorve-Garibay

# Classify imputed archaic segments vs WGS into three categories (SI 4.1)
# 1. Archaic Shared: imputed introgressed segments that overlap an introgressed segment in the WGS data
#    (using the unfiltered WGS archaic calls)
# 2. Archaic New: imputed introgressed segments with no overlap with any WGS introgressed segment
# 3. Non-archaic: regions where no introgression was inferred in the imputed data of the 50 individuals with WGS,
#    restricted to >= 40 kb and to the hg38 callable genome, excluding centromeres, short arms and heterochromatin
# outputs: per-individual bed files (input for 06.ArchaicSimilarity.py), ImputedFragments-Raw.txt and FragmentsInImputed-Human.bed

library(dplyr)
library(GenomicRanges)
library(rtracklayer)

# paths
hmmix_dir = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix"
out_dir = file.path(hmmix_dir, "WGS-Imputed-Comparison")
# hg38 AGP file (short arms, heterochromatin) and centromeres
hg38_agp_file = "~/Desktop/projects/mxb-archaic-introgression/data/hg38.agp"
hg38_centromeres_file = "~/Desktop/projects/mxb-archaic-introgression/data/human_hg38_centromeres.bed"
# hg38 callable mask (1KGP strict mask)
callable_mask_file = "/Users/valeriaanorve-garibay/Downloads/20160622.allChr.mask.bed"

# imputed archaic segments
mxb_imputed = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_imputed = mxb_imputed[which(mxb_imputed$state == "Archaic"),]

# WGS archaic segments
mxb_wgs = read.table(file.path(hmmix_dir, "hg38_MXB-WGS_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_wgs = mxb_wgs[which(mxb_wgs$state == "Archaic"),]

# restrict the imputed set to the individuals with WGS, so Shared/New is computed within each individual
MXB_WGS_IDs = unique(mxb_wgs$name)
mxb_imputed_ind = mxb_imputed[mxb_imputed$name %in% MXB_WGS_IDs,]

# per-individual, non-overlapping (reduced) imputed ranges
Imputed.GR = makeGRangesFromDataFrame(mxb_imputed_ind, keep.extra.columns = TRUE)
Imputed.GR.merged = Imputed.GR %>%
  split(.$name) %>%
  lapply(function(x) GenomicRanges::reduce(x)) %>%
  unlist()

# per-individual, non-overlapping (reduced) WGS ranges
WGS.GR = makeGRangesFromDataFrame(mxb_wgs, keep.extra.columns = TRUE)
WGS.GR.merged = WGS.GR %>%
  split(.$name) %>%
  lapply(function(x) GenomicRanges::reduce(x)) %>%
  unlist()

# 1-2. Archaic Shared and Archaic New
out_files = data.frame()
for (ind in MXB_WGS_IDs) {
  imputed_gr_ind = Imputed.GR.merged[[ind]]
  wgs_gr_ind = WGS.GR.merged[[ind]]

  # imputed fragments overlapping a WGS fragment (>= 1 bp) are "Shared"
  hits = findOverlaps(imputed_gr_ind, wgs_gr_ind, minoverlap = 1)
  is_shared = logical(length(imputed_gr_ind))
  is_shared[unique(queryHits(hits))] = TRUE
  mcols(imputed_gr_ind)$label = ifelse(is_shared, "Shared", "New")
  mcols(imputed_gr_ind)$ind = ind

  out = as.data.frame(imputed_gr_ind)
  out = out[, c("seqnames", "start", "end", "label", "ind")]
  colnames(out) = c("chrom", "start", "end", "label", "ind")
  out$SEGMENT_ID = paste0(out$chrom, "_", out$start, "_", out$end)
  out.file = file.path(out_dir, "bed_files", paste0(ind, "_FragmentsInImputed-Raw.bed"))
  write.table(out, out.file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  out_files = rbind(out_files, out)
}
write.table(out_files, file.path(out_dir, "ImputedFragments-Raw.txt"), col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)

# 3. Non-archaic regions
# regions called Human in the imputed data and never called Archaic in the imputed data of the 50 individuals with WGS
mxb_imputed = read.table(file.path(hmmix_dir, "hg38_MXB-imputed_segments_raw.txt"), header = TRUE, sep = "\t")
mxb_imputed.human = mxb_imputed[which(mxb_imputed$state == "Human"),]
mxb_imputed.human = mxb_imputed.human[mxb_imputed.human$chrom != "chrX",]
Imputed.Human.GR = makeGRangesFromDataFrame(mxb_imputed.human, keep.extra.columns = TRUE)

# archaic segments in the imputed data of the 50 individuals with WGS, used to subtract any introgressed region
mxb_imputed.archaic = mxb_imputed[which(mxb_imputed$state == "Archaic"),]
mxb_imputed.archaic = mxb_imputed.archaic[mxb_imputed.archaic$name %in% MXB_WGS_IDs,]
Imputed.Archaic.GR = makeGRangesFromDataFrame(mxb_imputed.archaic, keep.extra.columns = TRUE)

# Human regions minus archaic segments of the 50 individuals
Human_Regions = GenomicRanges::setdiff(reduce(Imputed.Human.GR), reduce(Imputed.Archaic.GR))

# exclude centromeres, short arms and heterochromatin
hg38.agp = read.table(hg38_agp_file, sep = "\t", header = FALSE)
colnames(hg38.agp) = c("chrom", "start", "end", "V4", "V5", "V6", "type", "V8", "V9")
hg38.agp = hg38.agp[!grepl("^chrX|^chrY", hg38.agp$chrom), ]

# short arms
hg38.short_arm = hg38.agp[hg38.agp$type == "short_arm",]
hg38.short_arm_gr = reduce(makeGRangesFromDataFrame(hg38.short_arm))

# heterochromatin
hg38.heterochromatin = hg38.agp[hg38.agp$type == "heterochromatin",]
hg38.heterochromatin_gr = reduce(makeGRangesFromDataFrame(hg38.heterochromatin))

# centromeres
hg38.centromeres = read.table(hg38_centromeres_file, header = FALSE)
colnames(hg38.centromeres) = c("chrom", "start", "end", "V4")
hg38.centromeres = hg38.centromeres[!(hg38.centromeres$chrom %in% c("chrX", "chrY")), ]
hg38.centromeres_gr = reduce(makeGRangesFromDataFrame(hg38.centromeres))

bad_regions = c(
  hg38.centromeres_gr,
  hg38.short_arm_gr,
  hg38.heterochromatin_gr
)

# drop regions overlapping bad regions, then keep only those >= 40 kb
Human_Regions.new = subsetByOverlaps(Human_Regions, bad_regions, invert = TRUE)
Human_Regions.new.out = Human_Regions.new[width(Human_Regions.new) >= 40000]

# keep only regions overlapping the hg38 callable mask
callable_mask = rtracklayer::import(callable_mask_file)
Human_Regions.clean = subsetByOverlaps(Human_Regions.new.out, callable_mask)

# bed-like table ordered by chromosome and start
Human_Regions.clean.da = data.frame(
  chr = as.character(seqnames(Human_Regions.clean)),
  start = start(Human_Regions.clean),
  end = end(Human_Regions.clean),
  label = "Human"
)
chr_levels = paste0("chr", 1:22)
Human_Regions.clean.da = Human_Regions.clean.da %>%
  mutate(chr = factor(chr, levels = chr_levels)) %>%
  arrange(chr, start)
write.table(Human_Regions.clean.da, file.path(out_dir, "bed_files/FragmentsInImputed-Human.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
