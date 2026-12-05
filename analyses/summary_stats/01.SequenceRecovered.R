### Written by Valeria Anorve-Garibay
# Summary statistics of the final MXB archaic tracts (main text)
# Total archaic sequence recovered before and after filtering in MXB, MXL and Pima and Maya (Fig. 1a, SI 6.1)
# Also writes the filtered 1KGP and HGDP hmmix calls used by the next scripts

library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/summary_stats")
MXB_RAW = file.path(HMMIX, "hg38_MXB-imputed_segments_raw.txt")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
TGP = file.path(HMMIX, "hg38_1000g_segments.txt")
HGDP = file.path(HMMIX, "hg38_HGDP_segments.txt")

# callable autosomal genome size (bp)
GENOME_SIZE = 2550757832

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# union of overlapping segments in Gb (start + 1 to go from 0-based BED to GRanges)
union_gb = function(da) {
  da$start = da$start + 1
  gr = makeGRangesFromDataFrame(da)
  sum(width(GenomicRanges::reduce(gr))) / 1e9
}

# MXB-imputed hmmix calls before filtering
mxb_raw = read.table(MXB_RAW, header = TRUE, sep = "\t")
mxb_raw = mxb_raw[which(mxb_raw$state == "Archaic"), ]
nrow(mxb_raw) # candidate archaic segments
mxb_raw_gr = makeGRangesFromDataFrame(transform(mxb_raw, start = start + 1))
length(GenomicRanges::disjoin(mxb_raw_gr)) # unique segments based on start-end positions
mxb_raw_gb = union_gb(mxb_raw)
mxb_raw_gb

# MXB final tracts (SI 4.3)
final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
nrow(final) # high-confidence archaic segments
final_gr = makeGRangesFromDataFrame(transform(final, start = start + 1))
length(GenomicRanges::disjoin(final_gr)) # unique segments based on start-end positions
final_gb = union_gb(final)
round(final_gb, 3) # Gb covered
round(final_gb * 1e9 / GENOME_SIZE * 100) # % of callable autosomal genome
prop.table(table(final$ND)) * 100

# 1000G and HGDP hmmix calls from Kerdoncuff et al.
tgp = read.table(TGP, header = TRUE)
tgp$data = "1000G"
hgdp = read.table(HGDP, header = TRUE)
hgdp$data = "HGDP"
hgdp_tgp = rbind(tgp, hgdp)
hgdp_tgp$length = hgdp_tgp$end - hgdp_tgp$start

# keep segments >= 40 kb and >= 10 admixpopvariants
hgdp_tgp_filtered = hgdp_tgp[which(hgdp_tgp$length >= 40000 & hgdp_tgp$admixpopvariants >= 10), ]
write.table(hgdp_tgp_filtered, file.path(OUT, "1KGP_HGDP_segments_filtered.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# MXL (1000G) and Pima and Maya (HGDP)
mxl = hgdp_tgp[which(hgdp_tgp$pop == "MXL"), ]
mxl_filtered = hgdp_tgp_filtered[which(hgdp_tgp_filtered$pop == "MXL"), ]
pima_maya = hgdp_tgp[which(hgdp_tgp$pop %in% c("Pima", "Maya")), ]
pima_maya_filtered = hgdp_tgp_filtered[which(hgdp_tgp_filtered$pop %in% c("Pima", "Maya")), ]

# Fig. 1a table
seq_recovered = data.frame(
  dataset = c("MXB", "MXL", "Pima and Maya"),
  n = c(length(unique(mxb_raw$name)), length(unique(mxl$name)), length(unique(pima_maya$name))),
  raw_gb = c(mxb_raw_gb, union_gb(mxl), union_gb(pima_maya)),
  filtered_gb = c(final_gb, union_gb(mxl_filtered), union_gb(pima_maya_filtered))
)
seq_recovered$filtered_genome_pct = round(seq_recovered$filtered_gb * 1e9 / GENOME_SIZE * 100)
seq_recovered
write.table(seq_recovered, file.path(OUT, "sequence_recovered.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

 
