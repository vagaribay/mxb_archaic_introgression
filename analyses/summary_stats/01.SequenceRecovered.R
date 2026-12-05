library(GenomicRanges)
> # paths
> BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
> HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
> OUT = file.path(BASE, "output/summary_stats")
> MXB_RAW = file.path(HMMIX, "hg38_MXB-imputed_segments_raw.txt")
> FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
> TGP = file.path(HMMIX, "hg38_1000g_segments.txt")
> HGDP = file.path(HMMIX, "hg38_HGDP_segments.txt")
> # callable autosomal genome size (bp)
> GENOME_SIZE = 2550757832
> dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
> OUT
[1] "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression/output/summary_stats"
> # union of overlapping segments in Gb (start + 1 to go from 0-based BED to GRanges)
> union_gb = function(da) {
+   da$start = da$start + 1
+   gr = makeGRangesFromDataFrame(da)
+   sum(width(GenomicRanges::reduce(gr))) / 1e9
+ }
> # MXB-imputed hmmix calls before filtering
> mxb_raw = read.table(MXB_RAW, header = TRUE, sep = "\t")
> mxb_raw = mxb_raw[which(mxb_raw$state == "Archaic"), ]
> nrow(mxb_raw) # candidate archaic segments
[1] 12459502
> length(unique(paste0(mxb_raw$chrom, "_", mxb_raw$start, "_", mxb_raw$end))) # unique segments
[1] 1288114
> mxb_raw_gb = union_gb(mxb_raw)
> mxb_raw_gb
[1] 1.513814
> # MXB final tracts (SI 4.3)
> final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
> nrow(final) # high-confidence archaic segments
[1] 2485541
> length(unique(paste0(final$chrom, "_", final$start, "_", final$end))) # unique segments
[1] 307769
> final_gb = union_gb(final)
> round(final_gb, 3) # Gb covered
[1] 0.705
> round(final_gb * 1e9 / GENOME_SIZE * 100) # % of callable autosomal genome
[1] 28
> prop.table(table(final$ND)) * 100

  Ambiguous   Denisovan Neanderthal 
  10.137189    2.860544   87.002266 
> # 1000G and HGDP hmmix calls from Kerdoncuff et al.
> tgp = read.table(TGP, header = TRUE)
> tgp$data = "1000G"
> hgdp = read.table(HGDP, header = TRUE)
> hgdp$data = "HGDP"
> hgdp_tgp = rbind(tgp, hgdp)
> hgdp_tgp$length = hgdp_tgp$end - hgdp_tgp$start
> # keep segments >= 40 kb and >= 10 admixpopvariants
> hgdp_tgp_filtered = hgdp_tgp[which(hgdp_tgp$length >= 40000 & hgdp_tgp$admixpopvariants >= 10), ]
> write.table(hgdp_tgp_filtered, file.path(OUT, "1KGP_HGDP_segments_filtered.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
> # MXL (1000G) and Pima and Maya (HGDP)
> mxl = hgdp_tgp[which(hgdp_tgp$pop == "MXL"), ]
> mxl_filtered = hgdp_tgp_filtered[which(hgdp_tgp_filtered$pop == "MXL"), ]
> pima_maya = hgdp_tgp[which(hgdp_tgp$pop %in% c("Pima", "Maya")), ]
> pima_maya_filtered = hgdp_tgp_filtered[which(hgdp_tgp_filtered$pop %in% c("Pima", "Maya")), ]
> # Fig. 1a table
> seq_recovered = data.frame(
+   dataset = c("MXB", "MXL", "Pima and Maya"),
+   n = c(length(unique(mxb_raw$name)), length(unique(mxl$name)), length(unique(pima_maya$name))),
+   raw_gb = c(mxb_raw_gb, union_gb(mxl), union_gb(pima_maya)),
+   filtered_gb = c(final_gb, union_gb(mxl_filtered), union_gb(pima_maya_filtered))
+ )
> seq_recovered$filtered_genome_pct = round(seq_recovered$filtered_gb * 1e9 / GENOME_SIZE * 100)
> seq_recovered
        dataset    n   raw_gb filtered_gb filtered_genome_pct
1           MXB 5833 1.513814    0.705397                  28
2           MXL   97 0.964398    0.639776                  25
3 Pima and Maya   34 0.560925    0.349979                  14
> write.table(seq_recovered, file.path(OUT, "sequence_recovered.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
> 
