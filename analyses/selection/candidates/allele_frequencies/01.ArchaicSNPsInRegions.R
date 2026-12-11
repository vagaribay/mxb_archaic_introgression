### Written by Valeria Anorve-Garibay
# Candidate windows for adaptive introgression (main text, SI 8.1, Fig. 3a)
# U20 is the maximum of the Neanderthal-specific, Denisovan-specific and shared archaic allele counts per 40 kb window (01.U20.R)
# Candidates are windows with U20 above the genome-wide 99th percentile and archaic-tract frequency > 20%
# Archaic-tract frequency is the number of haplotypes with a final hmmix tract overlapping the window (>= 1 bp) over all haplotypes
# Candidate windows are annotated with overlapping NCBI RefSeq genes

library(data.table)
library(dplyr)
library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
HMMIX = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix")
OUT = file.path(BASE, "output/selection")
U20 = file.path(OUT, "U20_AFR_MXB_Neanderthal_Denisova_40kbwindows.txt")
WINDOWS = file.path(OUT, "hg38_windows_40kb.txt")
FINAL_TRACTS = file.path(HMMIX, "MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
#REFSEQ = file.path(BASE, "output/joint_lai/analysis/refseq_ai_candidates_to_test_for_lai.txt")

U20_QUANTILE = 0.99
FREQ_THRESHOLD = 0.2

# U20 per window, labeled by the category with the highest count
regions = read.table(U20, header = TRUE)
regions$U = pmax(regions$n_uniq, regions$d_uniq, regions$shared, na.rm = TRUE)
regions$window_id = paste(regions$chrom, regions$start, regions$end, sep = "_")

labels_vec = c("Neanderthal-specific", "Denisovan-specific", "Shared")
regions$label = apply(regions[, c("n_uniq", "d_uniq", "shared")], 1, function(x) {
  winners = which(x == max(x, na.rm = TRUE))
  if (length(winners) == 1) labels_vec[winners] else "Ambiguous"
})

th = quantile(regions$U, probs = 0.99, na.rm = TRUE)
th # U20 99th percentile

# archaic-tract frequency in the same 40 kb windows
windows_40kb = makeGRangesFromDataFrame(read.delim(WINDOWS))

final = read.table(FINAL_TRACTS, header = TRUE, sep = "\t")
final$hap_id = paste0(final$name, "_", final$haplotype)
n_haps = 2 * length(unique(final$name))
n_haps # 2 x 5,833

final.gr = makeGRangesFromDataFrame(final, keep.extra.columns = TRUE)
hits = findOverlaps(windows_40kb, final.gr)
hap_counts = data.table(window_idx = queryHits(hits), hap_id = final.gr$hap_id[subjectHits(hits)])[
  , .(hap_count = uniqueN(hap_id)), by = window_idx]
windows_40kb$hap_count = 0L
windows_40kb$hap_count[hap_counts$window_idx] = hap_counts$hap_count
tract_freq = as.data.frame(windows_40kb)
tract_freq$freq = tract_freq$hap_count / n_haps
tract_freq$window_id = paste(tract_freq$seqnames, tract_freq$start, tract_freq$end, sep = "_")

regions = regions %>%
  left_join(tract_freq[, c("window_id", "freq")], by = "window_id")
sum(is.na(regions$freq)) # should be 0

# candidates: U20 above the 99th percentile and archaic-tract frequency > 20%
regions$is_candidate = regions$U > th & regions$freq > FREQ_THRESHOLD
candidates = regions[which(regions$is_candidate), ]

summary(regions$U)
summary(regions$freq)
sum(regions$U > th)               # windows above the U20 threshold
sum(regions$freq > 0.2)           # windows above the tract frequency threshold

# old U20 file, same candidate rules with the new tract frequency
old = read.table(file.path(BASE, "output/ai_site_stats/U20/U20_AFR_MXB_Neanderthal_Denisova_40kbwindows.txt"), header = TRUE)
old$U_old = pmax(old$n_uniq, old$d_uniq, old$shared, na.rm = TRUE)
old$window_id = paste(old$chrom, old$start, old$end, sep = "_")
nrow(old); nrow(regions)
sum(old$window_id %in% regions$window_id)   # do the windows match?
quantile(old$U_old, 0.99)
cmp = merge(old[, c("window_id", "U_old")], regions[, c("window_id", "U", "freq")], by = "window_id")
cor(cmp$U_old, cmp$U)
summary(cmp$U - cmp$U_old)
sum(cmp$U_old > quantile(old$U_old, 0.99) & cmp$freq > 0.2)   # old U20 + new tract freq









# ties are between Neanderthal-specific and shared counts, assigned to shared
table(candidates$label)
ambiguous = candidates[candidates$label == "Ambiguous", c("n_uniq", "d_uniq", "shared")]
table(ambiguous$n_uniq == ambiguous$shared & ambiguous$n_uniq > ambiguous$d_uniq) # should all be TRUE
candidates$label[candidates$label == "Ambiguous"] = "Shared"
table(candidates$label) # main text: 369 Neanderthal-specific, 6 Denisovan-specific, 51 shared

# windows above the 99.99th percentile of U20 or archaic-tract frequency, labeled in Fig. 3a
th_u_9999 = quantile(regions$U, probs = 0.9999, na.rm = TRUE)
th_f_9999 = quantile(regions$freq, probs = 0.9999, na.rm = TRUE)
candidates$highlight = candidates$U > th_u_9999 | candidates$freq > th_f_9999

# overlapping RefSeq genes, one row per window
genes_refseq = read.table(REFSEQ, sep = "\t", header = FALSE, quote = "")
colnames(genes_refseq) = c("t_id", "chrom", "start", "end", "gene_name", "id", "annot")
genes_refseq = genes_refseq[!grepl("n/a", genes_refseq$annot), ]
genes_refseq.gr = makeGRangesFromDataFrame(genes_refseq, keep.extra.columns = TRUE)

candidates.gr = makeGRangesFromDataFrame(candidates, keep.extra.columns = TRUE)
hits = findOverlaps(candidates.gr, genes_refseq.gr)
window2gene = unique(data.frame(
  window_id = candidates.gr$window_id[queryHits(hits)],
  gene_name = genes_refseq.gr$gene_name[subjectHits(hits)]
)) %>%
  group_by(window_id) %>%
  summarise(gene_name = paste(unique(gene_name), collapse = ";"), .groups = "drop")

candidates = candidates %>%
  left_join(window2gene, by = "window_id")
sum(!is.na(candidates$gene_name)) # candidate windows overlapping genes

write.table(regions, file.path(OUT, "U20_tract_freq_40kb_windows.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(candidates, file.path(OUT, "AI_candidate_windows.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# candidate windows for JA-Net
candidates_bed = as.data.frame(sort(makeGRangesFromDataFrame(candidates)))[, 1:3]
write.table(candidates_bed, file.path(OUT, "AI_candidate_windows.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
