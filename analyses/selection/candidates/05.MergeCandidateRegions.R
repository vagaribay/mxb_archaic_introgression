### Written by Valeria Anorve-Garibay
# Merges gene-overlapping candidate windows into candidate regions (SI 8.3)
# Overlapping or adjacent windows are merged into blocks
# Non-adjacent windows are grouped into one region when they overlap the same gene (gaps allowed)
# The span of a gene is taken from its first to its last candidate window

library(dplyr)
library(tidyr)
library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/selection")
CANDIDATES = file.path(OUT, "AI_candidate_windows_annotated.txt")

# gene-overlapping candidate windows, one row per window and gene
candidates = read.delim(CANDIDATES)
candidates = candidates[!is.na(candidates$gene_name), ]
nrow(candidates) # gene-overlapping candidate windows

candidates_long = candidates %>%
  separate_rows(gene_name, sep = ";") %>%
  mutate(gene_name = trimws(gene_name))

win = candidates_long %>% distinct(window_id, chrom, start, end)
win_gr = GRanges(win$chrom, IRanges(win$start, win$end))

# blocks: runs of overlapping or adjacent windows
adj = GenomicRanges::reduce(win_gr)
adj$adj_id = seq_along(adj)
h_adj = findOverlaps(win_gr, adj)
win$adj_id = adj$adj_id[subjectHits(h_adj)][order(queryHits(h_adj))]

# regions: windows and gene spans reduced together, so blocks sharing a gene are joined
gene_span = candidates_long %>%
  group_by(chrom, gene_name) %>%
  summarise(start = min(start), end = max(end), .groups = "drop")
gene_gr = GRanges(gene_span$chrom, IRanges(gene_span$start, gene_span$end))
regions = GenomicRanges::reduce(c(win_gr, gene_gr))
regions$region_id = seq_along(regions)
h_reg = findOverlaps(win_gr, regions)
win$region_id = regions$region_id[subjectHits(h_reg)][order(queryHits(h_reg))]

# windows -> blocks -> regions
blocks = candidates_long %>%
  left_join(win %>% dplyr::select(window_id, adj_id, region_id), by = "window_id") %>%
  group_by(region_id, chrom, adj_id) %>%
  summarise(
    block_start = min(start),
    block_end = max(end),
    n_windows = n_distinct(window_id),
    windows = paste(unique(window_id[order(start)]), collapse = ";"),
    genes = list(unique(gene_name)),
    .groups = "drop"
  ) %>%
  arrange(region_id, block_start)

merged = blocks %>%
  group_by(region_id, chrom) %>%
  summarise(
    region_start = min(block_start),
    region_end = max(block_end),
    n_blocks = n(),
    n_windows = sum(n_windows),
    blocks = paste0(chrom, ":", block_start, "-", block_end, collapse = " | "),
    windows = paste(windows, collapse = " | "),
    gaps = if (n() > 1) paste(block_start[-1] - block_end[-n()] - 1, collapse = ";") else NA_character_,
    genes = paste(sort(unique(unlist(genes))), collapse = ";"),
    .groups = "drop"
  ) %>%
  mutate(genomic_region = paste0(chrom, ":", region_start, "-", region_end),
         region_length = region_end - region_start + 1) %>%
  arrange(factor(chrom, levels = paste0("chr", 1:22)), region_start) %>%
  dplyr::select(genes, chrom, region_start, region_end, genomic_region, region_length,
                n_blocks, n_windows, blocks, windows, gaps)

nrow(merged) # candidate regions
sum(merged$n_windows) # should equal the number of gene-overlapping windows

write.table(merged, file.path(OUT, "AI_merged_candidate_regions.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

# regions for extracting JA-Net subwindows (BED, 0-based start)
write.table(data.frame(merged$chrom, merged$region_start - 1, merged$region_end, merged$genomic_region),
            file.path(OUT, "AI_merged_candidate_regions.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
