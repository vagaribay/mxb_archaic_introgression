### Written by Valeria Anorve-Garibay
# Annotates candidate windows for adaptive introgression with overlapping NCBI RefSeq genes (main text, SI 8.1, Fig. 3a)
# A gene overlaps a window if it intersects it by at least 1 bp
# RefSeq genes genome-wide from the UCSC Table Browser (hg38, NCBI RefSeq track, refGene table joined with kgXref)
# Fields: refGene name, chrom, txStart, txEnd and kgXref geneSymbol, refseq, description
# Transcripts with "n/a" annotation (no kgXref match) are removed

library(dplyr)
library(GenomicRanges)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/selection")
CANDIDATES = file.path(OUT, "AI_candidate_windows.txt")
REFSEQ = file.path(OUT, "NCBI_refseq_genome.txt")

candidates = read.delim(CANDIDATES)

genes_refseq = read.table(REFSEQ, sep = "\t", header = FALSE, quote = "")
colnames(genes_refseq) = c("t_id", "chrom", "start", "end", "gene_name", "id", "annot")
genes_refseq = genes_refseq[!grepl("n/a", genes_refseq$annot), ]
genes_refseq.gr = makeGRangesFromDataFrame(genes_refseq, keep.extra.columns = TRUE)

# one row per window with all overlapping genes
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
nrow(candidates) # candidate windows
sum(!is.na(candidates$gene_name)) # candidate windows overlapping genes

write.table(candidates, file.path(OUT, "AI_candidate_windows_annotated.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
