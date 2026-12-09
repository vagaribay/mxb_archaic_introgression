### Written by Valeria Anorve-Garibay
# U20 per non-overlapping 40 kb window (SI 8.1)
# U_AFR,MXB,ARC(1%, 20%, 100%): archaic alleles at < 1% in African individuals and > 20% in MXB
# counted separately for Neanderthal-specific (n_only), Denisovan-specific (d_only) and shared archaic alleles
# Archaic alleles from archaic_tracts/hmmix/filtering/10.ArchaicSNPs.py (fixed version)
# Every archaic allele is < 1% in Africans by definition, so the allele passing w is always the archaic allele

library(GenomicRanges)
library(karyoploteR)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
ARCHAIC_SNPS = file.path(BASE, "output/archaic_snp_counts/MXB-imputed-clean")
OUT = file.path(BASE, "output/selection")

W = 0.01
X = 0.20

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# non-overlapping 40 kb windows across autosomes (also used for archaic-tract frequency in 02)
chrom_lengths = seqlengths(getGenome("hg38"))[paste0("chr", 1:22)]
windows_40kb = as.data.frame(tileGenome(seqlengths = chrom_lengths, tilewidth = 40000, cut.last.tile.in.chrom = TRUE))[, 1:3]
colnames(windows_40kb) = c("chrom", "start", "end")
# chrom as character, a factor would index archaic_split by level number instead of name
windows_40kb$chrom = as.character(windows_40kb$chrom)
write.table(windows_40kb, file.path(OUT, "hg38_windows_40kb.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

files = list.files(ARCHAIC_SNPS, full.names = TRUE, pattern = "ArchaicSNP-List.txt")
length(files) # 22
snps = do.call(rbind, lapply(files, read.table, header = TRUE, sep = "\t"))
for (col in c("n_only", "d_only", "shared")) {
  snps[[col]] = as.logical(snps[[col]])
}

# U_ABCD(w, x, y, z) per window, A = Africans (ALT_FREQ_afr) and B = MXB (ALT_FREQ_ooa)
compute_U = function(da, windows, w, x) {
  archaic_split = split(da, da$CHROM)
  res_list = lapply(split(windows, windows$chrom), function(subset) {
    archaic_subset = archaic_split[[as.character(unique(subset$chrom))]]
    if (is.null(archaic_subset)) return(NULL)
    window_stats = lapply(seq_len(nrow(subset)), function(i) {
      snps_in_window = archaic_subset[archaic_subset$POS >= subset$start[i] & archaic_subset$POS <= subset$end[i], ]
      if (nrow(snps_in_window) == 0) {
        return(c(n_uniq = 0, d_uniq = 0, shared = 0))
      }
      A_alt_freq = snps_in_window$ALT_FREQ_afr
      B_alt_freq = snps_in_window$ALT_FREQ_ooa
      # REF or ALT below w in Africans and above x in MXB
      U_ref = ((1 - A_alt_freq) < w) & ((1 - B_alt_freq) > x)
      U_alt = (A_alt_freq < w) & (B_alt_freq > x)
      U_sites = U_ref | U_alt
      c(n_uniq = sum(snps_in_window$n_only[U_sites], na.rm = TRUE),
        d_uniq = sum(snps_in_window$d_only[U_sites], na.rm = TRUE),
        shared = sum(snps_in_window$shared[U_sites], na.rm = TRUE))
    })
    window_stats = do.call(rbind, window_stats)
    subset$n_uniq = window_stats[, "n_uniq"]
    subset$d_uniq = window_stats[, "d_uniq"]
    subset$shared = window_stats[, "shared"]
    subset
  })
  out = do.call(rbind, Filter(Negate(is.null), res_list))
  rownames(out) = NULL
  out
}

res = compute_U(da = snps, windows = windows_40kb, w = W, x = X)
nrow(res) # windows
summary(pmax(res$n_uniq, res$d_uniq, res$shared))

write.table(res, file.path(OUT, "U20_AFR_MXB_Neanderthal_Denisova_40kbwindows.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
