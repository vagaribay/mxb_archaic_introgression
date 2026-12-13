### Written by Valeria Anorve-Garibay
# Archaic SNPs (SI 4.3) in the TPCN2 candidate region for adaptive introgression, chr11:69040001-69120000 (SI 10.1)
# From selection/allele_frequencies/01.ArchaicSNPsInRegions.R

library(data.table)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
OUT = file.path(BASE, "output/association")

REGION = "chr11:69040001-69120000"

snps = fread(file.path(BASE, "output/selection/allele_frequencies/archaic_snps_in_candidate_regions.txt"))
tp = snps[genomic_region == REGION][order(POS)]

# frequencies oriented to the archaic allele
tp[, archaic_freq_afr := fifelse(archaic_allele == ALT, ALT_FREQ_afr, 1 - ALT_FREQ_afr)]
tp[, archaic_freq_mxb := fifelse(archaic_allele == ALT, ALT_FREQ_ooa, 1 - ALT_FREQ_ooa)]
tp[, archaic_source := fifelse(n_only, "Neanderthal", fifelse(d_only, "Denisovan", "shared"))]

# SI 10.1: 17 archaic SNPs spanning 59.1 kb (chr11:69053358-69112484), 16 Neanderthal-specific and 1 shared, all < 1% in Africans
nrow(tp)
tp[, .(start = min(POS), end = max(POS), span_kb = round((max(POS) - min(POS)) / 1000, 1))]
tp[, .N, by = archaic_source]
range(tp$archaic_freq_afr)
range(tp$archaic_freq_mxb)
tp[, .(CHROM, POS, REF, ALT, archaic_allele, archaic_source, archaic_freq_afr = round(archaic_freq_afr, 4), archaic_freq_mxb = round(archaic_freq_mxb, 3))]

fwrite(tp[, .(CHROM, POS, REF, ALT, archaic_allele, archaic_source, archaic_freq_afr, archaic_freq_mxb)],
       file.path(OUT, "TPCN2_archaic_snps.txt"), sep = "\t")

HG19 = "/Users/valeriaanorve-garibay/Downloads/hglft_genome_5890a_f04280.bed"
# hg19 positions of the 16 Neanderthal-specific SNPs for the ancient genomes (SI 10.3)
# UCSC liftOver (hg38 to hg19)
hg19 = fread(HG19, header = FALSE, col.names = c("CHROM", "start", "POS_hg19", "name", "score"))
hg19[, POS := as.integer(sub(".*:([0-9]+)-.*", "\\1", name))]
tp = merge(tp, hg19[, .(CHROM, POS, POS_hg19)], by = c("CHROM", "POS"), all.x = TRUE)
tp[archaic_source == "Neanderthal", .(CHROM, POS, POS_hg19)]

fwrite(tp[archaic_source == "Neanderthal", .(CHROM, POS, POS_hg19, REF, ALT, archaic_allele)],
       file.path(OUT, "TPCN2_neanderthal_snps_hg19.txt"), sep = "\t")
