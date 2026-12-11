### Written by Valeria Anorve-Garibay
# Archaic alleles within the candidate regions retained after the JA-Net filter (SI 8.4)
# Archaic alleles from archaic_tracts/hmmix/filtering/10.ArchaicSNPs.py (fixed version)
# Writes the positions for bcftools (03) and the sample lists for each group

library(data.table)
library(GenomicRanges)
library(kgp)

# paths
BASE = "/Users/valeriaanorve-garibay/desktop/projects/mxb-archaic-introgression"
SEL = file.path(BASE, "output/selection")
OUT = file.path(SEL, "allele_frequencies")
REGIONS = file.path(SEL, "AI_merged_candidate_regions_JA-Net.txt")
ARCHAIC_SNPS = file.path(BASE, "output/archaic_snp_counts/MXB-imputed-clean")
FINAL_TRACTS = file.path(BASE, "output/hmmix/1KGP_HGDP_MXB_MCPS_hmmix/MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt")
WGS_IDS = file.path(BASE, "data/MXB-WGS.SAMPLE_ID")

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# candidate regions retained after the JA-Net filter (07)
regions = unique(fread(REGIONS)[, .(genomic_region, genes, average_prop)])
regions[, c("chrom", "region_start", "region_end") := tstrsplit(genomic_region, "[:-]")]
regions[, `:=`(region_start = as.integer(region_start), region_end = as.integer(region_end))]
nrow(regions) # 109

# archaic alleles inside the regions
files = list.files(ARCHAIC_SNPS, full.names = TRUE, pattern = "ArchaicSNP-List.txt")
snps = rbindlist(lapply(files, fread), fill = TRUE)
ov = findOverlaps(GRanges(snps$CHROM, IRanges(snps$POS, snps$POS)),
                  GRanges(regions$chrom, IRanges(regions$region_start, regions$region_end)))
snps_regions = snps[queryHits(ov), .(CHROM, POS, REF, ALT, archaic_allele, n_only, d_only, shared)]
snps_regions[, `:=`(genomic_region = regions$genomic_region[subjectHits(ov)], genes = regions$genes[subjectHits(ov)])]
nrow(snps_regions) # archaic alleles in candidate regions
fwrite(snps_regions, file.path(OUT, "archaic_snps_in_candidate_regions.txt"), sep = "\t")

# positions for bcftools view -R
positions = unique(snps_regions[, .(CHROM, POS)])
positions = positions[order(factor(CHROM, levels = paste0("chr", 1:22)), POS)]
fwrite(positions, file.path(OUT, "archaic_snps_in_candidate_regions.pos"), sep = "\t", col.names = FALSE)

# sample lists
wgs_ids = fread(WGS_IDS, header = FALSE)$V1
mxb_ids = unique(fread(FINAL_TRACTS, select = "name")$name)
kgpe = data.frame(kgpe)
samples = list(
  MXB_WGS = wgs_ids,
  MXB = setdiff(mxb_ids, wgs_ids),
  MXL = kgpe$id[kgpe$pop == "MXL"],
  EUR = kgpe$id[kgpe$region == "Europe"],
  EAS = kgpe$id[kgpe$region == "East Asia"]
)
sapply(samples, length) # MXB_WGS 50, MXB 5,783
for (s in names(samples)) {
  writeLines(as.character(samples[[s]]), file.path(OUT, paste0(s, "_samples.txt")))
}
