#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --mem=20G

### Written by Valeria Anorve-Garibay

# inputs for 06.ArchaicSimilarity.py, per chromosome
# 1. HGDP Biaka individuals, bi-allelic SNPs (outgroup for the distance)
# 2. MXB-imputed genotypes (GT only) in the archaic regions inferred in the imputed data
# e.g. 'sbatch --array=1-22 05.PrepareSimilarityInputs.sh'

# paths
# HGDP WGS (GRCh38, statistically phased)
hgdp_vcf=/path/to/HGDP_GRCh38/hgdp_wgs.20190516.statphase.autosomes.vcf.gz
# Biaka individual IDs (column 1)
biaka_ids=/path/to/HGDP/Biaka.Individuals
biaka_path=/path/to/HGDP
# MXB-imputed (data_processing/modern_genomes/mxb_imputed/07.QC.sh)
mxb_imputed_path=/path/to/MXB-imputed/MXB_b151_b38_QC
# archaic regions inferred in the imputed data, merged across individuals (chrom, start, end)
archaic_regions=/path/to/MatchRateToArchaic/bed_files/Imputed_Fragments_all_MERGED-Raw.txt

# load modules
module load bcftools tabix

set -e  # stop script on first error

chrom=${SLURM_ARRAY_TASK_ID}

# 1. Biaka individuals, bi-allelic SNPs
bcftools view -r chr${chrom} $hgdp_vcf | \
    bcftools view -S <(cut -f1 $biaka_ids) | \
    bcftools view -m2 -M2 -v snps -Oz -o $biaka_path/hgdp_wgs.Biaka.chr${chrom}.bi_allelic.vcf.gz
tabix -p vcf $biaka_path/hgdp_wgs.Biaka.chr${chrom}.bi_allelic.vcf.gz

# 2. MXB-imputed genotypes in archaic regions
mkdir -p $mxb_imputed_path/Archaic_Regions_GT
bcftools view -R <(grep -w "chr${chrom}" $archaic_regions) \
    $mxb_imputed_path/MXB_5833.chr${chrom}.b151.numeric.rnamed.bi_allelic.QC_no_dups.vcf.gz | \
    bcftools annotate -x ^FORMAT/GT -Oz -o $mxb_imputed_path/Archaic_Regions_GT/MXB_5833.chr${chrom}.GT_ArchaicRegions.vcf.gz
tabix -p vcf $mxb_imputed_path/Archaic_Regions_GT/MXB_5833.chr${chrom}.GT_ArchaicRegions.vcf.gz
