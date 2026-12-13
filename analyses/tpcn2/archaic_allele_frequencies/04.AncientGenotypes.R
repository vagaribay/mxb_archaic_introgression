#!/bin/bash
#SBATCH --time=00:30:00
#SBATCH --account=ccmb-condo
#SBATCH --mem=4G
#SBATCH -o 04.AncientGenotypes.out

### Written by Valeria Anorve-Garibay
# Genotypes at the 16 Neanderthal-specific SNPs at TPCN2 in the 45 ancient individuals (SI 10.3, Supplementary Table 7)
# The ancient VCF is in hg19 with contig 11, positions lifted over with UCSC liftOver (01.IdentifyArchaicSNPs.R)
# REF/ALT in hg19 match hg38 at all 16 SNPs and the Neanderthal allele is the ALT

module load bcftools

# paths
DIR=/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/tpcn2_haplotype/ancient_freq
VCF=${DIR}/NEW_AMERICAS_SIBERIA_DATASET_UPDATED_chr11_67.8-69.9Mb.vcf.gz
META=${DIR}/Supplementary_Table_7.csv
SNPS=${DIR}/TPCN2_neanderthal_snps_hg19.txt # from 01.IdentifyArchaicSNPs.R

cd ${DIR}

# 45 individuals (Used ID, first column)
cut -d, -f1 ${META} | tail -n +2 > ancient_45.txt
bcftools query -l ${VCF} | grep -wFf ancient_45.txt | wc -l # 45

# hg19 positions (CHROM without chr, POS_hg19 is column 3)
awk -v OFS='\t' 'NR > 1 {sub("chr", "", $1); print $1, $3}' ${SNPS} > neanderthal_snps_hg19.pos

bcftools view -R neanderthal_snps_hg19.pos -S ancient_45.txt ${VCF} \
  | bcftools norm -m -any -Oz -o ancient_45_neanderthal_snps_hg19.vcf.gz
bcftools index -t ancient_45_neanderthal_snps_hg19.vcf.gz

# genotypes, one row per position and one column per individual
bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' ancient_45_neanderthal_snps_hg19.vcf.gz \
  | sed '1s/# //; 1s/\[[0-9]*\]//g; 1s/:GT//g' > TPCN2_neanderthal_snps_ancient_GT.txt
wc -l TPCN2_neanderthal_snps_ancient_GT.txt # 17 (header + 16)
