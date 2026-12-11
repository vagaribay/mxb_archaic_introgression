#!/bin/bash
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --account=ccmb-condo
#SBATCH -o 02.GroupFrequencies.out

### Written by Valeria Anorve-Garibay
# Allele frequencies at the archaic alleles in candidate regions for each group (SI 8.4)
# MXB-WGS: the 50 MXB whole genomes (SI 1)
# MXB: MXB-imputed without the 50 MXB-WGS individuals
# MXL, EUR and EAS: 1KGP panel
# AF is the ALT allele frequency, oriented to the archaic allele in 03

module load bcftools

# paths
KGP_DIR=/users/vanorveg/data/data/modern_genomes/1000genomes_GRCh38
MXB_DIR=/users/vanorveg/data/vanorveg/mx-archaic-introgression/modern_genomes/MXB/MXB-imputed/MXB_b151_b38_QC
WGS_DIR=/users/vanorveg/data/data/IndigenousMXB/VCF_QC/phased_panel
DIR=/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/allele_frequencies
POS=${DIR}/archaic_snps_in_candidate_regions.pos

cd ${DIR}

# frequencies for a sample list (or all samples if none) from one VCF
freq() {
  local vcf=$1 samples=$2
  local sample_opt=""
  if [ -n "${samples}" ]; then sample_opt="-S ${samples} --force-samples"; fi
  bcftools view -R ${POS} ${sample_opt} -Ou ${vcf} \
    | bcftools +fill-tags -- -t AC,AN,AF \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/AF\n'
}

for group in MXB_WGS MXB MXL EUR EAS; do
  > ${group}_archaic_snps_freq.txt
done

for chrom in {1..22}; do
  kgp=${KGP_DIR}/1kGP.chr${chrom}.phased_panel.QC.vcf.gz
  mxb=${MXB_DIR}/MXB_5833.chr${chrom}.b151.numeric.rnamed.bi_allelic.QC_no_dups.vcf.gz
  wgs=${WGS_DIR}/indigenous_mxb_filtered_SNPs_GRCh38.chr${chrom}.QC.vcf.gz

  freq ${wgs} "" >> MXB_WGS_archaic_snps_freq.txt
  freq ${mxb} MXB_samples.txt >> MXB_archaic_snps_freq.txt
  for group in MXL EUR EAS; do
    freq ${kgp} ${group}_samples.txt >> ${group}_archaic_snps_freq.txt
  done
  echo "chr${chrom} done"
done

for group in MXB_WGS MXB MXL EUR EAS; do
  echo "${group}: $(wc -l < ${group}_archaic_snps_freq.txt) sites"
done
