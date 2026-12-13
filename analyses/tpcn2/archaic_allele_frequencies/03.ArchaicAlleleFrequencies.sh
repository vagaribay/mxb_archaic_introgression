#!/bin/bash
#SBATCH --time=01:00:00
#SBATCH --account=ccmb-condo
#SBATCH --mem=8G
#SBATCH -o 03.ArchaicAlleleFrequencies.out

### Written by Valeria Anorve-Garibay
# Allele frequencies at the 16 Neanderthal-specific SNPs at TPCN2 in present-day individuals (SI 10.2)
# 1KGP: EUR and EAS (superpopulations), MXL, PEL, CLM and PUR
# HGDP: Pima, Maya, Karitiana and Surui
# MXB: all 5,833 MXB individuals (MXB-imputed), and the 50 MXB-WGS as a check
# AFR frequencies are already in the archaic SNP list (01.IdentifyArchaicSNPs.R)
# Multiallelic sites are split so that the archaic allele keeps its own record (e.g. chr11:69075544 is G>C,A in HGDP)
# all VCFs use chr11 as the contig name
# then 03.ArchaicAlleleFrequencies.py polarizes the frequencies to the archaic allele

module load bcftools

# paths
KGP=/users/vanorveg/data/data/modern_genomes/1000genomes_GRCh38/1kGP.chr11.phased_panel.QC.vcf.gz
KGP_PED=/users/vanorveg/data/data/modern_genomes/1000genomes_GRCh38/20130606_g1k_3202_samples_ped_population.txt
HGDP=/users/vanorveg/data/data/modern_genomes/HGDP_GRCh38/hgdp_wgs.20190516.statphase.chr11.vcf.gz
HGDP_META=/users/vanorveg/data/data/modern_genomes/HGDP_GRCh38/hgdp_wgs.20190516.metadata.txt
MXB=/users/vanorveg/data/vanorveg/mx-archaic-introgression/modern_genomes/MXB/MXB-imputed/MXB_b151_b38_QC/MXB_5833.chr11.b151.numeric.rnamed.bi_allelic.QC_no_dups.vcf.gz
WGS=/users/vanorveg/data/data/IndigenousMXB/VCF_QC/phased_panel/indigenous_mxb_filtered_SNPs_GRCh38.chr11.QC.vcf.gz
DIR=/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/tpcn2_haplotype
SNPS=${DIR}/TPCN2_archaic_snps.txt # from 01.IdentifyArchaicSNPs.R

mkdir -p ${DIR}/freq
cd ${DIR}/freq

# positions of the 16 Neanderthal-specific SNPs
grep "Neanderthal" ${SNPS} | cut -f1,2 > neanderthal_snps.pos # CHROM and POS are the first two columns
wc -l neanderthal_snps.pos # 16

# 1KGP sample lists (ped file: FamilyID SampleID FatherID MotherID Sex Population Superpopulation)
for g in EUR EAS; do
awk -v g=${g} 'NR > 1 && $7 == g {print $2}' ${KGP_PED} > ${g}_samples.txt
done
for g in MXL PEL CLM PUR; do
awk -v g=${g} 'NR > 1 && $6 == g {print $2}' ${KGP_PED} > ${g}_samples.txt
done

# HGDP sample lists (metadata column 6 is population)
for g in Pima Maya Karitiana Surui; do
awk -F'\t' -v g=${g} 'NR > 1 && $6 == g {print $1}' ${HGDP_META} > ${g}_samples.txt
done
wc -l *_samples.txt

# ALT frequency per group, with multiallelic sites split
freq() {
  local vcf=$1 samples=$2 group=$3
  local sample_opt=""
  if [ -n "${samples}" ]; then sample_opt="-S ${samples}"; fi
  bcftools view -R neanderthal_snps.pos ${sample_opt} -Ou ${vcf} \
  | bcftools norm -m -any -Ou \
  | bcftools +fill-tags -- -t AC,AN,AF \
  | bcftools query -f "${group}\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/AF\n"
}

echo -e "group\tCHROM\tPOS\tREF\tALT\tAC\tAN\tAF" > TPCN2_neanderthal_snps_freq.txt
for g in EUR EAS MXL PEL CLM PUR; do
freq ${KGP} ${g}_samples.txt ${g} >> TPCN2_neanderthal_snps_freq.txt
done
for g in Pima Maya Karitiana Surui; do
freq ${HGDP} ${g}_samples.txt ${g} >> TPCN2_neanderthal_snps_freq.txt
done
freq ${MXB} "" MXB >> TPCN2_neanderthal_snps_freq.txt
freq ${WGS} "" MXB_WGS >> TPCN2_neanderthal_snps_freq.txt

# records per group (16 SNPs, more if a site is multiallelic)
cut -f1 TPCN2_neanderthal_snps_freq.txt | sort | uniq -c
grep 69075544 TPCN2_neanderthal_snps_freq.txt
