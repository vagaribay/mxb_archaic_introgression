### Written by Valeria Anorve-Garibay

# phased haplotype matrix of the MXB-imputed individuals at archaic SNPs (10.ArchaicSNPs.py), per chromosome
# one column per haplotype ({sample}_hap1, {sample}_hap2): 0 = REF, 1 = ALT
# usage: python3 11a.PhasedArchaicMatrix.py <chrom>
# output: MXB_5833.chr{chrom}.b38QC.phased_ac_matrix_archaic.txt

import allel, numpy as np, pandas as pd, sys

# paths
ARCHAIC_SNPS = "/path/to/archaic_snp_counts/MXB-imputed/{chrom}_ArchaicSNP-List.txt"
MXB_VCF = "/path/to/MXB-imputed/MXB_b151_b38_QC/MXB_5833.{chrom}.b151.numeric.rnamed.bi_allelic.QC_no_dups.vcf.gz"
OUT_DIR = "/path/to/hmmix/count_archaic_alleles"

def vcf_to_phased_haplotype_da(vcf_file, snp_positions):
    snp_set = set(snp_positions)
    callset = allel.read_vcf(vcf_file, fields=["variants/POS", "calldata/GT", "samples"])

    pos = callset["variants/POS"]

    mask = np.isin(pos, list(snp_set))

    if not np.any(mask):
        return pd.DataFrame()

    gt = allel.GenotypeArray(callset["calldata/GT"][mask])
    haps = gt.to_haplotypes()
    pos = pos[mask]
    samples = callset["samples"]

    hap_cols = []
    for s in samples:
        hap_cols.append(f"{s}_hap1")
        hap_cols.append(f"{s}_hap2")

    df = pd.DataFrame(haps, columns=hap_cols)
    df.insert(0, "POS", pos)

    return df

chrom_num = sys.argv[1]
chrom = f"chr{chrom_num}"
snps = pd.read_csv(ARCHAIC_SNPS.format(chrom=chrom), sep="\t")
mxb_phased_acc = vcf_to_phased_haplotype_da(MXB_VCF.format(chrom=chrom), snps["POS"])
output_file = f"{OUT_DIR}/MXB_5833.{chrom}.b38QC.phased_ac_matrix_archaic.txt"
merged = mxb_phased_acc.merge(snps, on="POS", how="inner").copy()
merged.to_csv(output_file, sep="\t", header=True, index=False)
