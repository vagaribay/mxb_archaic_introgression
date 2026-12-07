### Written by Valeria Anorve-Garibay

# phased haplotype matrix of the MXB-imputed individuals at cohort-private SNPs (01.CohortPrivateSNPs.py), per chromosome
# one column per haplotype ({sample}_hap1, {sample}_hap2): 0 = REF, 1 = ALT
# usage: python3 02.PhasedHaplotypes.py <chrom> --snp-list <file with {chrom}> --out <file with {chrom}>
# {chrom} is replaced by chrN

import allel, numpy as np, pandas as pd, argparse

# paths
MXB_VCF = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/modern_genomes/MXB/MXB-imputed/MXB_b151_b38_QC/MXB_5833.{chrom}.b151.numeric.rnamed.bi_allelic.QC_no_dups.vcf.gz"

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

parser = argparse.ArgumentParser()
parser.add_argument("chrom")
parser.add_argument("--snp-list", required=True, help="path template with {chrom} placeholder to the cohort-private SNP list")
parser.add_argument("--out", required=True, help="path template with {chrom} placeholder for the output file")
args = parser.parse_args()

chrom = f"chr{args.chrom}"

snps = pd.read_csv(args.snp_list.format(chrom=chrom), sep="\t")
mxb_phased_acc = vcf_to_phased_haplotype_da(MXB_VCF.format(chrom=chrom), snps["POS"])

merged = mxb_phased_acc.merge(snps, on="POS", how="inner").copy()
merged.to_csv(args.out.format(chrom=chrom), sep="\t", header=True, index=False)
