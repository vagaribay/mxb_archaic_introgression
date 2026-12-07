#!/usr/bin/env python3

### Written by Valeria Anorve-Garibay

# Cohort-private SNPs for the genetic affinity of introgressed haplotypes to archaic genomes (SI 5)
# a cohort-private SNP is a site where an allele present in the cohort (MXB) is absent in 1KGP African individuals
# (excluding ACB and ASW): the ALT allele is present in MXB and absent in Africans, or the REF allele is present in MXB
# and absent in Africans. Sites absent from the African VCF are assumed homozygous reference.
# for each archaic genome, records whether it is genotyped at the site and whether it carries the cohort-private allele
# (heterozygous calls carry both alleles)
# alleles are matched across datasets: AFR frequencies are taken for the same ALT allele as MXB, sites where MXB and an
# archaic disagree on REF are excluded, archaic records with ALT == REF are read as homozygous reference, and an archaic
# homozygous for a different ALT allele is treated as not genotyped
# usage: 01.CohortPrivateSNPs.py <chrom> --cohort-vcf <VCF with {chrom}> [--afr-max 0]
# --afr-max: maximum allele frequency in Africans (0 = absent, used in the paper)
# output: chr{chrom}_CohortPrivateSNPs-List.txt

import argparse
import numpy as np, pandas as pd, allel

# paths
AFR_VCF = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/modern_genomes/1KGP_AFR/1kGP.AFR.chr{chrom}.phased_panel.QC.vcf.gz"
ARCHAIC_VCF = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/archaic_genomes/GRCh38/SkovFiles/individuals_highcov.QC.chr{chrom}.vcf.gz"
OUT_DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/hmmix/affinity/count_alleles"

ARCHAIC_INDS = ["AltaiNeandertal", "Vindija33.19", "Denisova", "Chagyrskaya-Phalanx"]

def make_dframe(vcf):
    gt = allel.GenotypeArray(vcf['calldata/GT'])
    freqs = gt.count_alleles().to_frequencies()
    return pd.DataFrame({
        'CHROM': vcf['variants/CHROM'],
        'POS': vcf['variants/POS'],
        'REF': vcf['variants/REF'],
        'ALT': vcf['variants/ALT'][:, 0],
        'REF_FREQ': freqs[:, 0],
        'ALT_FREQ': freqs[:, 1]
    })

def make_dframe_archaic(vcf, archaic_inds):
    gt = allel.GenotypeArray(vcf['calldata/GT'])
    n_sites = gt.shape[0]
    samples = list(vcf['samples'])
    da = pd.DataFrame({
        'CHROM': vcf['variants/CHROM'],
        'POS': vcf['variants/POS'],
        'REF_archaic': vcf['variants/REF'],
        'ALT_archaic': vcf['variants/ALT'][:, 0]
    })
    for name in archaic_inds:
        # select each archaic genome by its sample name
        geno = gt[:, samples.index(name), :]
        hom_ref = (geno[:, 0] == 0) & (geno[:, 1] == 0)
        hom_alt = (geno[:, 0] == 1) & (geno[:, 1] == 1)
        het = ((geno[:, 0] == 0) & (geno[:, 1] == 1)) | ((geno[:, 0] == 1) & (geno[:, 1] == 0))
        ref_freq = np.full(n_sites, np.nan)
        alt_freq = np.full(n_sites, np.nan)
        ref_freq[hom_ref] = 1.0
        alt_freq[hom_ref] = 0.0
        ref_freq[het] = 0.5
        alt_freq[het] = 0.5
        ref_freq[hom_alt] = 0.0
        alt_freq[hom_alt] = 1.0
        da[f'{name}_REF_FREQ'] = ref_freq
        da[f'{name}_ALT_FREQ'] = alt_freq
    return da

parser = argparse.ArgumentParser()
parser.add_argument("chrom")
parser.add_argument("--cohort-vcf", required=True, help="path template with {chrom} placeholder")
parser.add_argument("--afr-max", type=float, default=0.0, help="maximum allele frequency in Africans (0 = absent)")
args = parser.parse_args()

chrom = args.chrom

# cohort (MXB) sites; drop multiallelic sites
cohort_da = make_dframe(allel.read_vcf(args.cohort_vcf.format(chrom=chrom)))
cohort_da = cohort_da[~cohort_da.duplicated(subset=["CHROM", "POS"], keep=False)]
cohort_da = cohort_da.rename(columns={"REF_FREQ": "REF_FREQ_cohort", "ALT_FREQ": "ALT_FREQ_cohort"})

# AFR frequency of the same ALT allele as MXB, and of the REF allele (any ALT at the position)
afr_da = make_dframe(allel.read_vcf(AFR_VCF.format(chrom=chrom)))
afr_match = afr_da[["CHROM", "POS", "REF", "ALT", "ALT_FREQ"]].rename(columns={"ALT_FREQ": "ALT_FREQ_afr"})
afr_match = afr_match.drop_duplicates(subset=["CHROM", "POS", "REF", "ALT"])
afr_any = afr_da.groupby(["CHROM", "POS"])["ALT_FREQ"].sum().rename("AFR_ANY_ALT").reset_index()
da = cohort_da.merge(afr_match, on=["CHROM", "POS", "REF", "ALT"], how="left")
da = da.merge(afr_any, on=["CHROM", "POS"], how="left")
# sites absent from the African VCF are assumed homozygous reference
da["IMPUTED_HOM_REF"] = da["AFR_ANY_ALT"].isna()
da["ALT_FREQ_afr"] = da["ALT_FREQ_afr"].fillna(0.0)
da["REF_FREQ_afr"] = 1 - da["AFR_ANY_ALT"].fillna(0.0)

# archaic genotypes at cohort sites
archaic_da = make_dframe_archaic(allel.read_vcf(ARCHAIC_VCF.format(chrom=chrom)), ARCHAIC_INDS)
archaic_da = archaic_da[~archaic_da.duplicated(subset=["CHROM", "POS"], keep=False)]
da = da.merge(archaic_da, on=["CHROM", "POS"], how="left")

has_archaic = da["REF_archaic"].notna()
# MXB and archaic disagree on REF: archaic not usable at the site
ref_mm = has_archaic & (da["REF_archaic"] != da["REF"])
# archaic records with ALT == REF: any call is homozygous reference
same = has_archaic & (da["ALT_archaic"] == da["REF_archaic"])
# archaic ALT allele different from the MXB ALT allele
real_arc_alt = has_archaic & ~da["ALT_archaic"].isin(["", "."]) & ~same
alt_mm = real_arc_alt & (da["ALT_archaic"] != da["ALT"])
for name in ARCHAIC_INDS:
    ref_col, alt_col = f"{name}_REF_FREQ", f"{name}_ALT_FREQ"
    called = da[alt_col].notna()
    da.loc[ref_mm, [ref_col, alt_col]] = np.nan
    da.loc[same & called, ref_col] = 1.0
    da.loc[same & called, alt_col] = 0.0
    # homozygous for a different ALT: carries neither MXB allele, treated as not genotyped
    da.loc[alt_mm & (da[alt_col] == 1), [ref_col, alt_col]] = np.nan
    # heterozygous for a different ALT: carries the REF allele only
    da.loc[alt_mm & (da[alt_col] == 0.5), alt_col] = 0.0
print(f"chr{chrom}: REF mismatches: {ref_mm.sum()} | ALT == REF archaic records: {same.sum()} | ALT mismatches: {alt_mm.sum()}")

# cohort-private alleles
alt_private = (da["ALT_FREQ_cohort"] > 0) & (da["ALT_FREQ_afr"] <= args.afr_max)
ref_private = (da["REF_FREQ_cohort"] > 0) & (da["REF_FREQ_afr"] <= args.afr_max)
da["PRIVATE_COHORT"] = alt_private | ref_private
da["COHORT_PRIVATE_ALLELE"] = np.select([alt_private, ref_private], [1, 0], default=np.nan)
for name in ARCHAIC_INDS:
    da[f"{name}_GENOTYPED_AT_SITE"] = da[f"{name}_ALT_FREQ"].notna()
    carries_alt = (da[f"{name}_ALT_FREQ"] > 0) & alt_private
    carries_ref = (da[f"{name}_REF_FREQ"] > 0) & ref_private & ~alt_private
    da[f"{name}_CARRIES_COHORT_PRIVATE"] = carries_alt | carries_ref

out_cols = ["CHROM", "POS", "REF", "ALT",
            "REF_FREQ_afr", "ALT_FREQ_afr", "IMPUTED_HOM_REF",
            "REF_FREQ_cohort", "ALT_FREQ_cohort",
            "COHORT_PRIVATE_ALLELE", "PRIVATE_COHORT"]
for name in ARCHAIC_INDS:
    out_cols += [f"{name}_REF_FREQ", f"{name}_ALT_FREQ", f"{name}_CARRIES_COHORT_PRIVATE", f"{name}_GENOTYPED_AT_SITE"]
da[da["PRIVATE_COHORT"]][out_cols].to_csv(f"{OUT_DIR}/chr{chrom}_CohortPrivateSNPs-List.txt", sep="\t", header=True, index=False)
