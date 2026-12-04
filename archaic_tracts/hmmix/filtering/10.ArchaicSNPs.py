#!/usr/bin/env python3

### Written by Valeria Anorve-Garibay

# Archaic SNPs per chromosome (SI 4.3)
# an allele is archaic if it is:
# - homozygous in at least one archaic genome (Altai Neanderthal, Vindija33.19, Chagyrskaya-Phalanx or Denisova)
# - at frequency < 0.01 in 1KGP African individuals (excluding ACB and ASW)
# - at frequency > 0.01 in the query (out-of-Africa) individuals, here the 5,833 MXB individuals
# only bi-allelic sites with matching alleles across datasets
# archaic SNPs are classified as Denisovan only (d_only), Neanderthal only (n_only) or shared (shared)
# usage: 10.ArchaicSNPs.py -c <chrom> -v <query VCF> -o <out dir>
# output: chr{chrom}_ArchaicSNP-List.txt

import argparse
import os
import pandas as pd, numpy as np, allel
import gc

# paths
AFR_VCF = "/path/to/1KGP_AFR/1kGP.AFR.chr{chrom}.phased_panel.QC.vcf.gz"
ARCHAIC_VCF = "/path/to/archaic_genomes/GRCh38/SkovFiles/individuals_highcov.QC.chr{chrom}.vcf.gz"

def make_dframe(vcf):
    gt = allel.GenotypeArray(vcf['calldata/GT'])
    ac = gt.count_alleles()
    freqs = ac.to_frequencies()
    ref_freq = freqs[:, 0]
    alt_freq = freqs[:, 1]
    da = pd.DataFrame({
        'CHROM': vcf['variants/CHROM'],
        'POS': vcf['variants/POS'],
        'REF': vcf['variants/REF'],
        'ALT': vcf['variants/ALT'][:, 0],
        'REF_FREQ': ref_freq,
        'ALT_FREQ': alt_freq
    })
    return da

def make_dframe_archaic(vcf, archaic_inds):
    gt = allel.GenotypeArray(vcf['calldata/GT'])
    n_sites, n_samples, _ = gt.shape
    da = pd.DataFrame({
        'CHROM': vcf['variants/CHROM'],
        'POS': vcf['variants/POS'],
        'REF': vcf['variants/REF'],
        'ALT': vcf['variants/ALT'][:, 0]
    })
    for i, name in enumerate(archaic_inds):
        geno = gt[:, i, :]
        hom_ref = (geno[:,0] == 0) & (geno[:,1] == 0)
        hom_alt = (geno[:,0] == 1) & (geno[:,1] == 1)
        ref_freq = np.full(n_sites, np.nan)
        alt_freq = np.full(n_sites, np.nan)

        # homozygous reference
        ref_freq[hom_ref] = 1.0
        alt_freq[hom_ref] = 0.0

        # homozygous alternative
        ref_freq[hom_alt] = 0.0
        alt_freq[hom_alt] = 1.0

        da[f'{name}_REF_FREQ'] = ref_freq
        da[f'{name}_ALT_FREQ'] = alt_freq
    return da

def main():
    parser = argparse.ArgumentParser(description="Count archaic SNPs.")
    parser.add_argument("-c", "--chromosome", type=str, required=True, help="Chromosome number (e.g., '22')")
    parser.add_argument("-v", "--vcf", type=str, required=True, help="Path to the VCF file of the out-of-Africa population")
    parser.add_argument("-o", "--outdir", type=str, default=".", help="Output directory for CSV files (default: current directory)")
    args = parser.parse_args()

    chrom = args.chromosome
    ooa_vcf_path = args.vcf
    print(f"Processing chromosome {chrom} with OOA VCF: {ooa_vcf_path}")

    archaic_inds = ["AltaiNeandertal", "Vindija33.19", "Denisova", "Chagyrskaya-Phalanx"]

    # 1KGP African individuals (excluding ACB and ASW) and masked archaic genomes
    afr_vcf_path = AFR_VCF.format(chrom=chrom)
    archaic_vcf_path = ARCHAIC_VCF.format(chrom=chrom)

    afr_vcf = allel.read_vcf(afr_vcf_path)
    ooa_vcf = allel.read_vcf(ooa_vcf_path)
    archaic_vcf = allel.read_vcf(archaic_vcf_path)

    afr_da = make_dframe(afr_vcf)
    ooa_da = make_dframe(ooa_vcf)
    archaic_da = make_dframe_archaic(archaic_vcf, archaic_inds)

    # modern-human table on ooa sites, with afr frequency of the same allele
    # drop multiallelic sites in ooa
    ooa_da = ooa_da[~ooa_da.duplicated(subset=["CHROM","POS"], keep=False)]
    afr_match = afr_da[["CHROM","POS","REF","ALT","ALT_FREQ"]].rename(columns={"ALT_FREQ":"ALT_FREQ_afr"})
    afr_match = afr_match.drop_duplicates(subset=["CHROM","POS","REF","ALT"])
    # total frequency of any alt allele in afr at the position (for the ref allele frequency)
    afr_any = afr_da.groupby(["CHROM","POS"])["ALT_FREQ"].sum().rename("AFR_ANY_ALT").reset_index()
    modern_humans = ooa_da.rename(columns={"REF_FREQ":"REF_FREQ_ooa","ALT_FREQ":"ALT_FREQ_ooa"})
    modern_humans = modern_humans.merge(afr_match, on=["CHROM","POS","REF","ALT"], how="left")
    modern_humans = modern_humans.merge(afr_any, on=["CHROM","POS"], how="left")
    # keep track of sites absent from afr
    modern_humans['IMPUTED_HOM_REF'] = modern_humans['AFR_ANY_ALT'].isna()
    modern_humans['ALT_FREQ_afr'] = modern_humans['ALT_FREQ_afr'].fillna(0.0)
    modern_humans['REF_FREQ_afr'] = 1 - modern_humans['AFR_ANY_ALT'].fillna(0.0)
    modern_humans['MISSING_OOA'] = False
    print(f"ooa sites: {len(modern_humans)} | absent from afr: {modern_humans['IMPUTED_HOM_REF'].sum()}")
    modern_humans = modern_humans[['CHROM','POS','REF','ALT','REF_FREQ_afr','ALT_FREQ_afr','REF_FREQ_ooa','ALT_FREQ_ooa','IMPUTED_HOM_REF','MISSING_OOA']]

    # merge afr, ooa and archaics: union
    merged_da = pd.merge(modern_humans, archaic_da, on=["CHROM", "POS"], how="outer", suffixes=("_mh", "_archaic"))

    # drop sites where humans and archaics disagree on REF
    ref_mm = merged_da['REF_mh'].notna() & merged_da['REF_archaic'].notna() & (merged_da['REF_mh'] != merged_da['REF_archaic'])
    print(f"human/archaic REF mismatches dropped: {ref_mm.sum()}")
    merged_da = merged_da[~ref_mm].copy()

    # archaic file encodes some invariant sites with ALT == REF, there 1/1 means hom ref
    same = merged_da['ALT_archaic'] == merged_da['REF_archaic']
    for name in archaic_inds:
        recode = same & (merged_da[f'{name}_ALT_FREQ'] == 1)
        merged_da.loc[recode, f'{name}_ALT_FREQ'] = 0.0
        merged_da.loc[recode, f'{name}_REF_FREQ'] = 1.0
    print(f"archaic ALT == REF sites recoded: {same.sum()}")

    # archaic hom-alt for a different ALT than humans carries neither human allele, set to NaN
    real_arc_alt = merged_da['ALT_archaic'].notna() & ~merged_da['ALT_archaic'].isin(['', '.']) & ~same
    alt_mm = real_arc_alt & merged_da['ALT_mh'].notna() & (merged_da['ALT_archaic'] != merged_da['ALT_mh'])
    for name in archaic_inds:
        mm = alt_mm & (merged_da[f'{name}_ALT_FREQ'] == 1)
        merged_da.loc[mm, [f'{name}_ALT_FREQ', f'{name}_REF_FREQ']] = np.nan
    print(f"human/archaic ALT mismatches: {alt_mm.sum()}")

    # harmonize data frame
    merged_da["REF"] = merged_da["REF_mh"]
    mask_ref_missing = merged_da['REF'].isna()
    merged_da.loc[mask_ref_missing, 'REF'] = merged_da.loc[mask_ref_missing, 'REF_archaic']
    merged_da["ALT"] = merged_da["ALT_mh"]
    mask_alt_missing = merged_da['ALT'].isna()
    merged_da.loc[mask_alt_missing, 'ALT'] = merged_da.loc[mask_alt_missing, 'ALT_archaic']
    # if site is present in archaics but missing in mh, assign missing to hom_ref
    for col in merged_da.columns:
        if col.startswith("REF_FREQ") or col.startswith("ALT_FREQ"):
            if "afr" in col or "ooa" in col:
                merged_da[col] = merged_da[col].fillna(1.0 if col.startswith("REF_FREQ") else 0.0)
    # archaic-only sites are missing in ooa (and afr)
    merged_da['MISSING_OOA'] = merged_da['MISSING_OOA'].fillna(True).astype(bool)
    merged_da['IMPUTED_HOM_REF'] = merged_da['IMPUTED_HOM_REF'].fillna(True).astype(bool)
    merged_da = merged_da[['CHROM', 'POS', 'REF', 'ALT', 'REF_FREQ_afr', 'ALT_FREQ_afr',
       'REF_FREQ_ooa', 'ALT_FREQ_ooa', 'IMPUTED_HOM_REF', 'MISSING_OOA', 'REF_archaic',
       'ALT_archaic', 'AltaiNeandertal_REF_FREQ', 'AltaiNeandertal_ALT_FREQ',
       'Vindija33.19_REF_FREQ', 'Vindija33.19_ALT_FREQ', 'Denisova_REF_FREQ',
       'Denisova_ALT_FREQ', 'Chagyrskaya-Phalanx_REF_FREQ',
       'Chagyrskaya-Phalanx_ALT_FREQ']]

    # gather alt freqs
    # Modern Human frequencies
    afr_alt_freq = merged_da['ALT_FREQ_afr']
    ooa_alt_freq = merged_da['ALT_FREQ_ooa']
    # afr ref frequency counts all afr alt alleles at the position
    afr_ref_freq = merged_da['REF_FREQ_afr']
    # Archaic individual frequencies (0=hom_ref, 1=hom_alt, np.nan=het/missing)
    den_alt_freq = merged_da['Denisova_ALT_FREQ']
    alt_alt_freq = merged_da['AltaiNeandertal_ALT_FREQ']
    cha_alt_freq = merged_da['Chagyrskaya-Phalanx_ALT_FREQ']
    vin_alt_freq = merged_da['Vindija33.19_ALT_FREQ']

    ooa_freq = 0.01
    # initialize conditions (adapted from David Peede, https://github.com/David-Peede/MUC19)
    # ref
    # use afr ref frequency directly; ref allele archaic only if the site is observed in ooa
    c_ref_hum = (afr_ref_freq < 0.01) & ((1 - ooa_alt_freq) > ooa_freq) & ~merged_da['MISSING_OOA']
    c_ref_den = (den_alt_freq == 0)
    c_ref_not_den = (den_alt_freq != 0)
    c_ref_alt = (alt_alt_freq == 0)
    c_ref_not_alt = (alt_alt_freq != 0)
    c_ref_cha = (cha_alt_freq == 0)
    c_ref_not_cha = (cha_alt_freq != 0)
    c_ref_vin = (vin_alt_freq == 0)
    c_ref_not_vin = (vin_alt_freq != 0)
    c_ref_nea = c_ref_alt | c_ref_cha | c_ref_vin
    c_ref_not_nea = c_ref_not_alt & c_ref_not_cha & c_ref_not_vin
    c_ref_shared = c_ref_nea & c_ref_den
    # alt
    c_alt_hum = (afr_alt_freq < 0.01) & (ooa_alt_freq > ooa_freq)
    c_alt_den = (den_alt_freq == 1)
    c_alt_not_den = (den_alt_freq != 1)
    c_alt_alt = (alt_alt_freq == 1)
    c_alt_not_alt = (alt_alt_freq != 1)
    c_alt_cha = (cha_alt_freq == 1)
    c_alt_not_cha = (cha_alt_freq != 1)
    c_alt_vin = (vin_alt_freq == 1)
    c_alt_not_vin = (vin_alt_freq != 1)
    c_alt_nea = c_alt_alt | c_alt_cha | c_alt_vin
    c_alt_not_nea = c_alt_not_alt & c_alt_not_cha & c_alt_not_vin
    c_alt_shared = c_alt_nea & c_alt_den

    # if the frequency is less that 0.01 in Africans and the frequency is greater than 0.01 in the query population then I assign that site as archaic
    # if the archaic site is present in den but non in any nea: den_only
    # if archaic site is present in any nea but non in den: nea_only
    # if archaic site is present in nea and den: shared
    # den_only + nea_only + shared = archaic
    # sites with afr < 0.01, ooa > 0.01 but no match with archaic = modern_non_african

    den_only_ref_mask = c_ref_hum & c_ref_not_nea & c_ref_den
    nea_only_ref_mask = c_ref_hum & c_ref_not_den & c_ref_nea
    shared_ref_mask = c_ref_hum & c_ref_shared
    arc_ref_mask = den_only_ref_mask | nea_only_ref_mask | shared_ref_mask

    den_only_alt_mask = c_alt_hum & c_alt_not_nea & c_alt_den
    nea_only_alt_mask = c_alt_hum & c_alt_not_den & c_alt_nea
    shared_alt_mask = c_alt_hum & c_alt_shared
    arc_alt_mask = den_only_alt_mask | nea_only_alt_mask | shared_alt_mask

    print(np.array([
        (den_only_ref_mask | den_only_alt_mask).sum(),
        (nea_only_ref_mask | nea_only_alt_mask).sum(),
        (shared_ref_mask | shared_alt_mask).sum(),
        (arc_ref_mask | arc_alt_mask).sum(),
    ]))

    archaic_allele = np.where(den_only_ref_mask | nea_only_ref_mask | shared_ref_mask, merged_da["REF"], np.where(den_only_alt_mask | nea_only_alt_mask | shared_alt_mask, merged_da["ALT"], np.nan))
    # data frame
    merged_da["d_only"] = den_only_ref_mask | den_only_alt_mask
    merged_da["n_only"] = nea_only_ref_mask | nea_only_alt_mask
    merged_da["shared"] = shared_ref_mask | shared_alt_mask
    merged_da["archaic"] = merged_da[["d_only", "n_only", "shared"]].any(axis=1)
    merged_da["archaic_allele"] = archaic_allele
    human_mask = c_ref_hum | c_alt_hum
    merged_da["mh_non_african"] = human_mask & (~merged_da["archaic"])
    # modern non-archaic = everything else
    merged_da["mh"] = ~(merged_da["archaic"] | merged_da["mh_non_african"])
    out_path = args.outdir

    # chrom-wide archaic snps
    archaic_sites = merged_da[merged_da["archaic"]].copy()
    archaic_sites.to_csv(f"{out_path}/chr{chrom}_ArchaicSNP-List.txt", sep='\t', index=False)
    
    del afr_vcf, ooa_vcf, archaic_vcf, afr_da, ooa_da, archaic_da, modern_humans, archaic_sites
    gc.collect()

if __name__ == "__main__":
    main()