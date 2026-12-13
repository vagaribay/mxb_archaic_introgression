### Written by Valeria Anorve-Garibay
# Archaic haplotype at TPCN2 in one MXB-WGS individual homozygous for it, the four archaic genomes and 1KGP Africans (SI 10.1, Table 1)
# Genotypes from 02.ArchaicHaplotypeTable.sh, archaic SNPs from 01.IdentifyArchaicSNPs.R
# The individual is picked at random among the MXB-WGS homozygous for the archaic allele at all Neanderthal-specific SNPs in the region
# Only sites where that individual carries at least one ALT allele are kept
# Our archaic SNPs (SI 4.3) need the allele in a sequenced archaic genome, so this table also shows the alleles on the haplotype
# absent or rare in Africans (< 1%) that our definition does not capture
# usage: python 02.ArchaicHaplotypeTable.py

import re
import numpy as np
import pandas as pd

# paths
DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/tpcn2_haplotype"
ARCHAIC_SNPS = f"{DIR}/TPCN2_archaic_snps.txt"  # from 01.IdentifyArchaicSNPs.R
OUT_MERGED = f"{DIR}/TPCN2_MXB_WGS_archaic_AFR.txt"

SEED = 1
AFR_MAX = 0.01  # absent or rare in Africans, as in the archaic SNP definition
KEY = ["CHROM", "POS", "REF", "ALT"]
ARCH_ORDER = ["AltaiNeandertal", "Vindija33.19", "Chagyrskaya-Phalanx", "Denisova"]

pd.set_option("display.max_rows", None)
pd.set_option("display.max_columns", None)
pd.set_option("display.width", 250)

# bcftools query -H output: clean column names like "# [1]CHROM" or "[5]MXB_123:GT"
def read_query(f):
    d = pd.read_csv(f, sep="\t", dtype=str)
    d.columns = [re.sub(r"^#?\s*\[\d+\]", "", c).replace(":GT", "") for c in d.columns]
    d["POS"] = d["POS"].astype(int)
    return d


# number of ALT alleles in a genotype
def alt_count(gt):
    if pd.isna(gt) or "." in gt:
        return np.nan
    return sum(int(a) > 0 for a in re.split(r"[/|]", gt))

wgs = read_query(f"{DIR}/wgs_TPCN2.tsv")
arch = read_query(f"{DIR}/archaic_TPCN2.tsv")
afr = read_query(f"{DIR}/afr_TPCN2.tsv")
wgs_ids = [c for c in wgs.columns if c not in KEY]
arch_ids = [c for c in arch.columns if c not in KEY]
print(len(wgs_ids), "MXB-WGS individuals,", len(wgs), "sites")
print(arch_ids, len(arch), "sites")
print(len(afr), "AFR sites")

# merge on CHROM, POS, REF and ALT, keeping all MXB-WGS sites
# the archaic VCF has ALT "." where all four archaics carry REF, so those sites match on CHROM, POS and REF only
arch_alt = arch[arch["ALT"] != "."]
arch_ref = arch[arch["ALT"] == "."].drop(columns="ALT")
m = wgs.merge(arch_alt, on=KEY, how="left")
m = m.merge(arch_ref, on=["CHROM", "POS", "REF"], how="left", suffixes=("", "_ref"))
for a in arch_ids:
    m[a] = m[a].fillna(m.pop(f"{a}_ref"))  # not in the archaic VCF: no archaic data
afr = afr.rename(columns={"AF": "AFR_ALT_freq", "AC": "AFR_AC", "AN": "AFR_AN"})
m = m.merge(afr, on=KEY, how="left")
m["AFR_ALT_freq"] = m["AFR_ALT_freq"].astype(float).fillna(0)  # not in the AFR VCF: not variable in Africans

# archaic SNPs at TPCN2
snps = pd.read_csv(ARCHAIC_SNPS, sep="\t")
print(len(snps), "archaic SNPs")  # 17
m = m.merge(snps, on=KEY, how="left")
m["archaic_SNP"] = m["archaic_allele"].notna()
print(len(m), "MXB-WGS sites;", m["archaic_SNP"].sum(), "archaic SNPs found in MXB-WGS")  # 17
m.to_csv(OUT_MERGED, sep="\t", index=False)

# archaic alleles (0, 1 or 2) of each MXB-WGS individual at the Neanderthal-specific SNPs
a = m[m["archaic_SNP"] & (m["archaic_source"] == "Neanderthal")]
print(len(a), "Neanderthal-specific SNPs")  # 16
n_arch = pd.DataFrame({i: np.where(a["archaic_allele"] == a["ALT"], a[i].map(alt_count), 2 - a[i].map(alt_count)) for i in wgs_ids}, index=a["POS"])

# individuals homozygous for the archaic allele at all Neanderthal-specific SNPs, one picked at random
hom = [i for i in wgs_ids if (n_arch[i] == 2).all()]
print(len(hom), "MXB-WGS individuals homozygous for the Neanderthal haplotype:", hom)
ind = np.random.default_rng(SEED).choice(hom)
print("selected:", ind)

# positions where the selected individual carries at least one ALT allele
tab = m[KEY + [ind] + ARCH_ORDER + ["AFR_ALT_freq", "archaic_SNP", "archaic_allele", "archaic_source"]].copy()
tab["n_ALT_ind"] = tab[ind].map(alt_count)
tab = tab[tab["n_ALT_ind"] >= 1].reset_index(drop=True)
print(len(tab), "positions with at least one ALT allele")  # 76
print(tab["n_ALT_ind"].value_counts())  # 1 = het, 2 = hom ALT
print(tab["archaic_SNP"].sum(), "archaic SNPs")  # 17

# archaic genotype data at each position (at least one archaic genome with a call)
tab["archaic_data"] = tab[ARCH_ORDER].apply(lambda r: any(alt_count(g) == alt_count(g) for g in r if pd.notna(g)), axis=1)

# absent or rare in Africans (< 1%), as in the archaic SNP definition
tab["absent_rare_AFR"] = tab["AFR_ALT_freq"] < AFR_MAX

# alleles absent or rare in Africans that are not archaic SNPs: what our definition does not capture
tab["extra"] = tab["absent_rare_AFR"] & ~tab["archaic_SNP"]
tab["extra_archaic_status"] = np.select([~tab["extra"], tab["archaic_data"]], ["", "REF in the archaic genomes"], default="no archaic data")
print(tab["extra"].sum(), "alleles absent or rare in Africans that are not archaic SNPs")  # 21
print(tab.loc[tab["extra"], "extra_archaic_status"].value_counts())

# alleles absent or rare in Africans that are not archaic SNPs
extra = tab[tab["extra"]]
print(extra[["POS", "REF", "ALT", ind] + ARCH_ORDER + ["AFR_ALT_freq", "extra_archaic_status"]])

# SI 10.1 counts
print(len(tab), "non-reference alleles in", ind)
print(tab["archaic_SNP"].sum(), "archaic SNPs")
print(len(extra), "additional alleles absent or rare in Africans (< 1%)")
print(extra["extra_archaic_status"].value_counts())

# table for the SI: all positions where the individual carries at least one ALT allele
final = tab[["POS", "REF", "ALT", ind, "AFR_ALT_freq"] + ARCH_ORDER + ["archaic_SNP", "extra"]].copy()
final["AFR_ALT_freq"] = final["AFR_ALT_freq"].round(4)
final[ARCH_ORDER] = final[ARCH_ORDER].fillna("./.")
final = final.rename(columns={ind: f"{ind} genotype", "AFR_ALT_freq": "ALT frequency in AFR (1KGP)",
                              "AltaiNeandertal": "Altai", "Vindija33.19": "Vindija", "Chagyrskaya-Phalanx": "Chagyrskaya",
                              "archaic_SNP": "Archaic SNP", "extra": "Absent or rare in AFR, not archaic SNP"})
final.to_csv(f"{DIR}/TPCN2_{ind}_archaic_haplotype_table.txt", sep="\t", index=False)
