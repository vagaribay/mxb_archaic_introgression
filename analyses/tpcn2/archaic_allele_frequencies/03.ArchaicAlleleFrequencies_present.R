### Written by Valeria Anorve-Garibay
# Archaic allele frequencies at the 16 Neanderthal-specific SNPs at TPCN2 in present-day individuals (SI 10.2, Supplementary Table 6)
# One row per SNP, one column per group, frequencies polarized to the archaic allele
# ALT frequencies from 03.ArchaicAlleleFrequencies.sh, AFR from the archaic SNP list (01.IdentifyArchaicSNPs.R)
# HGDP Indigenous groups also pooled: all four, North (Pima, Maya) and South (Karitiana, Surui)
# usage: python 03.ArchaicAlleleFrequencies.py

import pandas as pd

# paths
DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/tpcn2_haplotype"
OUT = f"{DIR}/TPCN2_neanderthal_snps_archaic_freq.txt"

KEY = ["CHROM", "POS", "REF", "ALT"]
GROUPS = ["AFR", "EUR", "EAS", "MXL", "PEL", "CLM", "PUR", "Pima", "Maya", "Karitiana", "Surui", "MXB", "MXB_WGS"]
POOLED = {"HGDP_Indigenous": ["Pima", "Maya", "Karitiana", "Surui"], "HGDP_North": ["Pima", "Maya"], "HGDP_South": ["Karitiana", "Surui"]}

snps = pd.read_csv(f"{DIR}/TPCN2_archaic_snps.txt", sep="\t")
snps = snps[snps["archaic_source"] == "Neanderthal"]
freq = pd.read_csv(f"{DIR}/freq/TPCN2_neanderthal_snps_freq.txt", sep="\t")

# keep the record with the archaic SNP alleles (drops other ALT records at the same position)
d = freq.merge(snps[KEY + ["archaic_allele"]], on=KEY)

# pooled HGDP groups
pooled = [d[d["group"].isin(m)].groupby(KEY + ["archaic_allele"], as_index=False)[["AC", "AN"]].sum().assign(group=g) for g, m in POOLED.items()]
d = pd.concat([d] + pooled, ignore_index=True)

# polarize to the archaic allele
d["AF"] = d["AC"] / d["AN"]
d["archaic_freq"] = d["AF"].where(d["archaic_allele"] == d["ALT"], 1 - d["AF"])

# one row per SNP, one column per group
wide = d.pivot(index=KEY, columns="group", values="archaic_freq")
wide["AFR"] = snps.set_index(KEY)["archaic_freq_afr"]
wide = wide[GROUPS + list(POOLED)].round(3)
wide.columns.name = None
wide = wide.reset_index()
print(wide.to_string(index=False))

wide.to_csv(OUT, sep="\t", index=False)
