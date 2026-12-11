### Written by Valeria Anorve-Garibay
# MXB GWAS summary statistics within the 109 candidate regions for adaptive introgression (SI 9.1)
# Keeps only the SNPs inside a region and adds the region to each line
# Regions from selection/candidates/07.AncestryBackgrounds.R (AI_merged_candidate_regions_JA-Net.txt)
# REGENIE columns: CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ P LOG10P EXTRA (EXTRA is empty)
# regions use chr1, chr2, ... and CHROM uses 1, 2, ...

import gzip
import os
import re
from bisect import bisect_right

# paths
DIR = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/association"
GWAS = f"{DIR}/gwas_in_regions"
REGIONS = f"{DIR}/AI_merged_candidate_regions_JA-Net.txt"

P_THRESHOLD = 2.27e-09
TRAITS = {"Cholesterol_INT": "total cholesterol", "HDL_INT": "HDL cholesterol", "LDL_INT": "LDL cholesterol",
          "Triglycerides_INT": "triglycerides", "Glucose_INT": "glucose", "Diabetes": "type 2 diabetes"}

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 20)

regions = pd.read_csv(REGIONS, sep="\t")[["genomic_region", "genes"]].drop_duplicates()

gwas = []
for t, label in TRAITS.items():
    d = pd.read_csv(f"{GWAS}/{t}_in_regions.txt", sep="\t")
    d["trait"] = label
    gwas.append(d)
gwas = pd.concat(gwas).merge(regions, on="genomic_region", how="left")
gwas["MAF"] = gwas["A1FREQ"].where(gwas["A1FREQ"] <= 0.5, 1 - gwas["A1FREQ"])

# SNPs and regions per trait, and the smallest p-value
print(gwas.groupby("trait").agg(n_snps=("ID", "size"), n_regions=("genomic_region", "nunique"), min_p=("P", "min")))

cols = ["trait", "ID", "genes", "genomic_region", "ALLELE0", "ALLELE1", "MAF", "INFO", "BETA", "SE", "P"]

# genome-wide significant SNPs
sig = gwas.loc[gwas["P"] < P_THRESHOLD, cols].sort_values("P")
print(sig)

# top SNP per trait, for context
print(gwas.sort_values("P").groupby("trait").head(1)[cols])

gwas[gwas["P"] < 1e-05].to_csv(f"{DIR}/MXB_GWAS_in_candidate_regions_p1e-5.txt", sep="\t", index=False)
