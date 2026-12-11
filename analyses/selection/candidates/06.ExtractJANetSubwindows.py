### Written by Valeria Anorve-Garibay
# Extracts the JA-Net subwindows overlapping each merged candidate region (SI 8.3)
# Regions are padded by 200 kb on each side, the core region is used for the analyses in 07
# JA-Net calls after post-hoc filtering (SI 7.2.2), one .msp per chromosome with "continental ancestry:archaic" per haplotype
# usage: python 06.ExtractJANetSubwindows.py
# output: AI_merged_candidate_regions.msp

import pandas as pd

# paths
REGIONS = "/path/to/selection/AI_merged_candidate_regions.txt"
MSP_DIR = "/path/to/joint_maps/merged_files_3gaps_min10"
OUT = "/path/to/selection/AI_merged_candidate_regions.msp"

PAD = 200_000

regions = pd.read_csv(REGIONS, sep="\t")

all_hits = []
for chrom in range(1, 23):
    regions_chrom = regions[regions["chrom"] == f"chr{chrom}"]
    if regions_chrom.empty:
        continue

    msp_file = f"{MSP_DIR}/chr{chrom}_merged.msp"
    with open(msp_file) as f:
        header = f.readline().strip().split("\t")
    msp = pd.read_csv(msp_file, sep="\t", names=header, skiprows=1)

    for _, region in regions_chrom.iterrows():
        padded_start = region["region_start"] - PAD
        padded_end = region["region_end"] + PAD
        subset = msp[(msp["spos"] <= padded_end) & (msp["epos"] >= padded_start)].copy()
        subset["genomic_region"] = region["genomic_region"]
        subset["genes"] = region["genes"]
        subset["region_start"] = region["region_start"]
        subset["region_end"] = region["region_end"]
        subset["padded_start"] = padded_start
        subset["padded_end"] = padded_end
        all_hits.append(subset)
    print(f"chr{chrom}: {len(regions_chrom)} regions")

msp_regions = pd.concat(all_hits, ignore_index=True)
print(f"{msp_regions['genomic_region'].nunique()} regions, {len(msp_regions)} subwindows")
msp_regions.to_csv(OUT, sep="\t", index=False)
