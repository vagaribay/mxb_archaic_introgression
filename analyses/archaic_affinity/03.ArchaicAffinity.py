### Written by Valeria Anorve-Garibay

# genetic affinity of each final haplotype tract to each archaic genome (SI 5)
# for each tract and archaic genome, considers cohort-private SNPs (01) carried by the haplotype and genotyped in the archaic,
# and computes affinity as the proportion of them where the archaic genome also carries the allele
# usage: python3 03.ArchaicAffinity.py <chrom> --hap-matrix <file with {chrom}> --out <file with {chrom}>
# {chrom} is replaced by the chromosome number
# output: one row per tract x archaic: segment_id, id, archaic, n (sites), match, similarity (affinity)

import numpy as np, pandas as pd, argparse

# paths
# final haplotype tracts (archaic_tracts/hmmix/filtering/12.FinalTracts.R)
FINAL_TRACTS = "/users/vanorveg/data/vanorveg/mx-archaic-introgression/analyses/hmmix/affinity/MXB_all_kept_fragments_xhap_stringent_further_len_filtered_archaic_count.txt"

def compute_similarity(segments_subset, hap_da, archaic_inds):
    hap_da = hap_da.sort_values("POS").reset_index(drop=True)
    pos = hap_da["POS"].to_numpy()
    haploid_ids = segments_subset["id"].unique().tolist()

    cohort_private = hap_da["PRIVATE_COHORT"].to_numpy()
    cohort_private_allele = hap_da["COHORT_PRIVATE_ALLELE"].to_numpy()
    carries_arrays = {a: hap_da[f"{a}_CARRIES_COHORT_PRIVATE"].to_numpy() for a in archaic_inds}
    genotyped_arrays = {a: hap_da[f"{a}_GENOTYPED_AT_SITE"].to_numpy() for a in archaic_inds}

    hap_arrays = {h: hap_da[h].to_numpy() for h in haploid_ids if h in hap_da.columns}
    segments_by_id = {k: g for k, g in segments_subset.groupby("id", sort=False)}
    all_results = []

    for haploid_id in haploid_ids:
        id_segments = segments_by_id.get(haploid_id)
        if id_segments is None or haploid_id not in hap_arrays:
            continue
        hap = hap_arrays[haploid_id]

        for row in id_segments.itertuples(index=False):
            left = np.searchsorted(pos, row.start, side="left")
            right = np.searchsorted(pos, row.end, side="right")

            for archaic in archaic_inds:
                if left >= right:
                    all_results.append({
                        "segment_id": row.segment_id,
                        "id": haploid_id,
                        "archaic": archaic,
                        "n": 0,
                        "match": 0,
                        "similarity": np.nan,
                    })
                    continue

                hap_seg = hap[left:right]

                # restrict to cohort-private alleles carried by the haplotype and sites genotyped in the archaic,
                # then count the sites where the archaic also carries the allele
                priv = cohort_private[left:right]
                priv_allele = cohort_private_allele[left:right]
                carries = carries_arrays[archaic][left:right]
                genotyped = genotyped_arrays[archaic][left:right]

                hap_carries_private = priv & (hap_seg == priv_allele)
                denom_mask = hap_carries_private & genotyped

                V = int(denom_mask.sum())
                S = int((carries & denom_mask).sum()) if V > 0 else 0

                all_results.append({
                    "segment_id": row.segment_id,
                    "id": haploid_id,
                    "archaic": archaic,
                    "n": V,
                    "match": S,
                    "similarity": S / V if V > 0 else np.nan,
                })

    return pd.DataFrame(all_results)

parser = argparse.ArgumentParser()
parser.add_argument("chrom")
parser.add_argument("--hap-matrix", required=True,
                    help="path template with {chrom} placeholder")
parser.add_argument("--out", required=True,
                    help="path template with {chrom} placeholder")
args = parser.parse_args()

chrom = args.chrom
archaic_inds = ["AltaiNeandertal", "Vindija33.19", "Denisova", "Chagyrskaya-Phalanx"]

segments = pd.read_csv(FINAL_TRACTS, sep="\t")
segments_subset = segments[segments["chrom"] == f"chr{chrom}"]

hap_da = pd.read_csv(args.hap_matrix.format(chrom=chrom), sep="\t")

da = compute_similarity(segments_subset, hap_da, archaic_inds)
da.to_csv(args.out.format(chrom=chrom), sep="\t", header=True, index=False)
