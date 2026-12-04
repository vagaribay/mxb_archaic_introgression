### Written by Valeria Anorve-Garibay

# number of archaic alleles carried by each haplotype tract (09.BackToHaplotypes.R), per chromosome
# an archaic SNP counts for a tract if it falls inside the tract and the haplotype carries the archaic allele
# also counts Neanderthal only (n_only), Denisovan only (d_only) and shared archaic alleles
# usage: python3 11b.CountArchaicAlleles.py <chrom>
# output: MXB_ac_haploid_imputed_fragments_chr{chrom}.txt

import numpy as np, pandas as pd, sys

# paths
OUT_DIR = "/path/to/hmmix/count_archaic_alleles"
SEGMENTS = f"{OUT_DIR}/MXB_haploid_imputed_fragments_len_and_similarity_filtered.txt"

chrom = sys.argv[1]
segments = pd.read_csv(SEGMENTS, sep="\t")
segments_subset = segments[segments["chrom"] == f"chr{chrom}"]
hap_da = pd.read_csv(f"{OUT_DIR}/MXB_5833.chr{chrom}.b38QC.phased_ac_matrix_archaic.txt", sep="\t")
haploid_ids = segments_subset["id"].unique().tolist()
all_results = []
for haploid_id in haploid_ids:
    results = []
    # archaic SNPs where this haplotype carries the archaic allele (ALT = 1, REF = 0)
    mask = (
        ((hap_da["archaic_allele"] == hap_da["ALT"]) & (hap_da[haploid_id] == 1)) |
        ((hap_da["archaic_allele"] != hap_da["ALT"]) & (hap_da[haploid_id] == 0))
    )
    matched = hap_da.loc[
        mask,
        ["POS", "n_only", "d_only", "shared"]
    ].copy()
    # count them inside each tract of this haplotype
    id_segments = segments_subset[segments_subset["id"] == haploid_id]
    for row in id_segments.itertuples(index=False):
        seg = matched[(matched["POS"] >= row.start) & (matched["POS"] <= row.end)]
        results.append({
            "segment_id": f"{row.chrom}_{row.start}_{row.end}",
            "id": haploid_id,
            "n_archaic_alleles": len(seg),
            "n_only": int(seg["n_only"].sum()),
            "d_only": int(seg["d_only"].sum()),
            "shared": int(seg["shared"].sum()),
            "positions": ",".join(map(str, seg["POS"].tolist()))})
    all_results.extend(results)
output_file = f"{OUT_DIR}/MXB_ac_haploid_imputed_fragments_chr{chrom}.txt"
da = pd.DataFrame(all_results)
da.to_csv(output_file, sep="\t", header=True, index=False)
