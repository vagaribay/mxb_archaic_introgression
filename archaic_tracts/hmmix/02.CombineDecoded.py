### Written by Valeria Anorve-Garibay

# combine the hmmix decoded files of all individuals into one table
# input: decoded_autosomes/{name}/decoded.{ind}.autosome.warchaicpop.hap{1,2}.txt (01.run_ingroup_train_decode.sh)
# adds name (individual), haplotype, pop, region and id (name_haplotype) to the hmmix columns
# usage: python3 02.CombineDecoded.py <decoded dir> <metadata> <output>
# metadata: tab-separated file with sample, pop and region (with header)
# e.g. python3 02.CombineDecoded.py decoded_autosomes/MXB-imputed MXB-imputed.metadata hg38_MXB-imputed_segments_raw.txt
# e.g. python3 02.CombineDecoded.py decoded_autosomes/MXB-WGS MXB-WGS.metadata hg38_MXB-WGS_segments_raw.txt
# TODO: reconstructed; check against how the files were concatenated

import glob, os, re, sys
import pandas as pd

decoded_dir = sys.argv[1]
metadata = pd.read_csv(sys.argv[2], sep="\t")
out_file = sys.argv[3]

all_da = []
for f in sorted(glob.glob(os.path.join(decoded_dir, "decoded.*.autosome.warchaicpop.hap*.txt"))):
    # individual and haplotype from the file name
    m = re.match(r"decoded\.(.+)\.autosome\.warchaicpop\.(hap[12])\.txt", os.path.basename(f))
    name, haplotype = m.group(1), m.group(2)
    da = pd.read_csv(f, sep="\t")
    da["name"] = name
    da["haplotype"] = haplotype
    all_da.append(da)

combined = pd.concat(all_da, ignore_index=True)
combined = combined.merge(metadata[["sample", "pop", "region"]], left_on="name", right_on="sample", how="left").drop(columns="sample")
combined["id"] = combined["name"] + "_" + combined["haplotype"]
combined.to_csv(out_file, sep="\t", index=False)
