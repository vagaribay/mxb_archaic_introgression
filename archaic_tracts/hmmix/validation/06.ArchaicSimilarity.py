#!/usr/bin/env python3

### Written by Valeria Anorve-Garibay

# Similarity (match rate) of archaic segments to the archaic genomes (SI 4.2)
# For each segment, compare the SNPs shared between an individual's genome and an archaic genome
# (Altai Neanderthal, Vindija33.19, Denisova). A site is a match if the individual and the archaic genome
# share an allele. Similarity = matching sites / compared sites in the segment.
# The highest similarity across the three archaic genomes is reported per segment (nearest_similarity).
# usage: 06.ArchaicSimilarity.py <ind> <mode> <genotype_type>
# mode: fragment set (Raw: Shared/New segments, Human: Non-archaic regions, LenFiltered: imputed segments >= 40 kb)
# genotype_type: original (MXB-WGS), imputed (MXB-imputed) or outgroup (HGDP Biaka)
# outputs (per individual) in the genotype_type folder:
# {ind}_{archaic}_{mode}_SNPrecords.txt (one row per compared SNP)
# {ind}_{mode}_Similarity.txt (one row per segment, all archaics)

import gzip
import argparse
import os
import pandas as pd
from functools import reduce, partial
from multiprocessing import Pool

# paths
ARCHAIC_VCF = "/path/to/archaic_genomes/GRCh38/SkovFiles/individuals_highcov.QC.{chrom}.vcf.gz"
WGS_VCF = "/path/to/IndigenousMXB/VCF_QC/phased_panel/indigenous_mxb_filtered_SNPs_GRCh38.{chrom}.QC.phased.vcf.gz"
IMPUTED_VCF = "/path/to/MXB-imputed/MXB_b151_b38_QC/Archaic_Regions_GT/MXB_5833.{chrom}.GT_ArchaicRegions.vcf.gz"
BIAKA_VCF = "/path/to/HGDP/hgdp_wgs.Biaka.{chrom}.bi_allelic.vcf.gz"
MXB_WGS_IDS = "/path/to/MXB50genomes.SAMPLE_ID"
BED_DIR = "/path/to/MatchRateToArchaic/bed_files"
OUT_DIR = "/path/to/MatchRateToArchaic/Similarity_Records"

def create_map_file(ind, archaic_ind, mode, chrom, decode_fname, archaic_vcf_fname, pop_vcf_fname):
    # Read the segment (bed-like) file and keep only segments on this chromosome.
    # the header row is skipped because its first column is not "chrN"
    with open(decode_fname, 'r') as map_file:
        map_lines = [line.strip() for line in map_file if line.strip()]
    chrom_segments = [line.split() for line in map_lines if line.split()[0] == chrom]

    # Archaic VCF 
    if archaic_vcf_fname.endswith('.gz'):
        vcf_archaic = gzip.open(archaic_vcf_fname, 'rt')
    else:
        vcf_archaic = open(archaic_vcf_fname,'r')

    # Modern VCF 
    if pop_vcf_fname.endswith('.gz'):
        vcf_pop = gzip.open(pop_vcf_fname, 'rt')
    else:
        vcf_pop = open(pop_vcf_fname,'r')

    for line in vcf_pop:
        if not line.startswith("#CHROM"):
            continue
        pop_cols = line.strip().split()
        try:
            pop_idx = pop_cols.index(ind)
        except ValueError:
            raise ValueError(f"Individual {ind} not found in population VCF")
        break

    for line in vcf_archaic:
        if not line.startswith("#CHROM"):
            continue
        arch_cols = line.strip().split()
        try:
            arch_idx = arch_cols.index(archaic_ind)
        except ValueError:
            raise ValueError(f"Individual {archaic_ind} not found in archaic VCF")
        break

    # start the archaic parsing with its first data line.
    sline2 = next(vcf_archaic).split()
    
    snp_records = []
    uncomparable_segments = [] 
    # Walk each segment in order. Both VCFs are parsed as shared, position-sorted
    # iterators, so this assumes segments and VCF records are sorted by position.
    for segment in chrom_segments:
        seg_chr, seg_start, seg_end = segment[0], int(segment[1]), int(segment[2])
        segment_id = f"{seg_chr}_{seg_start}_{seg_end}"
        # Parse population SNPs falling inside the current segment.
        for line1 in vcf_pop:
            sline1 = line1.split()
            pos1, snp_id, ref1, alt1 = int(sline1[1]), sline1[2], sline1[3], sline1[4]

            # Skip SNPs before the segment start.
            if pos1 < seg_start:
                continue

            # Past the segment end: stop reading for this segment.
            if pos1 > seg_end:
                break

            # Advance the archaic it until it reaches or passes the pop SNP.
            try:
                while int(sline2[1]) < pos1:
                    sline2 = next(vcf_archaic).split()
            except StopIteration:
                print(f"No more archaic SNPs. Remaining segment: {segment_id}")
                break

            # Positions match in both VCFs, compare alleles.
            if int(sline2[1]) == pos1:
                is_match = "NaN"
                geno_pop = sline1[pop_idx]
                geno_arch = sline2[arch_idx]
                
                # Only score sites with non-missing genotypes in both genomes.
                if '.' not in geno_pop and '.' not in geno_arch:
                    # Allele sets from the GT (positions 0 and 2, e.g. "0|1" -> {0,1}).
                    gen_pop = set([geno_pop[0], geno_pop[2]])
                    gen_arch = set([geno_arch[0], geno_arch[2]])
                    # Match if the individual and archaic share any allele.
                    is_match = "match" if gen_pop & gen_arch else "mismatch"

                # One record per compared SNP.
                snp_records.append([
                    ind,
                    segment_id,
                    sline1[0],
                    pos1,
                    snp_id,
                    f"{ref1}/{alt1}",       # REF/ALT pop
                    f"{sline2[3]}/{sline2[4]}", # REF/ALT archaic
                    geno_pop[0:3],
                    geno_arch[0:3],
                    is_match
                ])

    vcf_pop.close()
    vcf_archaic.close()
    return snp_records

def process_chr(chr_num, ind, archaic_ind, mode, genotype_type, decode_fname):
    chrom = f"chr{chr_num}"
    archaic_vcf_fname = ARCHAIC_VCF.format(chrom=chrom)
    if genotype_type == "original":
        pop_vcf_fname = WGS_VCF.format(chrom=chrom)
    elif genotype_type == "imputed":
        pop_vcf_fname = IMPUTED_VCF.format(chrom=chrom)
    elif genotype_type == "outgroup":
        pop_vcf_fname = BIAKA_VCF.format(chrom=chrom)
        # Outgroup (non-Human): run the same individual's segments against every
        # MXB individual's fragment set, tagging each record with the MXB ID.
        if mode != "Human":
            all_snp_records = []
            with open(MXB_WGS_IDS) as file:
                individuals = [line.strip() for line in file]
                for MXB_ind in individuals:
                    decode_fname = f"{BED_DIR}/{MXB_ind}_FragmentsInImputed-{mode}.bed"
                    snp_records = create_map_file(ind, archaic_ind, mode, chrom, decode_fname, archaic_vcf_fname, pop_vcf_fname)
                    snp_records = [row + [MXB_ind] for row in snp_records]
                    all_snp_records.extend(snp_records) 
                return all_snp_records
    return create_map_file(ind, archaic_ind, mode, chrom, decode_fname, archaic_vcf_fname, pop_vcf_fname)

def compute_similarity(snp_fname, ind, archaic_ind, mode, genotype_type, index_cols):
    # Load this archaic's SNP records and recover segment coordinates from SEGMENT_ID.
    snps_da = pd.read_csv(snp_fname, sep="\t")
    chrom_split = snps_da["SEGMENT_ID"].str.split("_", expand=True)
    snps_da["seg_start"] = chrom_split[1].astype(int)
    snps_da["seg_end"] = chrom_split[2].astype(int)
    
    # Sanity check: every SNP must lie within its segment.
    mask = (snps_da["POS"] >= snps_da["seg_start"]) & (snps_da["POS"] <= snps_da["seg_end"])
    if not mask.all():
        bad_row = snps_da[~mask].iloc[0]
        raise ValueError(f"SNP at POS {bad_row['POS']} is outside segment {bad_row['SEGMENT_ID']}!")
        
    # Per segment, count match / mismatch outcomes (the is_match column is named
    # after the archaic). Denominator excludes missing ("NaN") sites.
    summary = (snps_da.groupby(index_cols)[archaic_ind].value_counts().unstack(fill_value=0).reset_index())
    summary["n_" + archaic_ind] = summary.get("match", 0) + summary.get("mismatch", 0)
    summary = summary.rename(columns={"match": "n_match_" + archaic_ind, "mismatch": "n_mismatch_" + archaic_ind})
    summary["similarity_" + archaic_ind] = (summary["n_match_" + archaic_ind] / summary["n_" + archaic_ind])

    return summary

def process_similarity_da(all_similarities, archaic_inds, ind, genotype_type, mode, out_dir, index_cols):
    # Merge the three per-archaic similarity tables on the segment index.
    da_out = reduce(lambda left, right: pd.merge(left, right, on=index_cols, how="outer"), all_similarities)

    # Recover per-segment coordinates and attach run metadata.
    chrom_split = da_out["SEGMENT_ID"].str.split("_", expand=True)
    da_out["chrom"] = chrom_split[0]
    da_out["start"] = chrom_split[1].astype(int)
    da_out["end"] = chrom_split[2].astype(int)
    da_out["len"] = da_out["end"] - da_out["start"]
    da_out["ind"] = ind
    da_out["geno_type"] = genotype_type
    da_out["mode"] = mode

    # Reorder so metadata columns lead and archaic-specific columns follow.
    meta_cols = index_cols + ["chrom", "start", "end", "len", "ind", "geno_type", "mode"]
    archaic_cols = [c for c in da_out.columns if c not in meta_cols]
    da_out = da_out[meta_cols + archaic_cols]

    # Highest similarity across the three archaics, and which archaic it was.
    archaic_cols = ["similarity_" + archaic for archaic in archaic_inds]
    da_out["nearest_similarity"] = da_out[archaic_cols].max(axis=1)
    da_out["nearest_archaic_ind"] = da_out[archaic_cols].idxmax(axis=1).str.replace("similarity_", "")

    # Write the per-segment similarity table.
    os.makedirs(out_dir, exist_ok=True)
    out_sim_fname = f"{out_dir}/{ind}_{mode}_Similarity.txt"
    da_out.to_csv(out_sim_fname, sep="\t", index=False)

def main():
    # Command-line interface.
    parser = argparse.ArgumentParser(description="Compute archaic match rates (similarity) per individual.")
    parser.add_argument("ind", type=str, help="Individual ID to process.")
    parser.add_argument("mode", type=str, choices=["Raw", "Human", "LenFiltered"], help="Fragment mode to use")
    parser.add_argument("genotype_type", type=str, choices=["original", "imputed", "outgroup"], help="Type of genotype data to use")
    parser.add_argument("--header_cols", type=str, default="IND,SEGMENT_ID,CHR,POS,ID,REF/ALT_POP,REF/ALT_ARCHAIC,ALLELE_POP,ALLELE_ARCHAIC",
                        help="Comma-separated list of header column names for SNP output")
    parser.add_argument("--index_cols", type=str, default="SEGMENT_ID",
                        help="Comma-separated list of index columns for similarity computation")
    args = parser.parse_args()

    ind = args.ind
    mode = args.mode
    genotype_type = args.genotype_type
    header_cols_base = [col.strip() for col in args.header_cols.split(",")]
    index_cols = [col.strip() for col in args.index_cols.split(",")]

    # Three archaic reference genomes to compare against.
    archaic_inds = ["AltaiNeandertal", "Vindija33.19", "Denisova"]
    out_dir = f"{OUT_DIR}/{genotype_type}"
    os.makedirs(out_dir, exist_ok=True)

    # Fragment (segment) file: per-individual unless mode == "Human" (one shared file).
    decode_fname = f"{BED_DIR}/{ind}_FragmentsInImputed-{mode}.bed" \
        if mode != "Human" else f"{BED_DIR}/FragmentsInImputed-Human.bed"

    all_similarities = []
    for archaic_ind in archaic_inds:
        print(f"Processing {archaic_ind} for ind: {ind}") 
        # SNP-record header: base columns + this archaic's match column (+ MXB_IND for outgroup).
        header_cols = header_cols_base + [archaic_ind]
        if genotype_type == "outgroup" and mode != "Human":
            header_cols = header_cols + ["MXB_IND"]

        # Process all 22 autosomes in parallel.
        pool = Pool(processes=22)
        worker = partial(process_chr, ind=ind, archaic_ind=archaic_ind, mode=mode, genotype_type=genotype_type, decode_fname=decode_fname)
        results = pool.map(worker, range(1, 23))
        pool.close()
        pool.join()

        # Flatten per-chromosome results and write the SNP-record file.
        all_snp_records = []
        for snp_records in results:
            all_snp_records.extend(snp_records)
        snp_fname = f"{out_dir}/{ind}_{archaic_ind}_{mode}_SNPrecords.txt"
        with open(snp_fname, "w") as snp_out:
            snp_out.write("\t".join(header_cols) + "\n")
            for rec in all_snp_records:
                snp_out.write("\t".join(map(str, rec)) + "\n")

        # Collapse SNP records to per-segment similarity for this archaic.
        print(f"Computing similarity per fragment...") 
        similarity = compute_similarity(snp_fname, ind, archaic_ind, mode, genotype_type, index_cols)
        all_similarities.append(similarity)

    # Combine the three archaics and write the final per-segment table.
    process_similarity_da(all_similarities, archaic_inds, ind, genotype_type, mode, out_dir, index_cols)
    print("Done.")
    print(f"Saved results for {ind}...")
   

if __name__ == "__main__":
    main()