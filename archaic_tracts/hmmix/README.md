Archaic tract calling with hmmix (https://github.com/LauritsSkov/Introgression-detection) (steps 1-2), validation of archaic ancestry inference in imputed genomes (SI 4.1-4.2, `validation/`, steps 3-7 and figures 13-14) and filtering of the imputed tracts (SI 4.3, `filtering/`, steps 8-12), which gives the final tracts. Shell and Python scripts were run on the Brown University Oscar cluster (SLURM); R scripts were run locally.

hmmix helpfiles for GRCh38 (callability mask, mutation rates, 1KGP + HGDP outgroup, ancestral sequence and high-coverage archaic variants) were downloaded from https://zenodo.org/records/11212339.

| Step | Script | What | SI / output |
|---|---|---|---|
| 1 | `01.run_ingroup_train_decode.sh` | hmmix per individual: create_ingroup, train (haploid), decode, decode with archaic genomes | SI 3 |
| 2 | `02.CombineDecoded.py` | concatenate the decoded files into one table for MXB-WGS and MXB-imputed | `hg38_MXB-*_segments_raw.txt` |
| 3 | `validation/03.FragmentRecovery.R` | recovery of high-confidence WGS segments (>= 40 kb, >= 10 archaic variants) in imputed genomes | SI 4.1, 99.8% |
| 4 | `validation/04.ClassifySegments.R` | Archaic Shared, Archaic New and Non-archaic segments | SI 4.1 |
| 5 | `validation/05.PrepareSimilarityInputs.sh` | Biaka VCFs and MXB-imputed genotypes in archaic regions | SI 4.2 |
| 6 | `validation/06.ArchaicSimilarity.py` (`validation/06.ArchaicSimilarity.sh`) | similarity of each segment to the archaic genomes (MXB-WGS, MXB-imputed and Biaka genotypes) | SI 4.2 |
| 7 | `validation/07.SimilarityDistance.R` | similarity and distance per class | SI 4.2, Extended Data Fig. 1b,c |
| 8 | `filtering/08.FilterImputedSegments.R` | filter imputed segments of the 5,833 individuals: >= 40 kb and similarity > 0.95 | SI 4.3 |
| 9 | `filtering/09.BackToHaplotypes.R` | filtered individual-level segments back to haplotype tracts | SI 4.3 |
| 10 | `filtering/10.ArchaicSNPs.py` | archaic SNPs per chromosome (homozygous in an archaic, < 0.01 in 1KGP AFR, > 0.01 in MXB) | SI 4.3 |
| 11 | `filtering/11.CountArchaicAlleles.sh` (`filtering/11a.PhasedArchaicMatrix.py`, `filtering/11b.CountArchaicAlleles.py`) | archaic alleles carried by each haplotype tract | SI 4.3 |
| 12 | `filtering/12.FinalTracts.R` | >= 40 kb and >= 10 archaic alleles per haplotype tract; Neanderthal / Denisovan / Ambiguous | final tracts |
| 13 | `validation/13.SuppFig2.R` | Supplementary Fig. 2 | |
| 14 | `validation/14.SuppFigs3-5_EDFig1.R` | Supplementary Figs. 3, 4 and 5 and Extended Data Fig. 1b,c | |
