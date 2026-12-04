#!/bin/bash
#SBATCH --time=12:00:00
#SBATCH --mem-per-cpu=2G
#SBATCH --cpus-per-task=22
#SBATCH --nodes=1

### Written by Valeria Anorve-Garibay

# run 06.ArchaicSimilarity.py for one individual (one per array task)
# $1: file with individual IDs (column 1)
# $2: mode (Raw, Human or LenFiltered)
# $3: genotype_type (original, imputed or outgroup)
# $4: index columns (SEGMENT_ID, or SEGMENT_ID,MXB_IND for Biaka Raw)
# runs used:
# MXB-WGS, 50 individuals:
# sbatch --array=1-50 06.ArchaicSimilarity.sh MXB50genomes.SAMPLE_ID Raw original SEGMENT_ID
# sbatch --array=1-50 06.ArchaicSimilarity.sh MXB50genomes.SAMPLE_ID Human original SEGMENT_ID
# HGDP Biaka (outgroup for the distance):
# sbatch --array=1-n_biaka 06.ArchaicSimilarity.sh Biaka.Individuals Raw outgroup SEGMENT_ID,MXB_IND
# sbatch --array=1-n_biaka 06.ArchaicSimilarity.sh Biaka.Individuals Human outgroup SEGMENT_ID
# MXB-imputed, 5,833 individuals:
# sbatch --array=1-5833 06.ArchaicSimilarity.sh MXB-imputed.SAMPLE_ID LenFiltered imputed SEGMENT_ID

set -euo pipefail

sample_file=$1
MODE=$2
TYPE=$3
INDEX_COLS=$4

INDIVIDUAL_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" <(cut -f1 $sample_file))

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

python3 06.ArchaicSimilarity.py \
    "${INDIVIDUAL_ID}" "${MODE}" "${TYPE}" \
    --header_cols "IND,SEGMENT_ID,CHR,POS,ID,REF/ALT_POP,REF/ALT_ARCHAIC,ALLELE_POP,ALLELE_ARCHAIC" \
    --index_cols "${INDEX_COLS}"
