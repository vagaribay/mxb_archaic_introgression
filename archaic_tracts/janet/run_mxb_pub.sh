#!/bin/bash
#SBATCH --array=1-22
#SBATCH --job-name=msp_filter
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=440G
#SBATCH --cpus-per-task=1

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 6 ]] || die "Usage: $0 MERGED_MSP_DIR FILTERED_MSP_DIR MXB_VCF_DIR ARCHAIC_VCF_DIR OUTGROUP_VCF_DIR OUT_SAMPLES"
chr=${SLURM_ARRAY_TASK_ID:?Submit with sbatch as an array over chromosomes 1-22.}
[[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || die "Expected chromosome 1-22, got $chr"
[[ $(realpath -m "$1") != "$(realpath -m "$2")" ]] || die "Use a separate output directory for filtered MSPs."
mxb_modules gsl openblas
mxb_activate

python "$MXB_PUB_DIR/mxb_pub_filter.py" \
  --msp "$1/chr${chr}_merged.msp" \
  --mxb-vcf "$3/chr${chr}.vcf.gz" \
  --arc-vcf "$4/chr${chr}.vcf.gz" \
  --out-vcf "$5/chr${chr}.vcf.gz" \
  --out-samples "$6" \
  --output "$2/chr${chr}_merged.msp" \
  --min-snps 10
