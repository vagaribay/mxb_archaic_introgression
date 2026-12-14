#!/bin/bash
#SBATCH --mem=100G
#SBATCH -J TRACTINATOR_preprocess_mxb_maps
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=62
#SBATCH -N 1
#SBATCH -t 34:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 6 ]] || die "Usage: $0 NUM_WINDOWS CHR DATA_DIR MXB_MAP YRI_SAMPLES INTRO_MAP"
data_dir=$3
mxb_modules
mxb_activate

ulimit -n 22000
time python -m src.vcf.preprocess_vcf \
  -v "$data_dir/mxb.vcf" -s "$4" -y "$data_dir/yri.vcf" -ys "$5" -i "$6" \
  -d "$data_dir" -n "$1" -t "${SLURM_CPUS_PER_TASK:-62}" --step 100 -c "$2"
