#!/bin/bash
#SBATCH --mem=450G
#SBATCH -J TRACTINATOR_preprocess_mxb_imputed_train
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH -p batch
#SBATCH -N 1
#SBATCH -t 40:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# -ge 7 && $# -le 9 ]] || die "Usage: $0 CHR TRAIN_VCF YRI_VCF TRAIN_MAP YRI_SAMPLES INTRO_MAP DATA_DIR [NUM_WINDOWS [START_WINDOW]]"
chr=$1
data_dir=$7
mkdir -p "$data_dir"
mxb_activate

ulimit -n 20000
time python -m src.vcf.preprocess_vcf \
  -v "$2" -y "$3" -s "$4" -ys "$5" -i "$6" \
  -d "$data_dir" -n "${8:-1000}" -t "${SLURM_CPUS_PER_TASK:-64}" -c "$chr" --start "${9:-0}"
