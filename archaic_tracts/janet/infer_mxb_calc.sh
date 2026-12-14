#!/bin/bash
#SBATCH --mem=10G
#SBATCH -J infer_mxb_calc
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH -t 30:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 4 ]] || die "Usage: $0 NUM_WINDOWS DATA_DIR MODEL_DIR SOURCE_POP_MAP"
data_dir=$2
save_dir=$3
mxb_modules
mxb_activate

model="cnn"
lr=5e-5
python -m src.model.infer -d "$data_dir" -l "$lr" -m "$model" -o adamw -md "$save_dir" --daf \
  -i 0 -mw "$1" -ws 100 --data-vcf "$data_dir/mxb.vcf" \
  --calculate-dafs --source-vcf "$data_dir/train.vcf" --population-map "$4" \
  -t "${SLURM_CPUS_PER_TASK:-1}"
