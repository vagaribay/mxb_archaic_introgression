#!/bin/bash
#SBATCH --mem=180G
#SBATCH -J train_TRACTINATOR_mxb_imputed
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 45:00:00
#SBATCH -p gpu --gres=gpu:1
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 3 || $# == 4 ]] || die "Usage: $0 DATA_DIR MODEL_DIR TRAIN_VCF [SOURCE_MANIFEST] (use . for TRAIN_VCF with a manifest)"

mxb_modules "${MXB_CUDA_MODULE:-cuda/11.8.0}"
mxb_activate

data_dir=$1
save_dir=$2
mkdir -p "$save_dir"

model="cnn"
lr=5e-5
epochs=20
vcf_opts=(--vcf "$3")
if [[ $# == 4 ]]; then vcf_opts+=(--source-manifest "$4"); fi

# CNN
python -m src.model.train -b 32 -d "$data_dir" -l "$lr" -m "$model" -o adamw \
  -e "$epochs" -s "$save_dir" --daf -i 0 -w 5000 "${vcf_opts[@]}"
