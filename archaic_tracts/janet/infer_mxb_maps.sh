#!/bin/bash
#SBATCH --mem=40G
#SBATCH -J infer_TRACTINATOR_mxb
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -p gpu --gres=gpu:1
#SBATCH -t 40:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 4 ]] || die "Usage: $0 START_WINDOW STOP_WINDOW_EXCLUSIVE DATA_DIR MODEL_DIR"
[[ $1 =~ ^(0|[1-9][0-9]*)$ && $2 =~ ^[1-9][0-9]*$ ]] && (( $1 < $2 )) \
    || die "Expected 0 <= START_WINDOW < STOP_WINDOW_EXCLUSIVE."
data_dir=$3
save_dir=$4
mxb_modules "${MXB_CUDA_MODULE:-cuda/11.8.0}"
mxb_activate

model="cnn"
lr=5e-5
# Inference appends to both output files. Prevent accidental duplicate windows on rerun.
if (( $1 == 0 )); then
    [[ ! -s "$data_dir/results.txt" && ! -s "$data_dir/results_fb.txt" ]] \
        || die "Existing inference output in $data_dir; use a clean directory."
fi
for ((idx = $1; idx < $2; idx++)); do
    [[ -s "$data_dir/win_$idx.csv" ]] || die "Missing preprocessed window $idx in $data_dir"
    [[ -s "$data_dir/aug_daf_$idx.csv" ]] || die "Missing DAFs for window $idx in $data_dir"
done
python -m src.model.infer -d "$data_dir" -l "$lr" -m "$model" -o adamw -md "$save_dir" --daf \
  -i "$1" -mw "$2" -ws 100 --data-vcf "$data_dir/mxb.vcf"
