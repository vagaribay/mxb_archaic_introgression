#!/bin/bash
#SBATCH --mem=440G
#SBATCH -J merge_mxb_msp
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 12:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 3 ]] || die "Usage: $0 SPLIT_MSP_DIR MERGED_MSP_DIR MXB_MAP"
[[ $(realpath -m "$1") != "$(realpath -m "$2")" ]] || die "Use a separate output directory."
mkdir -p "$2"
mxb_modules gsl openblas
mxb_activate

# Same merged-MSP call as in src/analysis/mxb.py, starting from the split MSPs.
python - "$1" "$2" "$3" <<'PY'
import sys
from src.analysis import MSPAnalyzer

split_dir, merged_dir, pop_map = sys.argv[1:]
dataset = MSPAnalyzer(split_dir, merged_dir, pop_map, merged_msp=False)
dataset.write_haplotype_msps(merged_dir, 3)
PY
