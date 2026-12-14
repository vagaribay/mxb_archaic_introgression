#!/bin/bash
#SBATCH --mem=280G
#SBATCH -J plot_TRACTINATOR_mxb
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 5:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 4 ]] || die "Usage: $0 CHR DATA_DIR MXB_MAP SPLIT_MSP_DIR"
data_dir=$2
res="$data_dir/results.txt"
pos="$data_dir/pos.csv"
pop=$3
mkdir -p "$4"
mxb_modules
mxb_activate

# Same OverlapPlotter calls as the original (local-only) src.plotting.plot CLI.
python - "$res" "$pop" "$pos" 100 "$1" "$4" <<'PY'
import sys
from pathlib import Path
from src.plotting import OverlapPlotter

results_fp, pop_map, pos_csv, resolution, chrom, out_dir = sys.argv[1:]
op = OverlapPlotter(results_fp, pop_map, pos_csv, resolution=int(resolution), out_dir=out_dir)
op.to_msp(int(chrom), str(Path(out_dir) / f'chr{chrom}'))
PY
