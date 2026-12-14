#!/bin/bash
#SBATCH --mem=70G
#SBATCH -J analyze_mxb
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 25:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err

set -euo pipefail
source "${MXB_PUB_DIR:-${TRACTINATOR_REPO:-$PWD}/scripts/mxb_pub}/common.sh"
[[ $# == 3 ]] || die "Usage: $0 MERGED_MSP_DIR PLOT_DIR ANALYSIS_POP_MAP"
msp_dir=$(realpath -e "$1")
pop_map=$(realpath -e "$3")
for chr in {1..22}; do
    [[ -s "$msp_dir/chr${chr}_merged.msp" ]] || die "Missing or empty chromosome MSP: $msp_dir/chr${chr}_merged.msp"
done
mkdir -p "$2"
mxb_modules gsl openblas
mxb_activate

# The analysis writes plot_data.pkl to its working directory; keep it with this plot.
cd "$2"
umask 077
python -m src.analysis.mxb "$msp_dir" "$PWD" "$pop_map"
