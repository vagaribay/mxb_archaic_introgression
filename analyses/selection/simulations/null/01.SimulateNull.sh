#!/bin/bash
#SBATCH --time=01:00:00
#SBATCH --mem=10G
#SBATCH --cpus-per-task=1
#SBATCH --array=1-1000
#SBATCH -o logs/rep_%a.out
#SBATCH -e logs/rep_%a.err

### Written by Valeria Anorve-Garibay
# 1,000 neutral replicates, one per array task (seed = replicate index + 1)
# run from the folder with 01.SimulateNull.py and MX_demographic_model_with_archaic_intro.yaml

# paths
OUT_DIR=/path/to/selection/simulations/results

mkdir -p ${OUT_DIR} logs

python 01.SimulateNull.py ${SLURM_ARRAY_TASK_ID} ${OUT_DIR}
