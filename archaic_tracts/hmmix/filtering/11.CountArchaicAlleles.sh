#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --mem=60G

### Written by Valeria Anorve-Garibay

# archaic alleles per haplotype tract, per chromosome
# 1. phased haplotype matrix at archaic SNPs (11a.PhasedArchaicMatrix.py)
# 2. archaic alleles carried by each haplotype tract (11b.CountArchaicAlleles.py)
# e.g. 'sbatch --array=1-22 11.CountArchaicAlleles.sh'

set -euo pipefail

chrom=${SLURM_ARRAY_TASK_ID}

python3 11a.PhasedArchaicMatrix.py ${chrom}
python3 11b.CountArchaicAlleles.py ${chrom}
