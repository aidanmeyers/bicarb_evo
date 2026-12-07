#!/bin/bash
#SBATCH --job-name=bicarb_trim
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=0:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# abts-2 BUSTED-MH without the C-terminal ~75 residues (measured: ~4 min per gene for full-length BUSTED-MH)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate bicarb_evo
export CPU=${SLURM_CPUS_PER_TASK:-8}
hyphy busted --alignment results/aln/abts-2_noCterm.codon.aln --tree results/trees/abts-2.nwk \
  --srv Yes --multiple-hits Double+Triple --output results/hyphy/abts-2_noCterm.BUSTED-MH.json
python3 -c "import json;print('abts-2 without C-terminus, BUSTED-MH p =', json.load(open('results/hyphy/abts-2_noCterm.BUSTED-MH.json'))['test results']['p-value'])"
