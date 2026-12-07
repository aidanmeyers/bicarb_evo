#!/bin/bash
#SBATCH --job-name=bicarb_p1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=6:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Bicarbonate transporter evolution -- part 1 of 2: proteomes -> OrthoFinder -> orthologs
#
#   cd $BSC426_ME/bicarb_evo && mkdir -p logs
#   bsc426-submit run_part1.slurm
#
# Short --time on purpose: the scheduler can backfill a short job into a gap long requests wait for.
# Requests are ESTIMATES for 3 species (not yet measured). After the run:
#   sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU,AllocCPUS
# If you enable the optional species, roughly double --time for part 1.
set -euo pipefail
# Project folder = where you submitted from (SLURM copies this script elsewhere, so $0 can't be used).
# Override if needed:  PROJECT_DIR=/path/to/bicarb_evo bsc426-submit run_pipeline.slurm
cd "${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
if [[ ! -f config/species.tsv ]]; then
  echo "ERROR: $(pwd) is not the bicarb_evo folder. Submit from inside it, or set PROJECT_DIR." >&2; exit 1
fi
export THREADS=${SLURM_CPUS_PER_TASK:-$(nproc)}
export CPU=$THREADS
echo "bicarb_evo: job ${SLURM_JOB_ID:-local}, $THREADS threads on $(hostname), $(date)"

# Software: conda env from config/environment.yml. If your course uses 'module load' instead, replace this line.
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate bicarb_evo

bash scripts/record_versions.sh
bash scripts/00_download.sh             # skips files already downloaded
python3 scripts/01_prep_proteomes.py
bash scripts/02_orthofinder.sh
python3 scripts/03_extract_orthologs.py

echo "Done $(date). Check results/ortholog_table.tsv, then submit run_part2.slurm."
