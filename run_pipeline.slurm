#!/bin/bash
#SBATCH --job-name=bicarb_evo
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=8:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Bicarbonate transporter evolution -- steps 0-6 (download -> HyPhy).
#
#   cd <this project folder>          # log paths above are relative to where you submit from
#   mkdir -p logs                     # SLURM does not create the log folder
#   bash scripts/00_download.sh       # on the login node, if compute nodes have no internet
#   bsc426-submit run_pipeline.slurm
#
# ---------------------------------------------------------------------------
# WHERE THE REQUESTS ABOVE COME FROM -- ESTIMATED, NOT YET MEASURED
#
#   Input: 3 species (up to 8 with the optional ones) x ~20,000 proteins.
#   Heaviest steps: OrthoFinder all-vs-all DIAMOND search (scales with
#   species^2), then HyPhy MEME on 12 genes.
#
#     --cpus-per-task=16  OrthoFinder/DIAMOND and IQ-TREE use them; HyPhy uses CPU=16
#     --mem=16G           DIAMOND on <=8 nematode proteomes should stay well below this
#     --time=8:00:00      generous guess for 8 species; 3 species should take far less
#
# After the first run, replace these with measured numbers, as in the module scripts:
#   sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU,AllocCPUS
# Then set --mem to ~3-4x MaxRSS and --time to ~3-4x Elapsed.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$(readlink -f "$0")")}"
export THREADS=${SLURM_CPUS_PER_TASK:-$(nproc)}
export CPU=$THREADS
echo "bicarb_evo: job ${SLURM_JOB_ID:-local}, $THREADS threads on $(hostname), $(date)"

# Software: conda env from config/environment.yml. If your course uses 'module load' instead, replace this line.
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate bicarb_evo

bash scripts/record_versions.sh
bash scripts/00_download.sh             # skips files already downloaded on the login node
python3 scripts/01_prep_proteomes.py
bash scripts/02_orthofinder.sh
python3 scripts/03_extract_orthologs.py
bash scripts/04_align.sh
bash scripts/05_trees.sh
bash scripts/06_hyphy.sh
echo "Done $(date). Next: check results/ortholog_table.tsv and results/aln/*.qc.txt, then the AlphaFold steps."
