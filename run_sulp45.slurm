#!/bin/bash
#SBATCH --job-name=bicarb_s45
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=1:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# sulp-4 and sulp-5 (orthologs assigned from the SLC26 family tree): alignment -> QC -> gene tree ->
# HyPhy BUSTED, aBSREL, FEL, MEME + BUSTED with multiple hits.
# MEASURED for comparison: part 2 did 10 genes x 4 tests in ~45 min; BUSTED-MH ~4 min per gene.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate bicarb_evo
export CPU=${SLURM_CPUS_PER_TASK:-8}
IQ=$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
for g in sulp-4 sulp-5; do
  echo "$(date +%T) $g: align"
  mafft --localpair --maxiterate 1000 --thread $CPU --quiet results/orthologs/$g.faa > results/aln/$g.prot.aln
  pal2nal.pl results/aln/$g.prot.aln results/orthologs/$g.fna -output fasta -codontable 1 > results/aln/$g.codon.aln
  python3 scripts/04b_alignment_qc.py --prot results/aln/$g.prot.aln --codon results/aln/$g.codon.aln --out results/aln/$g
  echo "$(date +%T) $g: tree"
  "$IQ" -s results/aln/$g.codon.aln -st DNA -m MFP -B 1000 -T $CPU --prefix results/trees/$g -redo -quiet
  cp results/trees/$g.treefile results/trees/$g.nwk
  o=results/hyphy/$g
  for t in busted absrel fel meme; do
    echo "$(date +%T) $g: $t"
    case $t in
      busted) hyphy busted --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk --srv Yes --output $o.BUSTED.json > $o.BUSTED.log 2>&1 ;;
      absrel) hyphy absrel --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk --output $o.aBSREL.json > $o.aBSREL.log 2>&1 ;;
      fel)    hyphy fel --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk --pvalue 0.1 --output $o.FEL.json > $o.FEL.log 2>&1 ;;
      meme)   hyphy meme --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk --pvalue 0.1 --output $o.MEME.json > $o.MEME.log 2>&1 ;;
    esac
  done
  echo "$(date +%T) $g: BUSTED-MH"
  hyphy busted --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk --srv Yes \
    --multiple-hits Double+Triple --output $o.BUSTED-MH.json > $o.BUSTED-MH.log 2>&1
done
python3 scripts/07_summarize_hyphy.py --dir results/hyphy --out results/hyphy_summary
python3 -c "
import json
for g in ['sulp-4','sulp-5']:
    b=json.load(open(f'results/hyphy/{g}.BUSTED.json'))['test results']['p-value']
    m=json.load(open(f'results/hyphy/{g}.BUSTED-MH.json'))['test results']['p-value']
    print(g, 'BUSTED p =', b, ' BUSTED-MH p =', m)"
echo "Done $(date)"
