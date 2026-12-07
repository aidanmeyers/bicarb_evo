#!/usr/bin/env bash
# Step 4: codon-aware alignment (MAFFT protein alignment -> PAL2NAL back-translation) + QC.
# Per-gene alignments are NOT trimmed: HyPhy handles gaps, and keeping every column means codon site i in
# HyPhy output = protein alignment column i = the same position in the structure tables. Gappy columns are
# flagged in QC and excluded later instead of being deleted.
# Family alignments (for the phylogeny only) are trimmed with trimAl -automated1.
set -euo pipefail
cd "$(dirname "$0")/.."
THREADS=${THREADS:-8}
mkdir -p results/aln
for faa in results/orthologs/*.faa; do
  locus=$(basename "$faa" .faa)
  n=$(grep -c '>' "$faa")
  if (( n < 3 )); then echo "skip $locus: only $n sequences"; continue; fi
  mafft --localpair --maxiterate 1000 --thread "$THREADS" --quiet "$faa" > "results/aln/$locus.prot.aln"
  pal2nal.pl "results/aln/$locus.prot.aln" "results/orthologs/$locus.fna" -output fasta -codontable 1 \
      > "results/aln/$locus.codon.aln"
  python3 scripts/04b_alignment_qc.py --prot "results/aln/$locus.prot.aln" \
      --codon "results/aln/$locus.codon.aln" --out "results/aln/$locus"
done
for fam in results/families/*.faa; do
  f=$(basename "$fam" .faa)
  mafft --auto --thread "$THREADS" --quiet "$fam" > "results/aln/family_$f.aln"
  trimal -in "results/aln/family_$f.aln" -out "results/aln/family_$f.trim.aln" -automated1
done
