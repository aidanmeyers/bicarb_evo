#!/usr/bin/env bash
# Step 5: phylogenies.
#  (a) Family trees (all SLC4 or all SLC26 members across species): show orthology vs paralogy;
#      use these to check / resolve the orthologs chosen in step 3.
#  (b) Per-gene trees on the codon alignment: the tree HyPhy uses. With 3 sequences the unrooted
#      topology is fixed, so a star tree is written instead of running IQ-TREE.
set -euo pipefail
cd "$(dirname "$0")/.."
IQ=$(command -v iqtree2 || command -v iqtree3 || command -v iqtree)
THREADS=${THREADS:-AUTO}
mkdir -p results/trees
for aln in results/aln/family_*.trim.aln; do
  f=$(basename "$aln" .trim.aln)
  "$IQ" -s "$aln" -m MFP -B 1000 -alrt 1000 -T "$THREADS" --prefix "results/trees/$f" -redo -quiet
done
for aln in results/aln/*.codon.aln; do
  locus=$(basename "$aln" .codon.aln)
  n=$(grep -c '>' "$aln")
  if (( n >= 4 )); then
    "$IQ" -s "$aln" -st DNA -m MFP -B 1000 -T "$THREADS" --prefix "results/trees/$locus" -redo -quiet
    cp "results/trees/$locus.treefile" "results/trees/$locus.nwk"
  else
    echo "($(grep '>' "$aln" | sed 's/>//' | cut -d' ' -f1 | paste -sd, -));" > "results/trees/$locus.nwk"
    echo "$locus: $n sequences -> star tree"
  fi
done
