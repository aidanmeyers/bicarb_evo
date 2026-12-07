#!/usr/bin/env bash
# Step 6: HyPhy selection analyses on each gene's untrimmed codon alignment + tree.
#   BUSTED (+synonymous rate variation): gene-wide episodic diversifying selection
#   aBSREL: which branches (if any) show episodic diversifying selection
#   FEL:    per-site pervasive purifying / diversifying selection (the main tool for "how constraint is
#           distributed across domains")
#   MEME:   per-site episodic diversifying selection (default p <= 0.1)
set -euo pipefail
cd "$(dirname "$0")/.."
HY=$(command -v hyphy || command -v HYPHYMP)
export CPU=${CPU:-8}
mkdir -p results/hyphy
for aln in results/aln/*.codon.aln; do
  locus=$(basename "$aln" .codon.aln)
  tree=results/trees/$locus.nwk
  [[ -s $tree ]] || { echo "no tree for $locus"; continue; }
  o=results/hyphy/$locus
  "$HY" busted --alignment "$aln" --tree "$tree" --srv Yes --output "$o.BUSTED.json"  > "$o.BUSTED.log" 2>&1
  "$HY" absrel --alignment "$aln" --tree "$tree"              --output "$o.aBSREL.json" > "$o.aBSREL.log" 2>&1
  "$HY" fel    --alignment "$aln" --tree "$tree" --pvalue 0.1 --output "$o.FEL.json"    > "$o.FEL.log" 2>&1
  "$HY" meme   --alignment "$aln" --tree "$tree" --pvalue 0.1 --output "$o.MEME.json"   > "$o.MEME.log" 2>&1
  echo "$locus done"
done
python3 scripts/07_summarize_hyphy.py --dir results/hyphy --out results/hyphy_summary
