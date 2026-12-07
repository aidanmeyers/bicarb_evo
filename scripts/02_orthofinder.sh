#!/usr/bin/env bash
# Step 2: build orthogroups yourself from the whole proteomes (professor's recommendation).
# DIAMOND all-vs-all search, then OrthoFinder's default gene-tree method (FAMSA + FastTree in OrthoFinder 3).
# Publication-quality family trees are built separately with IQ-TREE in step 5.
#
# Restart-friendly: if a previous run already finished the DIAMOND search (the slow ~15 min part for 8 species),
# its results are reused with -b instead of searching again. Set FRESH=1 to force a clean start.
set -euo pipefail
cd "$(dirname "$0")/.."
THREADS=${THREADS:-16}
OF=data/proteomes/OrthoFinder

prev=""
if [[ ${FRESH:-0} != 1 && -d $OF ]]; then
  # newest WorkingDirectory that contains finished DIAMOND results
  prev=$(ls -td $OF/Results_*/WorkingDirectory 2>/dev/null | while read -r d; do
           ls "$d"/Blast* >/dev/null 2>&1 && { echo "$d"; break; }; done || true)
fi

if [[ -n $prev ]]; then
  echo "Reusing DIAMOND results from $prev"
  orthofinder -b "$prev" -t "$THREADS" -a 4
else
  rm -rf "$OF"
  orthofinder -f data/proteomes -t "$THREADS" -a 4 -S diamond
fi

# Link the newest completed results as results_orthofinder/
# (OrthoFinder 2: Orthologues/ ; OrthoFinder 3: Orthologs/)
res=$(find $OF -maxdepth 3 -type d \( -name Orthologues -o -name Orthologs \) -printf '%T@ %h\n' | sort -n | tail -1 | cut -d' ' -f2-)
[[ -n $res ]] || { echo "ERROR: OrthoFinder finished without an Orthologues/Orthologs folder" >&2; exit 1; }
ln -sfn "$(readlink -f "$res")" results_orthofinder
echo "OrthoFinder results linked at results_orthofinder/ -> $(readlink results_orthofinder)"
