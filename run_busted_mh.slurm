#!/bin/bash
#SBATCH --job-name=bicarb_bmh
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=2:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
# Robustness check: rerun BUSTED allowing double and triple nucleotide changes per codon
# (--multiple-hits Double+Triple) on the genes significant in the standard BUSTED run.
#
#   cd $BSC426_ME/bicarb_evo && bsc426-submit run_busted_mh.slurm
#
# ESTIMATED: 4 genes x 7-8 sequences x 600-1300 codons; standard BUSTED + 3 other tests took
# about 45 min for 10 genes, the multiple-hit model is slower per gene. Part 2 peaked well under 4G.
set -euo pipefail
cd "${PROJECT_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}"
[[ -f config/species.tsv ]] || { echo "ERROR: submit from the bicarb_evo folder" >&2; exit 1; }
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate bicarb_evo
export CPU=${SLURM_CPUS_PER_TASK:-8}
GENES=${GENES:-"abts-2 sulp-6 abts-3 sulp-7"}

out=results/hyphy_busted_mh.tsv
echo -e "locus\tBUSTED_p\tBUSTED_MH_p\tMH_omega_classes\tdelta_double\tpsi_triple" > $out
for g in $GENES; do
  echo "$(date +%T) BUSTED-MH $g"
  hyphy busted --alignment results/aln/$g.codon.aln --tree results/trees/$g.nwk \
      --srv Yes --multiple-hits Double+Triple --output results/hyphy/$g.BUSTED-MH.json \
      > results/hyphy/$g.BUSTED-MH.log 2>&1
  python3 - "$g" >> $out <<'PY'
import json, sys
g = sys.argv[1]
std = json.load(open(f"results/hyphy/{g}.BUSTED.json"))["test results"]["p-value"]
j = json.load(open(f"results/hyphy/{g}.BUSTED-MH.json"))
p = j["test results"]["p-value"]
fit = j.get("fits", {}).get("Unconstrained model", {})
w = fit.get("Rate Distributions", {}).get("Test", {})
oms = ";".join(f"w={v.get('omega', float('nan')):.3g}(p={v.get('proportion', float('nan')):.3g})" for _, v in sorted(w.items()))
# multiple-hit rate parameters (names differ slightly between HyPhy versions)
def find(d, key):
    if isinstance(d, dict):
        for k, v in d.items():
            if key.lower() in k.lower() and isinstance(v, (int, float)): return v
            r = find(v, key)
            if r is not None: return r
    return None
print(f"{g}\t{std}\t{p}\t{oms}\t{find(fit, 'delta')}\t{find(fit, 'psi')}")
PY
done
echo "Done $(date). Results: $out"
column -t $out
