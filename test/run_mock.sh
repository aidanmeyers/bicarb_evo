#!/usr/bin/env bash
# Runs the Python steps of the pipeline on the simulated data from make_mock.py.
set -euo pipefail
cd "$(dirname "$0")"
S=../../scripts
cd mock
python3 $S/01_prep_proteomes.py --species species.tsv --raw data/raw --out data
python3 $S/03_extract_orthologs.py --of of --targets targets.tsv --names data/Cele_gene_names.tsv --data data --out results
python3 $S/04b_alignment_qc.py --prot results/aln/abts-1.prot.aln --codon results/aln/abts-1.codon.aln --out results/aln/abts-1
python3 $S/07_summarize_hyphy.py --dir results/hyphy --out results/hyphy_summary
python3 $S/08_make_af3_jobs.py --orthologs results/orthologs --out results/af3_jobs --dimer
python3 $S/09_structure_compare.py --locus abts-1 --af3 results/af3 --domains domains.tsv --aln results/aln/abts-1.prot.aln --out results/structure
python3 $S/10_plot_confidence.py --af3 results/af3 --out results/figures/af3
python3 $S/11_integrate.py --locus abts-1 --res results
python3 $S/12_chimerax_files.py --locus abts-1 --res results
