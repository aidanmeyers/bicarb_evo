# Bicarbonate transporter (SLC4 / SLC26) evolution in *Caenorhabditis*: pipeline

Sequence → orthogroups → codon alignment → phylogeny → HyPhy selection → AlphaFold 3 structures → per-site integration.
Every table uses one coordinate system: **alignment column i = HyPhy codon site i = the same residue in the structure tables.**
That is why per-gene alignments are not trimmed (gappy columns are flagged and excluded instead).

## Setup (once)
```bash
conda env create -f config/environment.yml && conda activate bicarb_evo
bash scripts/record_versions.sh        # -> results/software_versions.txt (put these in Methods)
```
Edit `config/species.tsv`: check each URL/release on WormBase / WormBase ParaSite, and enable optional species
(remove `#opt `). More species = more power for HyPhy; see the project doc.

## Run
| Step | Command | Output |
|---|---|---|
| 0 Download CDS + C. elegans GFF3 | `bash scripts/00_download.sh` | `data/raw/`, `MANIFEST.tsv` (URLs, dates, md5) |
| 1 Longest valid isoform per gene, translate | `python3 scripts/01_prep_proteomes.py` | `data/proteomes/*.faa`, `data/cds/*.fna`, `data/prep_qc.tsv` |
| 2 Orthogroups (whole proteomes) | `bash scripts/02_orthofinder.sh` | `results_orthofinder/` |
| 3 Pull target orthologs | `python3 scripts/03_extract_orthologs.py` | `results/orthologs/`, `results/families/`, `results/ortholog_table.tsv` |
| 4 MAFFT L-INS-i + PAL2NAL + QC | `bash scripts/04_align.sh` | `results/aln/*.codon.aln`, `*.qc.txt` (PAL2NAL check, dS saturation) |
| 5 Family + gene trees (IQ-TREE) | `bash scripts/05_trees.sh` | `results/trees/` |
| 6 HyPhy BUSTED, aBSREL, FEL, MEME | `bash scripts/06_hyphy.sh` | `results/hyphy/*.json`, `results/hyphy_summary.*.tsv` |
| 8 AlphaFold Server job files | `python3 scripts/08_make_af3_jobs.py --dimer` | `results/af3_jobs/*.json` → upload at alphafoldserver.com |
| — | unzip each downloaded result into `results/af3/` | |
| 9 Structure comparison per gene | `python3 scripts/09_structure_compare.py --locus abts-1` | `results/structure/` (pLDDT, CA deviation, lDDT, TM-scores) |
| 10 pLDDT + PAE figures | `python3 scripts/10_plot_confidence.py` | `results/figures/af3/` |
| 11 Integrate + divergent regions | `python3 scripts/11_integrate.py --locus abts-1` | `results/integrated/`, `results/figures/<locus>_tracks.png` |
| 12 ChimeraX figures | `python3 scripts/12_chimerax_files.py --locus abts-1` then `open results/chimerax/abts-1.cxc` in ChimeraX | |

Steps 0–6 run as one SLURM job:
```bash
mkdir -p logs
bash scripts/00_download.sh          # on the login node if compute nodes have no internet
bsc426-submit run_pipeline.slurm
```
The resource requests in the header are estimates; after the first run, replace them with measured values from
`sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,TotalCPU,AllocCPUS`.

## Checks between steps
* After 3: open `results/ortholog_table.tsv`. Anything not `1:1` is excluded. Look at the family tree
  (`results/trees/family_SLC4.treefile`) and, if a copy is clearly the ortholog, add it to `config/manual_orthologs.tsv`.
* After 4: read every `*.qc.txt`. PAL2NAL must PASS. Pairs flagged for **synonymous saturation** (dS > 1.5) mean
  dN/dS on those branches is unreliable — report this.
* Before 9: fill `config/domains.tsv` (copy `domains_template.tsv`) with domain boundaries for each C. elegans protein
  (InterPro/UniProt, or TM helices read off the model). Superposition is done per domain so a hinge motion
  between the cytoplasmic domain and the transmembrane domain does not show up as divergence.

## Testing
`cd test && python3 make_mock.py && bash run_mock.sh` runs steps 1, 3, 4-QC, 7–12 on simulated data
(external tools are not needed for the test). It should recover the planted fast-evolving loop (columns ~120–140),
a 6-residue insertion and low-confidence termini.

## Known limits
* File-header parsing assumes WormBase/ParaSite CDS headers contain `gene=WBGene...`; step 1 stops with a clear
  message if not.
* HyPhy JSON parsing follows HyPhy 2.5 layouts; if a column comes out empty, check header names in the JSON.
* AlphaFold Server: 5,000 tokens per job and a daily job quota; run jobs over several days if needed.
