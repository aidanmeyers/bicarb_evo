#!/usr/bin/env python3
"""Step 8: AlphaFold Server job files (upload via 'Upload JSON' at https://alphafoldserver.com).

Sequences are taken from results/orthologs/<locus>.faa, so residue numbers in the returned models match the
sequences in the alignment. One job per protein (monomer). SLC4 and SLC26 transporters are homodimers;
use --dimer to also write dimer jobs (count=2) for the C. elegans protein, e.g. to check whether a divergent
region sits at the dimer interface. The server limits each job to 5,000 tokens and has a daily job quota,
so files are split into batches of --batch jobs.
"""
import argparse, glob, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_fasta

def job(name, seq, count=1):
    return {"name": name, "modelSeeds": [], "dialect": "alphafoldserver", "version": 1,
            "sequences": [{"proteinChain": {"sequence": seq, "count": count}}]}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orthologs", default="results/orthologs"); ap.add_argument("--out", default="results/af3_jobs")
    ap.add_argument("--batch", type=int, default=10); ap.add_argument("--dimer", action="store_true")
    ap.add_argument("--loci", nargs="*", help="limit to these loci")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = []
    for f in sorted(glob.glob(f"{a.orthologs}/*.faa")):
        locus = os.path.basename(f)[:-4]
        if a.loci and locus not in a.loci:
            continue
        for h, s in read_fasta(f):
            sid = h.split()[0]
            name = f"{locus}__{sid}"
            if len(s) > 5000:
                print(f"skip {name}: {len(s)} residues > 5,000 tokens"); continue
            jobs.append(job(name, s))
            if a.dimer and sid.startswith("Cele_") and 2 * len(s) <= 5000:
                jobs.append(job(name + "__dimer", s, 2))
    for i in range(0, len(jobs), a.batch):
        p = f"{a.out}/af3_batch{i // a.batch + 1:02d}.json"
        json.dump(jobs[i:i + a.batch], open(p, "w"), indent=1)
    print(f"{len(jobs)} jobs in {(len(jobs) + a.batch - 1) // a.batch} file(s) under {a.out}/")
    print("After download, unzip each result to results/af3/<job_name>/ (folder name = job name, lower-case is fine).")

if __name__ == "__main__":
    main()
