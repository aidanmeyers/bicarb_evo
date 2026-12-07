#!/usr/bin/env python3
"""Step 9: compare AlphaFold 3 models of one gene's orthologs, position by position in the alignment.

For each alignment column (same numbering as HyPhy sites) this reports:
  plddt_<species>   per-residue model confidence (from the CA B-factor column of the CIF)
  min_plddt         lowest confidence among species at that column
  ca_dev            mean CA distance to the C. elegans model after superposition (A). Superposition is done
                    per domain when config/domains.tsv has entries for the locus (so a hinge motion between the
                    cytoplasmic domain and the TMD does not look like divergence), otherwise globally, fitting
                    only columns with pLDDT >= --conf in both models.
  lddt              superposition-free local agreement with the C. elegans model (lDDT-style: fraction of CA-CA
                    distances within 15 A that are preserved to 0.5/1/2/4 A, averaged). 1 = identical local
                    environment, lower = locally different.
Columns where any compared model has pLDDT < --conf are marked low_conf: differences there may reflect
prediction uncertainty rather than real structural divergence, and should be interpreted as such.
Also runs US-align (if on PATH) for whole-chain TM-scores between all models.
"""
import argparse, glob, os, re, subprocess, sys, itertools
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_fasta, read_cif_ca, iterative_superpose, THREE2ONE

def find_model(af3_dir, locus, sid):
    norm = lambda x: re.sub(r"[^a-z0-9]+", "_", x.lower())   # AlphaFold Server lower-cases/normalises job names
    pat = norm(f"{locus}__{sid}")
    hits = [p for p in glob.glob(f"{af3_dir}/**/*model_0.cif", recursive=True)
            if pat in norm(os.path.basename(p)) and "dimer" not in p.lower()]
    return sorted(hits, key=len)[0] if hits else None

def lddt_per_res(Xr, Xo, both, cutoff=15.0):
    """Per-residue lDDT of model o against reference r on CA atoms (indices where both present)."""
    idx = np.where(both)[0]
    R, O = Xr[idx], Xo[idx]
    dr = np.linalg.norm(R[:, None] - R[None], axis=2); do = np.linalg.norm(O[:, None] - O[None], axis=2)
    out = np.full(len(Xr), np.nan)
    for k, i in enumerate(idx):
        nb = (dr[k] < cutoff); nb[k] = False
        if nb.sum() == 0:
            continue
        diff = np.abs(dr[k, nb] - do[k, nb])
        out[i] = np.mean([(diff < t).mean() for t in (0.5, 1, 2, 4)])
    return out

def usalign(models, out):
    exe = next((e for e in ("USalign", "usalign") if subprocess.run(["which", e], capture_output=True).returncode == 0), None)
    if not exe:
        print("US-align not on PATH: skipping TM-scores"); return
    with open(out, "w") as fh:
        fh.write("model1\tmodel2\tTM_norm_by_1\tTM_norm_by_2\tRMSD\taligned_length\n")
        for (a, pa), (b, pb) in itertools.combinations(models.items(), 2):
            r = subprocess.run([exe, pa, pb], capture_output=True, text=True).stdout
            tm = re.findall(r"TM-score=\s*([\d.]+)", r)
            m = re.search(r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+)", r)
            fh.write(f"{a}\t{b}\t{tm[0] if tm else 'NA'}\t{tm[1] if len(tm) > 1 else 'NA'}\t"
                     f"{m.group(2) if m else 'NA'}\t{m.group(1) if m else 'NA'}\n")
    print(f"TM-scores -> {out}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", required=True); ap.add_argument("--aln", default=None)
    ap.add_argument("--af3", default="results/af3"); ap.add_argument("--domains", default="config/domains.tsv")
    ap.add_argument("--conf", type=float, default=70); ap.add_argument("--out", default="results/structure")
    ap.add_argument("--ref-prefix", default="Cele_")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    aln = [(h.split()[0], s) for h, s in read_fasta(a.aln or f"results/aln/{a.locus}.prot.aln")]
    L = len(aln[0][1])
    ref = next(s for s, _ in aln if s.startswith(a.ref_prefix))
    X, PL, models = {}, {}, {}
    for sid, seq in aln:
        p = find_model(a.af3, a.locus, sid)
        if not p:
            print(f"no model for {sid} (looked for '{a.locus}__{sid}' under {a.af3})"); continue
        ca = read_cif_ca(p)
        ungapped = seq.replace("-", "")
        mseq = "".join(THREE2ONE.get(r["resname"], "X") for r in ca)
        if mseq != ungapped:
            print(f"WARNING {sid}: model sequence differs from aligned sequence ({len(mseq)} vs {len(ungapped)} aa); skipped")
            continue
        coords = np.full((L, 3), np.nan); pl = np.full(L, np.nan); k = 0
        for i, c in enumerate(seq):
            if c != "-":
                coords[i] = (ca[k]["x"], ca[k]["y"], ca[k]["z"]); pl[i] = ca[k]["plddt"]; k += 1
        X[sid], PL[sid], models[sid] = coords, pl, p
    if ref not in X:
        sys.exit("reference (C. elegans) model missing")
    # domains -> column groups
    refcol = {}; k = 0
    for i, c in enumerate(dict(aln)[ref]):
        if c != "-":
            k += 1; refcol[k] = i
    groups = defaultdict(list)
    if os.path.exists(a.domains):
        for l in open(a.domains):
            f = l.split()          # tabs or spaces
            if l.startswith("#") or len(f) < 4 or f[0] != a.locus:
                continue
            for r in range(int(f[2]), int(f[3]) + 1):
                if r in refcol:
                    groups[f[1]].append(refcol[r])
    if not groups:
        groups["global"] = list(range(L))
    dev = {}; ld = {}; summ = []
    for sid in X:
        if sid == ref:
            continue
        d = np.full(L, np.nan)
        both = ~np.isnan(X[ref][:, 0]) & ~np.isnan(X[sid][:, 0])
        for g, cols in groups.items():
            cols = np.array(cols)
            fit = cols[both[cols] & (PL[ref][cols] >= a.conf) & (PL[sid][cols] >= a.conf)]
            if len(fit) < 10:
                summ.append(f"{sid}\t{g}\t{len(fit)}\tNA\tNA"); continue
            R, t, used = iterative_superpose(X[sid][fit], X[ref][fit])
            moved = X[sid][cols] @ R.T + t
            d[cols] = np.linalg.norm(moved - X[ref][cols], axis=1)
            rmsd = np.sqrt(np.mean(d[fit][used] ** 2))
            summ.append(f"{sid}\t{g}\t{len(fit)}\t{used.sum()}\t{rmsd:.2f}")
        dev[sid] = d
        ld[sid] = lddt_per_res(X[ref], X[sid], both)
    others = [s for s in X if s != ref]
    with open(f"{a.out}/{a.locus}.superposition.tsv", "w") as fh:
        fh.write("model\tdomain\tconfident_columns\tcolumns_in_final_fit\tcore_RMSD_A\n" + "\n".join(summ) + "\n")
    with open(f"{a.out}/{a.locus}.columns.tsv", "w") as fh:
        fh.write("column\tref_residue_num\tdomain\t" + "\t".join(f"plddt_{s}" for s in X) +
                 "\tmin_plddt\tca_dev\tlddt\tn_models\tlow_conf\n")
        col2dom = {c: g for g, cols in groups.items() for c in cols}
        inv = {v: k for k, v in refcol.items()}
        for i in range(L):
            pls = [PL[s][i] for s in X]
            mp = np.nanmin(pls) if not all(np.isnan(pls)) else np.nan
            dv = np.nanmean([dev[s][i] for s in others]) if others and not all(np.isnan([dev[s][i] for s in others])) else np.nan
            lv = np.nanmean([ld[s][i] for s in others]) if others and not all(np.isnan([ld[s][i] for s in others])) else np.nan
            n = int(sum(~np.isnan(PL[s][i]) for s in X))
            fh.write(f"{i+1}\t{inv.get(i, 'NA')}\t{col2dom.get(i, 'NA')}\t" + "\t".join(f"{x:.1f}" for x in pls) +
                     f"\t{mp:.1f}\t{dv:.2f}\t{lv:.3f}\t{n}\t{int(not (mp >= a.conf))}\n")
    print(f"{a.locus}: {len(X)} models compared -> {a.out}/{a.locus}.columns.tsv")
    usalign(models, f"{a.out}/{a.locus}.tmscores.tsv")

if __name__ == "__main__":
    main()
