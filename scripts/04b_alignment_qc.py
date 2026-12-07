#!/usr/bin/env python3
"""Alignment QC for one gene.
 1. Codon alignment translates exactly to the protein alignment (PAL2NAL sanity check).
 2. Per-column table: gap fraction, conservation, flag columns to exclude (gap fraction > --max-gap).
 3. Pairwise Nei-Gojobori dN, dS, dN/dS (JC-corrected). dS > 1.5 or NaN = synonymous saturation warning:
    dN/dS estimates on those branches are unreliable (see report).
Writes <out>.columns.tsv, <out>.pairwise.tsv, <out>.qc.txt
"""
import argparse, os, sys, itertools
from collections import Counter
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_fasta, translate, ng86

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prot", required=True); ap.add_argument("--codon", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--max-gap", type=float, default=0.5)
    ap.add_argument("--ref-prefix", default="Cele_")
    a = ap.parse_args()
    P = dict((h.split()[0], s) for h, s in read_fasta(a.prot))
    C = dict((h.split()[0], s) for h, s in read_fasta(a.codon))
    msgs, ok = [], True
    if set(P) != set(C):
        sys.exit(f"ID mismatch between alignments: {set(P) ^ set(C)}")
    L = len(next(iter(P.values())))
    for k in P:
        if len(C[k]) != 3 * L:
            ok = False; msgs.append(f"{k}: codon length {len(C[k])} != 3 x protein length {L}")
            continue
        tr = "".join("-" if C[k][3*i:3*i+3] == "---" else translate(C[k][3*i:3*i+3]) for i in range(L))
        mism = [i + 1 for i in range(L) if tr[i] != P[k][i] and P[k][i] != "X"]
        if mism:
            ok = False; msgs.append(f"{k}: {len(mism)} columns where codons do not translate to the protein (first: {mism[:5]})")
    msgs.insert(0, "PAL2NAL check: " + ("PASS (codon alignment matches protein alignment)" if ok else "FAIL"))

    ids = list(P)
    ref = next((k for k in ids if k.startswith(a.ref_prefix)), ids[0])
    refpos = 0
    with open(f"{a.out}.columns.tsv", "w") as out:
        out.write("column\tref_residue_num\tref_aa\tgap_frac\tn_aa_states\tidentical\tmasked\n")
        for i in range(L):
            col = [P[k][i] for k in ids]
            aas = [c for c in col if c != "-"]
            gf = 1 - len(aas) / len(col)
            if P[ref][i] != "-":
                refpos += 1; rp = str(refpos)
            else:
                rp = "NA"
            out.write(f"{i+1}\t{rp}\t{P[ref][i]}\t{gf:.3f}\t{len(set(aas))}\t{int(len(set(aas))==1 and gf==0)}\t"
                      f"{int(gf > a.max_gap)}\n")
    sat = []
    with open(f"{a.out}.pairwise.tsv", "w") as out:
        out.write("seq1\tseq2\tcodons_compared\tpN\tpS\tdN\tdS\tdN_dS\tsaturation_warning\n")
        for x, y in itertools.combinations(ids, 2):
            r = ng86(C[x], C[y])
            w = r["dN"] / r["dS"] if r["dS"] and r["dS"] == r["dS"] and r["dS"] > 0 else float("nan")
            flag = int(not (r["dS"] == r["dS"]) or r["dS"] > 1.5)
            if flag:
                sat.append(f"{x}-{y}")
            out.write(f"{x}\t{y}\t{r['codons']}\t{r['pN']:.4f}\t{r['pS']:.4f}\t{r['dN']:.4f}\t{r['dS']:.4f}\t{w:.4f}\t{flag}\n")
    masked = sum(1 for l in open(f"{a.out}.columns.tsv") if l.endswith("\t1\n"))
    msgs.append(f"{len(ids)} sequences, {L} alignment columns, {masked} columns with gap fraction > {a.max_gap} (masked)")
    msgs.append("Synonymous saturation (dS > 1.5 or not estimable): " + (", ".join(sat) if sat else "none"))
    open(f"{a.out}.qc.txt", "w").write("\n".join(msgs) + "\n")
    print("\n".join(msgs))

if __name__ == "__main__":
    main()
