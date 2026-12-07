#!/usr/bin/env python3
"""Step 7: collect HyPhy JSON results into tables.
  <out>.genes.tsv     one row per gene: BUSTED p, omega classes, aBSREL branches, FEL/MEME site counts
  <out>.branches.tsv  aBSREL per-branch baseline omega and corrected p
  <out>.sites.tsv     one row per codon site (= protein alignment column): FEL alpha, beta, omega, p, class; MEME p
Site numbering is 1-based alignment columns, identical to results/aln/<locus>.columns.tsv.
"""
import argparse, glob, json, os, math

def mle_table(j):
    """HyPhy FEL/MEME 'MLE' block -> list of dicts keyed by header name."""
    mle = j.get("MLE", {})
    heads = [h[0] if isinstance(h, list) else h for h in mle.get("headers", [])]
    content = mle.get("content", {})
    rows = content.get("0", content) if isinstance(content, dict) else content
    return [dict(zip(heads, r)) for r in rows]

def pick(d, *names, default=float("nan")):
    low = {k.lower(): v for k, v in d.items()}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    return default

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="results/hyphy"); ap.add_argument("--out", default="results/hyphy_summary")
    ap.add_argument("--alpha", type=float, default=0.1)
    a = ap.parse_args()
    loci = sorted({os.path.basename(f).split(".")[0] for f in glob.glob(f"{a.dir}/*.json")})
    G = open(f"{a.out}.genes.tsv", "w"); B = open(f"{a.out}.branches.tsv", "w"); S = open(f"{a.out}.sites.tsv", "w")
    G.write("locus\tBUSTED_p\tBUSTED_omega_classes\taBSREL_branches_selected\tFEL_sites\tFEL_purifying\t"
            "FEL_diversifying\tMEME_sites_p<=alpha\tmedian_FEL_omega\n")
    B.write("locus\tbranch\tbaseline_omega\tuncorrected_p\tcorrected_p\n")
    S.write("locus\tcolumn\tFEL_alpha\tFEL_beta\tFEL_omega\tFEL_p\tFEL_class\tMEME_p\tMEME_branches\n")
    load = lambda p: json.load(open(p)) if os.path.exists(p) else None
    for L in loci:
        bu, ab, fe, me = (load(f"{a.dir}/{L}.{m}.json") for m in ("BUSTED", "aBSREL", "FEL", "MEME"))
        bp = bu.get("test results", {}).get("p-value", float("nan")) if bu else float("nan")
        omegas = ""
        if bu:
            rd = bu.get("fits", {}).get("Unconstrained model", {}).get("Rate Distributions", {}).get("Test", {})
            omegas = ";".join(f"w={v.get('omega', float('nan')):.3g}(p={v.get('proportion', float('nan')):.3g})"
                              for _, v in sorted(rd.items()))
        nsel = "NA"
        if ab:
            nsel = ab.get("test results", {}).get("positive test results", "NA")
            for br, d in ab.get("branch attributes", {}).get("0", {}).items():
                B.write(f"{L}\t{br}\t{d.get('Baseline MG94xREV omega ratio', float('nan'))}\t"
                        f"{d.get('Uncorrected P-value', float('nan'))}\t{d.get('Corrected P-value', float('nan'))}\n")
        fel = mle_table(fe) if fe else []
        mem = mle_table(me) if me else []
        npur = ndiv = nmeme = 0; oms = []
        for i in range(max(len(fel), len(mem))):
            f = fel[i] if i < len(fel) else {}
            m = mem[i] if i < len(mem) else {}
            al, be, p = pick(f, "alpha"), pick(f, "beta"), pick(f, "p-value")
            om = be / al if (isinstance(al, (int, float)) and al > 0) else float("nan")
            cls = "neutral/undetermined"
            if p == p and p <= a.alpha:
                cls = "purifying" if be < al else "diversifying"
                npur += cls == "purifying"; ndiv += cls == "diversifying"
            if om == om and not math.isinf(om):
                oms.append(om)
            mp = pick(m, "p-value")
            nmeme += (mp == mp and mp <= a.alpha)
            S.write(f"{L}\t{i+1}\t{al}\t{be}\t{om}\t{p}\t{cls}\t{mp}\t{pick(m, '# branches under selection', default='')}\n")
        oms.sort(); med = oms[len(oms) // 2] if oms else float("nan")
        G.write(f"{L}\t{bp}\t{omegas}\t{nsel}\t{len(fel)}\t{npur}\t{ndiv}\t{nmeme}\t{med}\n")
    for fh in (G, B, S):
        fh.close()
    print(f"Summarised {len(loci)} genes -> {a.out}.*.tsv")

if __name__ == "__main__":
    main()
