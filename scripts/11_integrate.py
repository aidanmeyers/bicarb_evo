#!/usr/bin/env python3
"""Step 11: put sequence, selection and structure on one coordinate system and ask where they diverge.

Joins, per alignment column of one gene:
  results/aln/<locus>.columns.tsv        gap fraction, amino-acid states, mask
  results/hyphy_summary.sites.tsv        FEL omega / class, MEME p
  results/structure/<locus>.columns.tsv  pLDDT, CA deviation, lDDT, domain
Outputs
  results/integrated/<locus>.sites.tsv     merged table (the basis for every figure/claim)
  results/integrated/<locus>.domains.tsv   per-domain summary + Kruskal-Wallis tests on FEL omega and lDDT
  results/integrated/<locus>.regions.tsv   divergent regions (sliding window), each classified as
        structural   - models confident (pLDDT >= conf) and locally different (low lDDT / high CA deviation)
        uncertain    - differences only where at least one model is low confidence (often loops / termini)
        indel        - insertions/deletions between species (gap columns)
        sequence     - amino-acid changes without structural change (structure conserved)
  results/integrated/<locus>.correlations.txt  Spearman rho: FEL omega vs pLDDT, lDDT, CA deviation
  results/figures/<locus>_tracks.png       stacked tracks along the C. elegans protein
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

def runs(mask):
    """Contiguous True runs -> list of (start, end) indices inclusive."""
    out, start = [], None
    for i, m in enumerate(list(mask) + [False]):
        if m and start is None:
            start = i
        elif not m and start is not None:
            out.append((start, i - 1)); start = None
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", required=True); ap.add_argument("--conf", type=float, default=70)
    ap.add_argument("--window", type=int, default=9); ap.add_argument("--quantile", type=float, default=0.9)
    ap.add_argument("--alpha", type=float, default=0.1); ap.add_argument("--res", default="results")
    a = ap.parse_args(); L, R = a.locus, a.res
    os.makedirs(f"{R}/integrated", exist_ok=True); os.makedirs(f"{R}/figures", exist_ok=True)
    col = pd.read_csv(f"{R}/aln/{L}.columns.tsv", sep="\t")
    df = col
    hp = f"{R}/hyphy_summary.sites.tsv"
    if os.path.exists(hp):
        h = pd.read_csv(hp, sep="\t"); h = h[h.locus == L].drop(columns="locus")
        df = df.merge(h, on="column", how="left")
    sp = f"{R}/structure/{L}.columns.tsv"
    if os.path.exists(sp):
        s = pd.read_csv(sp, sep="\t").drop(columns=["ref_residue_num"])
        df = df.merge(s, on="column", how="left")
    df.to_csv(f"{R}/integrated/{L}.sites.tsv", sep="\t", index=False)
    use = df[df.masked == 0].copy()
    lines = []

    # ---- per-domain summary
    if "domain" in use and "FEL_omega" in use:
        g = use.groupby("domain")
        dom = pd.DataFrame({
            "columns": g.size(),
            "median_FEL_omega": g.FEL_omega.median(),
            "frac_purifying": g.FEL_class.apply(lambda x: (x == "purifying").mean()),
            "MEME_sites": g.MEME_p.apply(lambda x: (x <= a.alpha).sum()),
            "frac_variable_aa": g.n_aa_states.apply(lambda x: (x > 1).mean()),
            "median_plddt": g.min_plddt.median() if "min_plddt" in use else np.nan,
            "median_lddt": g.lddt.median() if "lddt" in use else np.nan,
            "median_ca_dev": g.ca_dev.median() if "ca_dev" in use else np.nan})
        dom.to_csv(f"{R}/integrated/{L}.domains.tsv", sep="\t")
        for var in ("FEL_omega", "lddt"):
            if var in use:
                groups = [x[var].dropna().values for _, x in g if x[var].notna().sum() >= 5]
                if len(groups) >= 2:
                    H, p = stats.kruskal(*groups)
                    lines.append(f"Kruskal-Wallis {var} across domains: H={H:.2f}, p={p:.3g} ({len(groups)} domains)")
    # ---- correlations
    if "FEL_omega" in use:
        for var in ("min_plddt", "lddt", "ca_dev"):
            if var in use:
                sub = use[["FEL_omega", var]].replace([np.inf, -np.inf], np.nan).dropna()
                if var != "min_plddt" and "low_conf" in use:
                    sub = sub[use.loc[sub.index, "low_conf"] == 0]
                if len(sub) > 10:
                    rho, p = stats.spearmanr(sub.FEL_omega, sub[var])
                    lines.append(f"Spearman FEL_omega vs {var}: rho={rho:.3f}, p={p:.3g}, n={len(sub)}")
    open(f"{R}/integrated/{L}.correlations.txt", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

    # ---- divergent regions (computed on all columns, in alignment order)
    w = a.window
    roll = lambda x: pd.Series(x).rolling(w, center=True, min_periods=max(1, w // 2)).mean().values
    var_aa = roll((df.n_aa_states > 1).astype(float))
    gaps = roll((df.gap_frac > 0).astype(float))
    regions = []
    if "lddt" in df:
        div = roll(1 - df.lddt.fillna(1))
        conf = df.low_conf.fillna(1).values == 0
        thr = np.nanquantile(div[conf], a.quantile) if conf.any() else np.inf
        hi = div >= thr
        for s, e in runs(hi):
            seg = df.iloc[s:e + 1]
            kind = "structural" if (seg.low_conf == 0).mean() >= 0.5 else "uncertain"
            regions.append((s, e, kind))
    seq_thr = np.nanquantile(var_aa, a.quantile)
    for s, e in runs(gaps >= 0.5):
        regions.append((s, e, "indel"))
    for s, e in runs(var_aa >= max(seq_thr, 0.3)):
        if e - s + 1 < 3:
            continue
        if not any(s <= e2 and e >= s2 for s2, e2, k in regions if k in ("structural", "uncertain")):
            regions.append((s, e, "sequence"))
    rows = []
    for s, e, kind in sorted(regions):
        seg = df.iloc[s:e + 1]
        rr = seg.ref_residue_num.dropna()
        rr = pd.to_numeric(rr, errors="coerce").dropna()
        if not len(rr):   # insertion relative to C. elegans: report the flanking C. elegans residue
            prev = pd.to_numeric(df.ref_residue_num.iloc[:s], errors="coerce").dropna()
            rr = pd.Series([prev.iat[-1] if len(prev) else 0])
        rows.append(dict(kind=kind, col_start=s + 1, col_end=e + 1,
                         ref_start=int(rr.min()) if len(rr) else None, ref_end=int(rr.max()) if len(rr) else None,
                         domain=seg.domain.mode().iat[0] if "domain" in seg and seg.domain.notna().any() else "insertion",
                         mean_min_plddt=seg.min_plddt.mean() if "min_plddt" in seg else np.nan,
                         mean_lddt=seg.lddt.mean() if "lddt" in seg else np.nan,
                         median_FEL_omega=seg.FEL_omega.median() if "FEL_omega" in seg else np.nan,
                         MEME_sites=int((seg.MEME_p <= a.alpha).sum()) if "MEME_p" in seg else 0,
                         frac_variable_aa=(seg.n_aa_states > 1).mean(), frac_gap_cols=(seg.gap_frac > 0).mean()))
    pd.DataFrame(rows).to_csv(f"{R}/integrated/{L}.regions.tsv", sep="\t", index=False)
    print(f"{L}: {len(rows)} divergent regions -> {R}/integrated/{L}.regions.tsv")

    # ---- track figure (x = alignment column)
    tracks = [("min_plddt", "min pLDDT", (0, 100)), ("lddt", "lDDT vs C. elegans", (0, 1)),
              ("FEL_omega", "FEL dN/dS", None), ("n_aa_states", "aa states", None), ("gap_frac", "gap fraction", (0, 1))]
    tracks = [t for t in tracks if t[0] in df]
    fig, axes = plt.subplots(len(tracks), 1, figsize=(12, 1.6 * len(tracks)), sharex=True)
    axes = np.atleast_1d(axes); x = df.column.values
    for ax, (c, lab, lim) in zip(axes, tracks):
        y = df[c].replace([np.inf, -np.inf], np.nan).values.astype(float)
        if c == "FEL_omega":
            ax.plot(x, np.clip(y, 0, 3), lw=0.6, color="#444")
            if "FEL_class" in df:
                pur = df.FEL_class == "purifying"
                ax.scatter(x[pur], np.clip(y[pur], 0, 3), s=3, color="#1f77b4", label="FEL purifying")
            if "MEME_p" in df:
                mm = df.MEME_p <= a.alpha
                ax.scatter(x[mm], np.full(mm.sum(), 2.9), marker="v", s=18, color="#d62728", label="MEME p<=0.1")
            ax.legend(fontsize=6, loc="upper right", frameon=False)
        else:
            ax.plot(x, y, lw=0.7, color="#333")
        ax.set_ylabel(lab, fontsize=8)
        if lim:
            ax.set_ylim(*lim)
        for r in rows:
            ax.axvspan(r["col_start"], r["col_end"], color={"structural": "#d62728", "uncertain": "#ffbf00",
                       "indel": "#9467bd", "sequence": "#2ca02c"}[r["kind"]], alpha=0.15, lw=0)
    if "domain" in df and df.domain.notna().any():
        for d, sub in df.groupby("domain"):
            axes[0].text(sub.column.median(), 102, d, ha="center", fontsize=7)
    axes[-1].set_xlabel("Alignment column (= HyPhy codon site)")
    fig.suptitle(f"{L}: shading = divergent regions (red structural, amber low-confidence, purple indel, green sequence-only)",
                 fontsize=9)
    fig.tight_layout(); fig.savefig(f"{R}/figures/{L}_tracks.png", dpi=200); plt.close(fig)

if __name__ == "__main__":
    main()
