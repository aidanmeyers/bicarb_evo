#!/usr/bin/env python3
"""Step 10: pLDDT profile + PAE heatmap for every AlphaFold Server result folder under results/af3/.
Reads fold_*_full_data_0.json (pae matrix) and fold_*_model_0.cif (pLDDT). Writes PNGs to results/figures/af3/.
"""
import argparse, glob, json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_cif_ca

BANDS = [(90, 100, "#0053d6", "very high"), (70, 90, "#65cbf3", "confident"),
         (50, 70, "#ffdb13", "low"), (0, 50, "#ff7d45", "very low")]   # AlphaFold colour scheme

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--af3", default="results/af3"); ap.add_argument("--out", default="results/figures/af3")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    for cif in sorted(glob.glob(f"{a.af3}/**/*model_0.cif", recursive=True)):
        name = os.path.basename(cif).replace("_model_0.cif", "").replace("fold_", "")
        ca = read_cif_ca(cif)
        pl = np.array([r["plddt"] for r in ca])
        fj = cif.replace("model_0.cif", "full_data_0.json")
        pae = np.array(json.load(open(fj))["pae"]) if os.path.exists(fj) else None
        fig, axes = plt.subplots(1, 2 if pae is not None else 1, figsize=(12 if pae is not None else 7, 4.2))
        ax = axes[0] if pae is not None else axes
        for lo, hi, col, lab in BANDS:
            ax.axhspan(lo, hi, color=col, alpha=0.15, lw=0)
        ax.plot(np.arange(1, len(pl) + 1), pl, color="#222", lw=0.9)
        ax.set(xlabel="Residue", ylabel="pLDDT", ylim=(0, 100), xlim=(1, len(pl)), title=f"{name}: pLDDT")
        ax.text(0.01, 0.03, f"mean {pl.mean():.1f}; {100 * (pl >= 70).mean():.0f}% >= 70", transform=ax.transAxes, fontsize=8)
        if pae is not None:
            im = axes[1].imshow(pae, cmap="Greens_r", vmin=0, vmax=30, origin="upper")
            axes[1].set(title="Predicted aligned error", xlabel="Scored residue", ylabel="Aligned residue")
            fig.colorbar(im, ax=axes[1], label="Expected position error (A)")
        fig.tight_layout(); fig.savefig(f"{a.out}/{name}.png", dpi=200); plt.close(fig)
        print(f"{name}: mean pLDDT {pl.mean():.1f}")

if __name__ == "__main__":
    main()
