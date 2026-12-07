#!/usr/bin/env python3
"""Step 12: ChimeraX figure helpers for one gene's C. elegans model.
Writes results/chimerax/<locus>.felomega.defattr, <locus>.lddt.defattr and <locus>.cxc. In ChimeraX:  open results/chimerax/<locus>.cxc
The .cxc opens the model, saves a pLDDT-coloured image, then colours by FEL dN/dS and by cross-species lDDT, and marks MEME sites.
"""
import argparse, os, glob, re
import pandas as pd

def defattr(path, name, series):
    with open(path, "w") as fh:
        fh.write(f"attribute: {name}\nmatch mode: 1-to-1\nrecipient: residues\n")
        for r, v in series.items():
            fh.write(f"\t:{int(r)}\t{v:.4f}\n")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", required=True); ap.add_argument("--res", default="results"); ap.add_argument("--alpha", type=float, default=0.1)
    a = ap.parse_args(); L = a.locus
    os.makedirs(f"{a.res}/chimerax", exist_ok=True)
    df = pd.read_csv(f"{a.res}/integrated/{L}.sites.tsv", sep="\t")
    df = df[pd.to_numeric(df.ref_residue_num, errors="coerce").notna()].copy()
    df["r"] = df.ref_residue_num.astype(float).astype(int); df = df.set_index("r")
    cif = sorted(p for p in glob.glob(f"{a.res}/af3/**/*model_0.cif", recursive=True)
                 if re.sub(r"[^a-z0-9]+", "_", f"{L}__cele_".lower()) in re.sub(r"[^a-z0-9]+", "_", os.path.basename(p).lower())
                 and "dimer" not in p.lower())
    model = os.path.abspath(cif[0]) if cif else "PATH/TO/C_elegans_model_0.cif"
    cmds = [f"open {model}", "color bfactor palette alphafold", "lighting soft", "view",
            f"save {os.path.abspath(a.res)}/figures/{L}_plddt.png supersample 3"]
    if "FEL_omega" in df:
        defattr(f"{a.res}/chimerax/{L}.felomega.defattr", "felomega", df.FEL_omega.clip(upper=3).dropna())
        cmds += [f"open {os.path.abspath(a.res)}/chimerax/{L}.felomega.defattr",
                 "color byattribute felomega palette 0,#2166ac:0.5,white:1,#b2182b:3,#67001f novalue #bbbbbb",
                 f"save {os.path.abspath(a.res)}/figures/{L}_felomega.png supersample 3"]
    if "MEME_p" in df:
        meme = [str(r) for r, p in df.MEME_p.items() if p <= a.alpha]
        if meme:
            cmds += [f"show :{','.join(meme)} atoms", f"style :{','.join(meme)} sphere", f"color :{','.join(meme)} gold"]
    if "lddt" in df:
        defattr(f"{a.res}/chimerax/{L}.lddt.defattr", "xlddt", df.lddt.dropna())
        cmds += [f"open {os.path.abspath(a.res)}/chimerax/{L}.lddt.defattr",
                 "color byattribute xlddt palette 0.4,#d62728:0.7,#ffbf00:1,#e8e8e8 novalue #bbbbbb",
                 f"save {os.path.abspath(a.res)}/figures/{L}_lddt.png supersample 3"]
    open(f"{a.res}/chimerax/{L}.cxc", "w").write("\n".join(cmds) + "\n")
    print(f"ChimeraX script -> {a.res}/chimerax/{L}.cxc")

if __name__ == "__main__":
    main()
