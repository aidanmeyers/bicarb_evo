#!/usr/bin/env python3
"""Figure: selection summary for all genes.
A) % codons under significant purifying selection (FEL).  B) BUSTED p-value, standard vs multiple-hit model.
Reads results/hyphy_summary.genes.tsv and results/hyphy/<gene>.BUSTED-MH.json. Writes results/figures/selection_summary.png/.pdf"""
import json, os, math
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

g = pd.read_csv("results/hyphy_summary.genes.tsv", sep="\t")
g = g[~g.locus.str.contains("_")].copy()                     # drop helper rows like abts-2_noCterm
g["pur"] = 100 * g.FEL_purifying / g.FEL_sites
def mh(locus):
    p = f"results/hyphy/{locus}.BUSTED-MH.json"
    return json.load(open(p))["test results"]["p-value"] if os.path.exists(p) else float("nan")
g["mh"] = g.locus.map(mh)
trim = "results/hyphy/abts-2_noCterm.BUSTED-MH.json"
trim_p = json.load(open(trim))["test results"]["p-value"] if os.path.exists(trim) else None
g["fam"] = g.locus.str.split("-").str[0]
g = g.sort_values(["fam", "locus"]).reset_index(drop=True)
robust = {"sulp-5", "sulp-6"}
HL, GREY, LIGHT = "#c0392b", "#8a8a8a", "#cfcfcf"

fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1, 1.25]})
x = range(len(g))
a.bar(x, g.pur, color=[HL if l in robust else GREY for l in g.locus], width=0.7)
a.set_xticks(list(x)); a.set_xticklabels(g.locus, rotation=45, ha="right")
a.set_ylabel("Codons under purifying selection (%)"); a.set_ylim(0, 100)
a.set_title("A  Purifying selection (FEL, p \u2264 0.1)", loc="left", fontsize=11)
a.axvline(3.5, color=LIGHT, lw=1, ls=":"); a.text(1.5, 95, "SLC4 (abts)", ha="center", fontsize=9, color="#555")
a.text(7.5, 95, "SLC26 (sulp)", ha="center", fontsize=9, color="#555")
for s in ("top", "right"): a.spines[s].set_visible(False)
a.text(11.4, -24, "red = robust positive selection", ha="right", fontsize=8, color=HL)

y = list(range(len(g)))[::-1]
lp = lambda p: -math.log10(p) if p == p and p > 0 else float("nan")
for yi, r in zip(y, g.itertuples()):
    c = HL if r.locus in robust else GREY
    s, m = lp(r.BUSTED_p), lp(r.mh)
    if m == m:
        b.annotate("", xy=(m, yi), xytext=(s, yi), arrowprops=dict(arrowstyle="->", color=c, lw=1.4))
        b.plot(m, yi, "o", color=c, ms=7, zorder=3)
    b.plot(s, yi, "o", mfc="white", mec=c, ms=7, mew=1.5, zorder=3)
    if r.locus == "abts-2" and trim_p is not None:
        b.annotate("", xy=(lp(trim_p), yi - 0.28), xytext=(m, yi - 0.28),
                   arrowprops=dict(arrowstyle="->", color=GREY, lw=1, ls="--"))
        b.text(m + 0.15, yi - 0.62, "then C-terminus removed (dashed)", fontsize=7.5, color="#555")
b.axvline(-math.log10(0.05), color="#444", lw=0.8, ls="--")
b.text(-math.log10(0.05) + 0.1, len(g) - 0.4, "p = 0.05", fontsize=8, color="#444")
b.set_yticks(y); b.set_yticklabels(g.locus)
for t in b.get_yticklabels():
    if t.get_text() in robust: t.set_color(HL); t.set_fontweight("bold")
b.set_xlabel("\u2212log10 p (BUSTED)"); b.set_ylim(-1, len(g))
b.set_title("B  Episodic positive selection: standard \u2192 multiple-hit model", loc="left", fontsize=11)
b.plot([], [], "o", mfc="white", mec=GREY, label="standard BUSTED")
b.plot([], [], "o", color=GREY, label="allowing multiple hits")
b.legend(frameon=False, fontsize=8, loc="lower right")
for s in ("top", "right"): b.spines[s].set_visible(False)
fig.tight_layout(); os.makedirs("results/figures", exist_ok=True)
fig.savefig("results/figures/selection_summary.png", dpi=300); fig.savefig("results/figures/selection_summary.pdf")
print("wrote results/figures/selection_summary.png and .pdf")
