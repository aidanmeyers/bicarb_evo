#!/usr/bin/env python3
"""Simulated data for testing the Python steps (no external tools). Run from the test/ folder:
python3 make_mock.py && bash run_mock.sh
Builds: 4 species x 3 genes CDS (with extra isoforms + a broken transcript), a C. elegans GFF3, fake OrthoFinder
outputs, a 'true' protein alignment, fake HyPhy JSON and fake AF3 CIF/JSON. Expected outcomes are printed."""
import gzip, json, os, random, sys
import numpy as np
sys.path.insert(0, "../scripts")
from bicarb_lib import translate, CODON_TABLE
random.seed(1); np.random.seed(1)
SP = ["Cele", "Cbri", "Crem", "Cnig"]
codons = {}
for c, a in CODON_TABLE.items():
    codons.setdefault(a, []).append(c)
AA = "ACDEFGHIKLMNPQRSTVWY"
def rcodon(a): return random.choice(codons[a])
os.makedirs("mock/data/raw", exist_ok=True)
L = 300
genes = {"abts-1": "WBGene00009920", "abts-3": "WBGene00019018", "sulp-1": "WBGene00999999"}
aln = {}  # locus -> {sp: (prot_aln, cds_aln)}
raw = {s: [] for s in SP}
for gi, (locus, wb) in enumerate(genes.items()):
    anc = "M" + "".join(random.choice(AA) for _ in range(L - 1))
    anc_cds = "".join(rcodon(a) for a in anc)
    aln[locus] = {}
    for s in SP:
        prot, cds = list(anc), [anc_cds[3*i:3*i+3] for i in range(L)]
        for i in range(1, L):
            r = random.random()
            var = 0.25 if 120 <= i < 140 else 0.03        # residues 120-139 = fast-evolving loop
            if r < var:
                prot[i] = random.choice(AA); cds[i] = rcodon(prot[i])
            elif r < var + 0.3:                            # synonymous change
                cds[i] = rcodon(prot[i])
        ins_p, ins_c = [], []
        if s == "Cbri":                                    # 6-aa insertion after residue 200
            ins = "".join(random.choice(AA) for _ in range(6)); ins_p = list(ins); ins_c = [rcodon(a) for a in ins]
        pa = prot[:200] + (ins_p if s == "Cbri" else ["-"] * 6) + prot[200:]
        ca = cds[:200] + (ins_c if s == "Cbri" else ["---"] * 6) + cds[200:]
        aln[locus][s] = ("".join(pa), "".join(ca))
        ung = "".join(ca).replace("-", "") + "TAA"
        gid = wb if s == "Cele" else f"WBGene{(gi+1)*1000 + SP.index(s):08d}"
        raw[s].append((f"{gid}_tx1 gene={gid}", ung))
        raw[s].append((f"{gid}_tx2 gene={gid}", ung[:-90] + "TAA"))   # shorter isoform
    raw["Cele"].append(("bad.1 gene=WBGene00000001", "ATGTAAATGCCC"))   # internal stop -> dropped
# padding genes
for s in SP:
    for k in range(5):
        p = "M" + "".join(random.choice(AA) for _ in range(80))
        raw[s].append((f"pad{k}_{s} gene=PAD{k}{s}", "".join(rcodon(a) for a in p) + "TAG"))
for s in SP:
    with gzip.open(f"mock/data/raw/{s}.cds.fa.gz", "wt") as fh:
        for h, q in raw[s]:
            fh.write(f">{h}\n{q}\n")
with gzip.open("mock/data/raw/Cele.gff3.gz", "wt") as fh:
    fh.write("##gff-version 3\n")
    for locus, wb in genes.items():
        fh.write(f"I\tWormBase\tgene\t1\t1000\t.\t+\t.\tID=Gene:{wb};Name={wb};locus={locus};sequence_name=X{wb[-3:]}.1;biotype=protein_coding\n")
open("mock/species.tsv", "w").write("".join(f"{s}\tsp\tWormBase\tPRJ\tWS298\turl\n" for s in SP))
open("mock/targets.tsv", "w").write("SLC4\tabts-1\nSLC4\tabts-3\nSLC26\tsulp-1\n")
# fake OrthoFinder: abts-1 and abts-3 in one OG; Crem has two copies of abts-3 -> 1:many
of = "mock/of"; os.makedirs(f"{of}/Orthogroups", exist_ok=True); os.makedirs(f"{of}/Orthologues/Orthologues_Cele", exist_ok=True)
gid = lambda locus, s: genes[locus] if s == "Cele" else f"WBGene{(list(genes).index(locus)+1)*1000 + SP.index(s):08d}"
with open(f"{of}/Orthogroups/Orthogroups.tsv", "w") as fh:
    fh.write("Orthogroup\t" + "\t".join(SP) + "\n")
    fh.write("OG0000001\t" + "\t".join(f"{s}_{gid('abts-1', s)}, {s}_{gid('abts-3', s)}" + (", Crem_PAD0Crem" if s == "Crem" else "") for s in SP) + "\n")
    fh.write("OG0000002\t" + "\t".join(f"{s}_{gid('sulp-1', s)}" for s in SP) + "\n")
for s in SP[1:]:
    with open(f"{of}/Orthologues/Orthologues_Cele/Cele__v__{s}.tsv", "w") as fh:
        fh.write(f"Orthogroup\tCele\t{s}\n")
        fh.write(f"OG0000001\tCele_{genes['abts-1']}\t{s}_{gid('abts-1', s)}\n")
        extra = ", Crem_PAD0Crem" if s == "Crem" else ""
        fh.write(f"OG0000001\tCele_{genes['abts-3']}\t{s}_{gid('abts-3', s)}{extra}\n")
        fh.write(f"OG0000002\tCele_{genes['sulp-1']}\t{s}_{gid('sulp-1', s)}\n")
# 'true' alignments as if MAFFT+PAL2NAL had run (abts-1 only, all 4 species)
os.makedirs("mock/results/aln", exist_ok=True)
with open("mock/results/aln/abts-1.prot.aln", "w") as p, open("mock/results/aln/abts-1.codon.aln", "w") as c:
    for s in SP:
        p.write(f">{s}_{gid('abts-1', s)}\n{aln['abts-1'][s][0]}\n"); c.write(f">{s}_{gid('abts-1', s)}\n{aln['abts-1'][s][1]}\n")
NC = len(aln["abts-1"]["Cele"][0])
# fake HyPhy JSON in 2.5-style layout
os.makedirs("mock/results/hyphy", exist_ok=True)
fel_rows, meme_rows = [], []
for i in range(NC):
    loop = 120 <= i < 140
    al = 1.0; be = 0.9 if loop else 0.08; p = 0.6 if loop else 0.01
    fel_rows.append([al, be, 0.5, 5.0, p, 1.2])
    meme_rows.append([al, 0.05, 0.9, be * 5 if i == 130 else 0.1, 0.1, 4.0, 0.03 if i == 130 else 0.9, 1 if i == 130 else 0])
json.dump({"MLE": {"headers": [["alpha", ""], ["beta", ""], ["alpha=beta", ""], ["LRT", ""], ["p-value", ""], ["Total branch length", ""]],
                   "content": {"0": fel_rows}}}, open("mock/results/hyphy/abts-1.FEL.json", "w"))
json.dump({"MLE": {"headers": [["alpha", ""], ["beta-", ""], ["p-", ""], ["beta+", ""], ["p+", ""], ["LRT", ""], ["p-value", ""], ["# branches under selection", ""]],
                   "content": {"0": meme_rows}}}, open("mock/results/hyphy/abts-1.MEME.json", "w"))
json.dump({"test results": {"p-value": 0.21, "LRT": 1.3},
           "fits": {"Unconstrained model": {"Rate Distributions": {"Test": {"0": {"omega": 0.02, "proportion": 0.8}, "1": {"omega": 0.4, "proportion": 0.19}, "2": {"omega": 3.1, "proportion": 0.01}}}}}},
          open("mock/results/hyphy/abts-1.BUSTED.json", "w"))
json.dump({"test results": {"positive test results": 0},
           "branch attributes": {"0": {f"{s}_{gid('abts-1', s)}": {"Baseline MG94xREV omega ratio": 0.06, "Uncorrected P-value": 0.5, "Corrected P-value": 1.0} for s in SP}}},
          open("mock/results/hyphy/abts-1.aBSREL.json", "w"))
# fake AF3 models: shared backbone, others rigidly rotated + noise; loop 120-139 perturbed; low pLDDT at termini and loop
t = np.arange(L)
base = np.c_[2.3 * np.cos(t * 1.7), 2.3 * np.sin(t * 1.7), 1.5 * t] + np.cumsum(np.random.normal(0, 0.6, (L, 3)), 0)
def rot(th):
    c, s = np.cos(th), np.sin(th); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
inv = {v: k for k, v in __import__("bicarb_lib").THREE2ONE.items()}
for k, s in enumerate(SP):
    pa = aln["abts-1"][s][0]
    seq = pa.replace("-", "")
    coords, pl = [], []
    j = 0
    for i, ch in enumerate(pa):
        if ch == "-":
            continue
        anc_i = i if i < 200 else (i - 6)
        if 200 <= i < 206:   # Cbri insertion
            xyz = base[199] + np.random.normal(0, 3, 3); conf = 40
        else:
            xyz = base[anc_i].copy(); conf = 92
            if 120 <= anc_i < 140:
                conf = 75
                if s != "Cele":
                    xyz = xyz + np.random.normal(0, 3.0, 3)
            if anc_i < 15 or anc_i > L - 15:
                conf = 45; xyz = xyz + (np.random.normal(0, 6, 3) if s != "Cele" else 0)
        xyz = xyz @ rot(0.4 * k).T + np.array([5 * k, -3 * k, 2]) + np.random.normal(0, 0.3, 3)
        coords.append(xyz); pl.append(conf); j += 1
    d = f"mock/results/af3/fold_abts_1__{s.lower()}_{gid('abts-1', s).lower()}"
    os.makedirs(d, exist_ok=True)
    name = f"abts-1__{s}_{gid('abts-1', s)}".lower()
    with open(f"{d}/fold_{name}_model_0.cif", "w") as fh:
        fh.write("data_mock\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
                 "_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.Cartn_x\n"
                 "_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.B_iso_or_equiv\n")
        n = 1
        for r, (aa, xyz, c) in enumerate(zip(seq, coords, pl), 1):
            for at in ("N", "CA", "C"):
                off = {"N": -1.2, "CA": 0, "C": 1.2}[at]
                fh.write(f"ATOM {n} {at[0]} {at} {inv[aa]} A {r} {xyz[0]+off:.3f} {xyz[1]:.3f} {xyz[2]:.3f} {c:.2f}\n"); n += 1
        fh.write("#\n")
    pae = np.clip(np.abs(np.subtract.outer(pl, pl)) / 3 + 2, 0, 30).tolist()
    json.dump({"pae": pae}, open(f"{d}/fold_{name}_full_data_0.json", "w"))
open("mock/domains.tsv", "w").write("abts-1\tNterm\t1\t110\ttest\nabts-1\tTMD\t111\t300\ttest\n")
print("Mock built. Expected: abts-1 4 species 1:1; abts-3 Crem 1:many (excluded); sulp-1 4 species;\n"
      " PAL2NAL check PASS; Cbri 6-aa indel near column 201; loop columns ~121-140 = low lDDT + high omega; MEME site at column 131.")
