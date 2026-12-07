"""Shared helpers: FASTA I/O, translation (standard code), NG86 dN/dS, mmCIF CA parsing, Kabsch."""
import gzip, re, math, itertools
import numpy as np

# ---------------------------------------------------------------- FASTA
def open_any(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)

def read_fasta(path):
    """Returns list of (header, seq) preserving order."""
    recs, h, buf = [], None, []
    with open_any(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(buf)))
                h, buf = line[1:], []
            else:
                buf.append(line.strip())
    if h is not None:
        recs.append((h, "".join(buf)))
    return recs

def write_fasta(path, recs, width=60):
    with open(path, "w") as out:
        for h, s in recs:
            out.write(f">{h}\n")
            for i in range(0, len(s), width):
                out.write(s[i:i + width] + "\n")

# ---------------------------------------------------------------- genetic code (NCBI table 1; used for Caenorhabditis nuclear genes)
BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: AAS[16 * i + 4 * j + k]
               for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}

def translate(cds):
    cds = cds.upper().replace("U", "T")
    return "".join(CODON_TABLE.get(cds[i:i + 3], "X") for i in range(0, len(cds) - len(cds) % 3, 3))

# ---------------------------------------------------------------- Nei-Gojobori (1986) with Jukes-Cantor correction
def _syn_sites(codon):
    """Synonymous sites of one codon (NG86)."""
    aa = CODON_TABLE.get(codon)
    if aa is None or aa == "*":
        return None
    s = 0.0
    for pos in range(3):
        for b in "TCAG":
            if b == codon[pos]:
                continue
            mut = codon[:pos] + b + codon[pos + 1:]
            maa = CODON_TABLE[mut]
            if maa == "*":
                continue
            if maa == aa:
                s += 1 / 3
    # NG86 counts stop-producing changes as neither; normalise per 3 sites
    return s

def _path_counts(c1, c2):
    """Average (syn, nonsyn) differences over all shortest paths, excluding paths through stops."""
    diffs = [i for i in range(3) if c1[i] != c2[i]]
    if not diffs:
        return 0.0, 0.0
    tot_s = tot_n = 0.0
    npath = 0
    for order in itertools.permutations(diffs):
        cur, s, n, ok = c1, 0, 0, True
        for pos in order:
            nxt = cur[:pos] + c2[pos] + cur[pos + 1:]
            a, b = CODON_TABLE[cur], CODON_TABLE[nxt]
            if b == "*":
                ok = False
                break
            if a == b:
                s += 1
            else:
                n += 1
            cur = nxt
        if ok:
            tot_s += s; tot_n += n; npath += 1
    if npath == 0:
        return None
    return tot_s / npath, tot_n / npath

def ng86(seq1, seq2):
    """Pairwise NG86 on two aligned codon sequences. Skips codons with gaps/ambiguity/stops.
    Returns dict with pS, pN, dS, dN (JC-corrected; NaN if saturated) and codons compared."""
    S = N = Sd = Nd = 0.0
    ncod = 0
    for i in range(0, min(len(seq1), len(seq2)) - 2, 3):
        c1, c2 = seq1[i:i + 3].upper(), seq2[i:i + 3].upper()
        if c1 not in CODON_TABLE or c2 not in CODON_TABLE:
            continue
        s1, s2 = _syn_sites(c1), _syn_sites(c2)
        if s1 is None or s2 is None:
            continue
        pc = _path_counts(c1, c2)
        if pc is None:
            continue
        ncod += 1
        S += (s1 + s2) / 2
        N += 3 - (s1 + s2) / 2
        Sd += pc[0]; Nd += pc[1]
    if ncod == 0 or S == 0 or N == 0:
        return dict(codons=ncod, pS=float("nan"), pN=float("nan"), dS=float("nan"), dN=float("nan"))
    pS, pN = Sd / S, Nd / N
    jc = lambda p: -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else float("nan")
    return dict(codons=ncod, pS=pS, pN=pN, dS=jc(pS), dN=jc(pN))

# ---------------------------------------------------------------- mmCIF (AlphaFold 3 output) CA atoms
def read_cif_ca(path, chain=None):
    """Parse _atom_site loop; return list of dicts (resnum, resname, x, y, z, plddt) for CA atoms of one chain."""
    cols, rows, in_loop, in_atoms = [], [], False, False
    with open_any(path) as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                in_loop, in_atoms, cols = True, False, []
                continue
            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].split()[0]); in_atoms = True
                continue
            if in_atoms:
                if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                    if rows:
                        break
                    in_loop = in_atoms = False
                    continue
                rows.append(s.split())
    idx = {c: i for i, c in enumerate(cols)}
    need = ["label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv"]
    for n in need:
        if n not in idx:
            raise ValueError(f"{path}: _atom_site.{n} missing")
    seqcol = "label_seq_id" if "label_seq_id" in idx else "auth_seq_id"
    chcol = "label_asym_id" if "label_asym_id" in idx else "auth_asym_id"
    out = []
    first_chain = None
    for r in rows:
        if r[idx["label_atom_id"]].strip('"') != "CA":
            continue
        ch = r[idx[chcol]]
        if first_chain is None:
            first_chain = ch
        if (chain or first_chain) != ch:
            continue
        out.append(dict(resnum=int(r[idx[seqcol]]),
                        resname=r[idx["label_comp_id"]] if "label_comp_id" in idx else "UNK",
                        x=float(r[idx["Cartn_x"]]), y=float(r[idx["Cartn_y"]]), z=float(r[idx["Cartn_z"]]),
                        plddt=float(r[idx["B_iso_or_equiv"]])))
    return out

THREE2ONE = dict(ALA="A", ARG="R", ASN="N", ASP="D", CYS="C", GLN="Q", GLU="E", GLY="G", HIS="H", ILE="I",
                 LEU="L", LYS="K", MET="M", PHE="F", PRO="P", SER="S", THR="T", TRP="W", TYR="Y", VAL="V")

# ---------------------------------------------------------------- superposition
def kabsch(P, Q):
    """Rotation R and translation t minimising |(P @ R.T + t) - Q|. P, Q: (n,3)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - pc @ R.T

def iterative_superpose(P, Q, cutoff=4.0, min_frac=0.5, iters=10):
    """Kabsch, then refit on pairs within `cutoff` A (keeps >= min_frac of pairs). Returns R, t, mask used."""
    mask = np.ones(len(P), bool)
    for _ in range(iters):
        R, t = kabsch(P[mask], Q[mask])
        d = np.linalg.norm(P @ R.T + t - Q, axis=1)
        new = d < cutoff
        if new.sum() < max(3, min_frac * len(P)):
            new = d <= np.quantile(d, min_frac)
        if np.array_equal(new, mask):
            break
        mask = new
    R, t = kabsch(P[mask], Q[mask])
    return R, t, mask
