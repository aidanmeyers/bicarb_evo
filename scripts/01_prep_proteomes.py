#!/usr/bin/env python3
"""Step 1: one CDS per gene (longest valid isoform), translated in-house so protein and CDS always match.

For each species tag in config/species.tsv:
  data/raw/<tag>.cds.fa.gz  ->  data/proteomes/<tag>.faa  (input to OrthoFinder)
                                data/cds/<tag>.fna        (codon sequences, same IDs)
IDs are "<tag>_<geneID>" (e.g. Cele_WBGene00009920). A QC table records what was kept or dropped.
For C. elegans, the GFF3 is parsed to map locus names (abts-1) and sequence names (F52B5.1) to WBGene IDs.
"""
import argparse, re, os, sys, csv
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_fasta, write_fasta, translate, open_any

GENE_RE = re.compile(r"\bgene[=:](\S+)")

def gene_of(header):
    """WormBase and ParaSite CDS headers carry 'gene=WBGene...'. Returns None if absent."""
    m = GENE_RE.search(header)
    return m.group(1).split(":")[-1] if m else None

def clean_cds(seq):
    """Return (cds_without_terminal_stop, reason_or_None)."""
    s = seq.upper()
    if len(s) % 3:
        return None, "length_not_multiple_of_3"
    if set(s) - set("ACGT"):
        return None, "ambiguous_bases"
    prot = translate(s)
    if prot.endswith("*"):
        s, prot = s[:-3], prot[:-1]
    if "*" in prot:
        return None, "internal_stop"
    return s, None

def parse_gff_names(gff):
    """WBGene -> {locus, sequence_name, Name} from gene features (handles WormBase and ParaSite styles)."""
    names = {}
    with open_any(gff) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            gid = attrs.get("ID", "").split(":")[-1]
            if not gid.startswith("WBGene"):
                gid = attrs.get("Name", gid)
            names[gid] = {k: attrs[k] for k in ("locus", "sequence_name", "Name") if k in attrs}
    return names

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", default="config/species.tsv")
    ap.add_argument("--raw", default="data/raw")
    ap.add_argument("--out", default="data")
    a = ap.parse_args()
    os.makedirs(f"{a.out}/proteomes", exist_ok=True); os.makedirs(f"{a.out}/cds", exist_ok=True)
    tags = [l.split("\t")[0] for l in open(a.species) if l.strip() and not l.startswith("#")]
    qc = open(f"{a.out}/prep_qc.tsv", "w"); qc.write("tag\tgenes_in\tgenes_kept\ttranscripts_dropped\tdrop_reasons\n")
    for tag in tags:
        recs = read_fasta(f"{a.raw}/{tag}.cds.fa.gz") if os.path.exists(f"{a.raw}/{tag}.cds.fa.gz") \
            else read_fasta(f"{a.raw}/{tag}.cds.fa")
        best, reasons = {}, defaultdict(int)
        genes = set()
        for h, s in recs:
            g = gene_of(h)
            if g is None:
                reasons["no_gene_tag"] += 1; continue
            genes.add(g)
            c, why = clean_cds(s)
            if why:
                reasons[why] += 1; continue
            if g not in best or len(c) > len(best[g][1]):
                best[g] = (h.split()[0], c)
        if reasons["no_gene_tag"] > 0.5 * len(recs):
            sys.exit(f"{tag}: most CDS headers lack 'gene=' (example: {recs[0][0]!r}). "
                     "Edit gene_of() in this script to match your file's header format.")
        ids = sorted(best)
        write_fasta(f"{a.out}/cds/{tag}.fna", [(f"{tag}_{g}", best[g][1]) for g in ids])
        write_fasta(f"{a.out}/proteomes/{tag}.faa", [(f"{tag}_{g}", translate(best[g][1])) for g in ids])
        with open(f"{a.out}/cds/{tag}.isoforms.tsv", "w") as iso:
            iso.write("seq_id\tgene\tchosen_transcript\tcds_nt\n")
            for g in ids:
                iso.write(f"{tag}_{g}\t{g}\t{best[g][0]}\t{len(best[g][1])}\n")
        qc.write(f"{tag}\t{len(genes)}\t{len(ids)}\t{sum(reasons.values())}\t"
                 f"{';'.join(f'{k}={v}' for k, v in reasons.items())}\n")
        print(f"{tag}: {len(ids)} genes kept of {len(genes)}")
    qc.close()
    gff = f"{a.raw}/Cele.gff3.gz"
    if os.path.exists(gff) or os.path.exists(gff[:-3]):
        names = parse_gff_names(gff if os.path.exists(gff) else gff[:-3])
        with open(f"{a.out}/Cele_gene_names.tsv", "w") as out:
            out.write("wbgene\tlocus\tsequence_name\tname\n")
            for g, d in sorted(names.items()):
                nm = d.get("Name", "") if d.get("Name", "") != g else ""   # Ensembl/ParaSite put the locus in Name=
                out.write(f"{g}\t{d.get('locus', '')}\t{d.get('sequence_name', '')}\t{nm}\n")
        print(f"Cele: {len(names)} gene names parsed from GFF3")

if __name__ == "__main__":
    main()
