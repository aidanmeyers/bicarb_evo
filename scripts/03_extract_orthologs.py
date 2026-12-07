#!/usr/bin/env python3
"""Step 3: pull each target gene's orthogroup and its 1:1 orthologs out of the OrthoFinder results.

Outputs
  results/orthologs/<locus>.fna / .faa   one sequence per species (1:1 orthologs only) -> selection + structure
  results/families/<family>.faa          every member of every orthogroup that contains a target -> family phylogeny
  results/ortholog_table.tsv             per locus x species: orthogroup, relationship, chosen ID
Relationships: 1:1 (kept), 1:many / many:1 / many:many (excluded unless you resolve them in
config/manual_orthologs.tsv using the family tree), absent.
"""
import argparse, os, sys, glob, csv
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
from bicarb_lib import read_fasta, write_fasta

def split_ids(cell):
    return [x.strip() for x in cell.split(",") if x.strip()]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--of", default="results_orthofinder", help="OrthoFinder Results_* directory")
    ap.add_argument("--targets", default="config/targets.tsv")
    ap.add_argument("--names", default="data/Cele_gene_names.tsv")
    ap.add_argument("--manual", default="config/manual_orthologs.tsv")
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="results")
    ap.add_argument("--ref", default="Cele")
    a = ap.parse_args()
    os.makedirs(f"{a.out}/orthologs", exist_ok=True); os.makedirs(f"{a.out}/families", exist_ok=True)

    # locus/sequence-name -> WBGene
    name2wb = {}
    if os.path.exists(a.names):
        for r in csv.DictReader(open(a.names), delimiter="\t"):
            for k in ("locus", "sequence_name", "name"):
                if r.get(k):
                    name2wb[r[k]] = r["wbgene"]
    targets = [l.rstrip("\n").split("\t")[:2] for l in open(a.targets) if l.strip() and not l.startswith("#")]

    # Orthogroups
    og_of, og_members = {}, {}
    # OrthoFinder 2: Orthogroups/Orthogroups.tsv (Orthogroup, species...)
    # OrthoFinder 3: may only write Phylogenetic_Hierarchical_Orthogroups/N0.tsv (HOG, OG, Gene Tree Parent Clade, species...)
    ogf = f"{a.of}/Orthogroups/Orthogroups.tsv"
    first = 1
    if not os.path.exists(ogf):
        ogf = f"{a.of}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"; first = 3
    print(f"orthogroups from {ogf}")
    with open(ogf) as fh:
        rd = csv.reader(fh, delimiter="\t"); header = next(rd); tags = header[first:]
        for row in rd:
            mem = []
            for cell in row[first:]:
                mem += split_ids(cell)
            og_members[row[0]] = mem
            for g in mem:
                og_of[g] = row[0]
    others = [t for t in tags if t != a.ref]

    # pairwise orthologue tables
    pair = {}
    # OrthoFinder 3: one gzipped file per species, Orthologs/<ref>.tsv.gz with columns
    #   Orthogroup, Species, <ref genes>, Orthologs   (one row per orthogroup x other species)
    of3 = f"{a.of}/Orthologs/{a.ref}.tsv.gz"
    if os.path.exists(of3):
        import gzip
        print(f"pairwise orthologs from {of3}")
        pair = {t: [] for t in others}
        with gzip.open(of3, "rt") as fh:
            rd = csv.reader(fh, delimiter="\t"); next(rd)
            for row in rd:
                if len(row) >= 4 and row[1] in pair:
                    pair[row[1]].append((row[0], split_ids(row[2]), split_ids(row[3])))
    for t in (others if not pair else []):
        f = next((p for p in (f"{a.of}/Orthologues/Orthologues_{a.ref}/{a.ref}__v__{t}.tsv",
                              f"{a.of}/Orthologs/Orthologs_{a.ref}/{a.ref}__v__{t}.tsv")
                  if os.path.exists(p)), None)
        if f is None:
            hits = glob.glob(f"{a.of}/Orth*/*{a.ref}*/{a.ref}__v__{t}.tsv")
            f = hits[0] if hits else ""
            if not f:
                print(f"WARNING: no pairwise ortholog file for {a.ref} vs {t}")
        rows = []
        if f and os.path.exists(f):
            with open(f) as fh:
                rd = csv.reader(fh, delimiter="\t"); next(rd)
                for row in rd:
                    rows.append((row[0], split_ids(row[1]), split_ids(row[2])))
        pair[t] = rows

    manual = defaultdict(dict)
    if os.path.exists(a.manual):
        for l in open(a.manual):
            if l.strip() and not l.startswith("#"):
                locus, tag, sid = l.rstrip("\n").split("\t")[:3]
                manual[locus][tag] = sid

    cds, prot = {}, {}
    for t in tags:
        cds.update(dict(read_fasta(f"{a.data}/cds/{t}.fna")))
        prot.update(dict(read_fasta(f"{a.data}/proteomes/{t}.faa")))

    table = open(f"{a.out}/ortholog_table.tsv", "w")
    table.write("family\tlocus\tref_id\torthogroup\tspecies\trelationship\tchosen_id\tn_ref_copies\tn_species_copies\n")
    fam_ogs = defaultdict(set)
    for fam, locus in targets:
        wb = locus if locus.startswith("WBGene") else name2wb.get(locus)
        ref_id = f"{a.ref}_{wb}" if wb else None
        if not ref_id or ref_id not in og_of:
            print(f"WARNING {locus}: not found (WBGene={wb}); check name or whether it was dropped in step 1")
            table.write(f"{fam}\t{locus}\t{ref_id}\tNA\t{a.ref}\tmissing\tNA\t0\t0\n"); continue
        og = og_of[ref_id]; fam_ogs[fam].add(og)
        chosen = [(a.ref, ref_id)]
        table.write(f"{fam}\t{locus}\t{ref_id}\t{og}\t{a.ref}\treference\t{ref_id}\t1\t1\n")
        for t in others:
            hit = [(r, o) for _, r, o in pair[t] if ref_id in r]
            if t in manual.get(locus, {}):
                sid = manual[locus][t]
                rel = "manual"
                if sid != "NONE":
                    chosen.append((t, sid))
                nr = len(hit[0][0]) if hit else 0; no = len(hit[0][1]) if hit else 0
            elif not hit:
                rel, sid, nr, no = "absent", "NA", 0, 0
            else:
                r, o = hit[0]; nr, no = len(r), len(o)
                rel = {(True, True): "1:1", (True, False): "1:many", (False, True): "many:1"}.get(
                    (nr == 1, no == 1), "many:many")
                sid = o[0] if rel == "1:1" else ",".join(o)
                if rel == "1:1":
                    chosen.append((t, o[0]))
            table.write(f"{fam}\t{locus}\t{ref_id}\t{og}\t{t}\t{rel}\t{sid}\t{nr}\t{no}\n")
        write_fasta(f"{a.out}/orthologs/{locus}.fna", [(sid, cds[sid]) for _, sid in chosen])
        write_fasta(f"{a.out}/orthologs/{locus}.faa", [(sid, prot[sid]) for _, sid in chosen])
        print(f"{locus}: {og}, {len(chosen)} species with usable orthologs ({', '.join(t for t, _ in chosen)})")
    table.close()
    for fam, ogs in fam_ogs.items():
        mem = sorted({g for og in ogs for g in og_members[og]})
        write_fasta(f"{a.out}/families/{fam}.faa", [(g, prot[g]) for g in mem])
        with open(f"{a.out}/families/{fam}.orthogroups.txt", "w") as fh:
            fh.write("\n".join(sorted(ogs)) + "\n")
        print(f"{fam}: {len(mem)} proteins from orthogroups {', '.join(sorted(ogs))}")

if __name__ == "__main__":
    main()
