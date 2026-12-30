#!/usr/bin/env python3
"""The genomes of a Tree of Life survey: one row per species, with everything `mmom scan` needs.

    tolasm -f species,group,tolid,assembly,released,accession,level,kingdom,phylum,class,order,\
        family,genus,ploidy,haps,path,hap2,released_path,kmer_dir > tolasm.tsv
    manifest.py tolasm.tsv --organelle-db DIR --gene-sets DIR --out LISTS

Per species (plants and animals; --kingdoms for others), from tolasm's latest assembly:

- the FASTA: the INSDC release when there is one (its headers name the organelles, and its
  assembly report lists them), else the curated primary, whose chromosome list names the
  organelle sequences (passed with --assign). A report's organelle row without a GenBank
  accession is an older RefSeq mitogenome mapped onto the assembly, not in its FASTA, and is left
  out (4 fish in the first full run had no other and failed);
- plants: an organelle the assembly lacks comes from the plant organellar database (oatk, the same
  species' HiFi reads) when its QC is pass or flag. oatk names contigs ctgNNNNNNc (circular) or
  ctgNNNNNNl (linear), the same in both organelles' files, so run_one.sh puts the compartment
  before each name (mito_ctg000001c) and the linear column lists the l ones so named;
- the gene sets: viridiplantae, or metazoa/PHYLUM (metazoa/other where there is none);
- the HiFi k31 table (fastk.ktab) when there is one, and the second haplotype for --haplotype;
- threads, memory and hours from the nuclear size (and a second haplotype, whose step grows with
  it).

Writes LISTS/plants.tsv, LISTS/animals.tsv (one per kingdom asked for), LISTS/skipped.tsv (the
species left out, and why) and prints counts. Only reads.
"""
import argparse
import csv
import glob
import gzip
import os
import sys
from collections import Counter

KINGDOMS = {"Viridiplantae": "plants", "Metazoa": "animals"}
# assembly reports' and chromosome lists' organelle names -> mmom's compartments
ORGANELLE = {"mitochondrion": "mito", "chloroplast": "plastid", "plastid": "plastid"}
COLS = ["id", "species", "group", "kingdom", "phylum", "class", "order", "family", "genus", "assembly",
        "accession", "released", "level", "ploidy", "fasta", "nuclear_mb", "nuclear_seqs", "mito_from",
        "plastid_from", "organelle_files", "assign", "linear", "gene_sets", "kmers", "kmers_gb", "hap2",
        "threads", "mem_gb", "hours"]


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def from_report(fasta):
    """Nuclear bases and sequences, and organelle sequence names by compartment, from the NCBI
    assembly report beside an INSDC FASTA (None without one)."""
    reports = glob.glob(os.path.join(os.path.dirname(fasta), "*.assembly_report.txt"))
    if not reports:
        return None
    bp = seqs = 0
    orgs = {}
    with open(reports[0]) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            comp = ORGANELLE.get(c[3].lower()) if c[7] == "non-nuclear" else None
            # GenBank-Accn na: only a RefSeq record (NC_...), not a sequence of the INSDC FASTA
            if comp and c[4] != "na":
                orgs.setdefault(comp, []).append(c[0])
            elif c[7] != "non-nuclear":
                bp += int(c[8]) if c[8].isdigit() else 0
                seqs += 1
    return bp, seqs, orgs


def from_curated(fasta):
    """The same from a curated primary: its chromosome list (organelles) and its lengths file
    (or .fai); None when neither gives the lengths."""
    stem = fasta[: -len(".fa.gz")] if fasta.endswith(".fa.gz") else fasta[: -len(".fa")]
    orgs = {}
    for cl in (stem + ".chromosome_list.tsv.gz", stem + ".chromosome_list.tsv"):
        if os.path.exists(cl):
            with opener(cl) as f:
                for line in f:
                    c = line.rstrip("\n").split("\t")
                    comp = ORGANELLE.get(c[3].lower()) if len(c) > 3 else None
                    if comp:
                        orgs.setdefault(comp, []).append(c[0])
            break
    named = {n for v in orgs.values() for n in v}
    lengths = []
    if os.path.exists(stem + ".lengths"):
        with open(stem + ".lengths") as f:
            lengths = [(p[1], int(p[0])) for p in (l.split() for l in f) if len(p) >= 2 and p[0].isdigit()]
    elif os.path.exists(fasta + ".fai"):
        with open(fasta + ".fai") as f:
            lengths = [(p[0], int(p[1])) for p in (l.split("\t") for l in f)]
    if not lengths:
        return None
    nuc = [n for s, n in lengths if s not in named]
    return sum(nuc), len(nuc), orgs


def organelle_db(root):
    """Per species and compartment, (FASTA, QC status, its linear contigs named as run_one.sh
    renames them: COMP_NAME) from the plant organellar database."""
    qc = {}
    with open(os.path.join(root, "analysis/qc_basic_stats/results/qc_summary.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qc[(r["species"], "mito" if r["organelle"] == "mito" else "plastid")] = r
    out = {}
    for (species, comp), r in qc.items():
        sub, tag = ("mito", "mito") if comp == "mito" else ("plastid", "pltd")
        files = sorted(glob.glob(os.path.join(root, "data", sub, species, f"*.{tag}.ctg.fasta")))
        if not files or not os.path.exists(files[0] + ".fai"):
            continue
        with open(files[0] + ".fai") as f:
            names = [l.split("\t")[0] for l in f]
        linear = [f"{comp}_{n}" for n in names if not n.endswith("c")]
        out[(species, comp)] = (files[0], r["status"], linear)
    return out


def resources(nuclear_mb, hap2, kmers_gb):
    """Threads, memory (GB) and hours. A scan holds about 0.5 GB and 0.45 GB per Gb of nucleus
    (stage 1: 8.6 Gb, 3.7 GB), twice that with a hap2. The k-mer table is memory-mapped, and the
    pages its lookups read count as the process's memory: about 8 KB per k-mer looked up, so they
    grow with the junctions tested and the table's size bounds them (trial: 102 junctions and a
    5.5 GB table, 1.4 GB in all; 11,472 junctions and 18 GB, 5.9 GB). Taken as 0.3 GB per GB of
    table up to 12 GB, then asked for half as much again plus 2 GB, in steps of 8. Threads and
    hours from the pilot (48 genomes): under 5 Gb the median scan took 5 minutes, at most 23;
    over 5 Gb its time goes to the haplotype and reads steps, which use one core (at most 3 of
    4 in use; Viscum album, 94 Gb, 7.9 h), so those get 2 cores and 48 h, the long queue.
    Anchusa arvensis (14.9 Gb) peaked at 69 GB, over twice this estimate: submit.sh MEMX=2 is
    for such genomes."""
    gb = nuclear_mb / 1000
    peak = 0.5 + gb * (0.9 if hap2 else 0.45) + min(0.3 * kmers_gb, 12)
    mem = max(8, -(-(1.5 * peak + 2) // 8) * 8)
    if gb < 2:
        return 1, int(mem), 12
    if gb < 5:
        return (2 if hap2 else 1), int(mem), 12
    return 2, int(mem), 48


def table_gb(ktab):
    """A FastK table's size in GB: its hidden parts beside the stub (.NAME.ktab.1 ...)."""
    d, name = os.path.split(ktab)
    return sum(os.path.getsize(p) for p in glob.glob(os.path.join(d, f".{name}.*"))) / 1e9


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("tolasm")
    ap.add_argument("--organelle-db", required=True, help="the plant organellar database's directory")
    ap.add_argument("--gene-sets", required=True, help="mmom's gene sets (viridiplantae/, metazoa/PHYLUM/)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--kingdoms", default="Viridiplantae,Metazoa")
    a = ap.parse_args()
    kingdoms = a.kingdoms.split(",")
    db = organelle_db(a.organelle_db)
    metazoa = {p for p in os.listdir(os.path.join(a.gene_sets, "metazoa"))}
    rows = {k: [] for k in kingdoms}
    skipped = []
    with open(a.tolasm) as f:
        species = list(csv.DictReader(f, delimiter="\t"))
    for s in species:
        k = s["kingdom"]
        if k not in kingdoms:
            continue
        released = bool(s["released_path"]) and os.path.exists(s["released_path"])
        fasta = s["released_path"] if released else s["path"]
        got = from_report(fasta) if released else from_curated(fasta)
        if got is None:
            skipped.append((s["tolid"], s["species"], k, "no assembly report, chromosome list or lengths"))
            continue
        bp, nseqs, orgs = got
        r = {c: s.get(c, "") for c in ("species", "group", "kingdom", "phylum", "class", "order", "family",
                                     "genus", "assembly", "accession", "level", "ploidy")}
        r.update(id=s["tolid"], released="yes" if released else "no", fasta=fasta,
                 nuclear_mb=f"{bp / 1e6:.1f}", nuclear_seqs=nseqs)
        files, assign, linear = [], [], []
        wanted = ("mito", "plastid") if k == "Viridiplantae" else ("mito",)
        for comp in wanted:
            if comp in orgs:
                r[f"{comp}_from"] = "release" if released else "curated"
                if not released:
                    assign.append(f"{comp}={','.join(orgs[comp])}")
                continue
            hit = db.get((s["species"], comp)) if k == "Viridiplantae" else None
            if hit and hit[1] in ("pass", "flag"):
                r[f"{comp}_from"] = f"db:{hit[1]}"
                files.append(f"{comp}={hit[0]}")
                linear.extend(hit[2])
            else:
                r[f"{comp}_from"] = f"db:{hit[1]}" if hit else "none"
        if k != "Viridiplantae":
            r["plastid_from"] = "-"
        if all(r[f"{c}_from"] in ("none",) or r[f"{c}_from"].endswith("fail") for c in wanted):
            skipped.append((s["tolid"], s["species"], k, "no organelle in the assembly or the database"))
            continue
        r["organelle_files"] = ";".join(files) or "-"
        r["assign"] = ";".join(assign) or "-"
        r["linear"] = ",".join(linear) or "-"
        if k == "Viridiplantae":
            r["gene_sets"] = os.path.join(a.gene_sets, "viridiplantae")
        else:
            r["gene_sets"] = os.path.join(a.gene_sets, "metazoa", s["phylum"] if s["phylum"] in metazoa else "other")
        ktab = os.path.join(s["kmer_dir"], "fastk.ktab") if s["kmer_dir"] else ""
        r["kmers"] = ktab if ktab and os.path.exists(ktab) else "-"
        kgb = table_gb(ktab) if r["kmers"] != "-" else 0.0
        r["kmers_gb"] = f"{kgb:.1f}"
        hap2 = s["hap2"] if s["hap2"] and os.path.exists(s["hap2"]) else ""
        r["hap2"] = hap2 or "-"
        r["threads"], r["mem_gb"], r["hours"] = resources(bp / 1e6, bool(hap2), kgb)
        rows[k].append(r)
    os.makedirs(a.out, exist_ok=True)
    for k, rs in rows.items():
        name = KINGDOMS.get(k, k.lower())
        rs.sort(key=lambda r: (r["group"], r["species"]))
        with open(os.path.join(a.out, f"{name}.tsv"), "w") as w:
            w.write("\t".join(COLS) + "\n")
            for r in rs:
                # '-' for every empty value: bash's read joins empty tab-separated fields
                w.write("\t".join("-" if str(r.get(c, "")) in ("", "None") else str(r[c]) for c in COLS) + "\n")
        c = Counter()
        for r in rs:
            c["mito " + r["mito_from"].split(":")[0]] += 1
            if k == "Viridiplantae":
                c["plastid " + r["plastid_from"].split(":")[0]] += 1
            c["kmers" if r["kmers"] != "-" else "no kmers"] += 1
            c["hap2" if r["hap2"] != "-" else "no hap2"] += 1
            c[f"{r['threads']} cores {r['mem_gb']} GB"] += 1
        gb = sum(float(r["nuclear_mb"]) for r in rs) / 1000
        print(f"{name}: {len(rs)} genomes, {gb:,.0f} Gb nuclear; " + ", ".join(f"{n} {k2}" for k2, n in sorted(c.items())))
    with open(os.path.join(a.out, "skipped.tsv"), "w") as w:
        w.write("id\tspecies\tkingdom\twhy\n")
        for s in skipped:
            w.write("\t".join(s) + "\n")
    print(f"skipped: {len(skipped)}; " + ", ".join(f"{n} {why}" for why, n in Counter(s[3] for s in skipped).items()),
          file=sys.stderr)


if __name__ == "__main__":
    main()
