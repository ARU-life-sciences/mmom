#!/usr/bin/env python3
"""The survey's pilot: about fifty genomes from the manifests at the extremes the full run will
meet, to measure time and memory and find failures before thousands of jobs.

    pilot.py LISTS/plants.tsv LISTS/animals.tsv > LISTS/pilot.tsv

Taken, without repeats: the five largest nuclei, the three smallest, the three in the most
sequences, the three largest with a second haplotype, four polyploid plants, three animals without
a k-mer table, three curated (unreleased) assemblies, four plants with organelles from the
database (linear ones first), two plants missing an organelle, one genome for each gene set not yet
covered, then ten at random (seeded) for the common case. Rows keep the manifests' columns, with
a `why` column last.
"""
import csv
import random
import sys


def main():
    rows = []
    for path in sys.argv[1:]:
        with open(path) as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    cols = list(rows[0].keys())
    mb = lambda r: float(r["nuclear_mb"])
    picked = {}

    def take(why, rs, n):
        k = 0
        for r in rs:
            if k == n:
                break
            if r["id"] not in picked:
                picked[r["id"]] = (r, why)
                k += 1

    plants = [r for r in rows if r["kingdom"] == "Viridiplantae"]
    animals = [r for r in rows if r["kingdom"] == "Metazoa"]
    take("largest nucleus", sorted(rows, key=mb, reverse=True), 5)
    take("smallest nucleus", sorted(rows, key=mb), 3)
    take("most sequences", sorted(rows, key=lambda r: int(r["nuclear_seqs"]), reverse=True), 3)
    take("largest with hap2", sorted((r for r in rows if r["hap2"] != "-"), key=mb, reverse=True), 3)
    take("polyploid plant", sorted((r for r in plants if r["ploidy"] not in ("-", "1", "2")), key=mb), 4)
    take("no k-mer table", (r for r in animals if r["kmers"] == "-"), 3)
    take("curated assembly", (r for r in rows if r["released"] == "no"), 3)
    take("organelles from the database", sorted((r for r in plants if r["organelle_files"] != "-"),
                                                key=lambda r: r["linear"] == "-"), 4)
    take("an organelle missing", (r for r in plants if "none" in (r["mito_from"], r["plastid_from"])), 2)
    covered = {r["gene_sets"] for r, _ in picked.values()}
    for gs in sorted({r["gene_sets"] for r in rows} - covered):
        take("gene set " + gs.rstrip("/").split("/")[-1], (r for r in rows if r["gene_sets"] == gs), 1)
    rest = [r for r in rows if r["id"] not in picked]
    random.Random(2026).shuffle(rest)
    take("random", rest, 10)
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(cols + ["why"])
    for r, why in picked.values():
        w.writerow([r[c] for c in cols] + [why])


if __name__ == "__main__":
    main()
