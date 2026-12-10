"""Small result tables for the onsm scope, from the pilot outputs.

usage: tables.py OUT_ROOT PILOT_SUMMARY.tsv RESULTS_DIR

Reads OUT_ROOT/<genome>/{compartments,times,loci,junctions}.tsv and compare.py's summary, and writes
to RESULTS_DIR:
  timing.tsv     per genome: nuclear size, organelles, CPU s and peak GB of mmat search and align
                 (organelles against the nucleus), and of the k-mer profile step;
  found.tsv      per genome and donor: nuclear bp covered by each engine (>= 80% identity, >= 100 bp),
                 by both, by one only, and search's bp at 80-95% identity;
  mtpt.tsv       plastid in mitochondrion: mito bp covered by each engine;
  top_loci.tsv   the three largest nuclear loci per genome (search hits merged within 2 kb);
  depth.tsv      per genome: the k-mer histogram's peaks and the depth of sequence on both haplotypes;
  junctions.tsv  per junction window of the 40 largest loci: read k-mer counts of the flank, of the
                 30 k-mers crossing the junction, and of the insert, and a call on the crossing count;
  junction_calls.tsv  the calls counted per genome;
  negctl.tsv     the negative control (negctl.sh): made-up junctions and how many lack crossing k-mers.
"""
import csv
import os
import sys

root, summary, res = sys.argv[1:4]
os.makedirs(res, exist_ok=True)
ORDER = ["Arabidopsis_thaliana", "Daucus_carota", "Rhinanthus_minor", "Acer_pseudoplatanus", "Cygnus_olor"]
genomes = [g for g in ORDER if os.path.isdir(os.path.join(root, g))]
short = lambda g: g.replace("_", " ")


def rows(path):
    with open(path) as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def write(name, header, body):
    with open(os.path.join(res, name), "w") as f:
        f.write("\t".join(header) + "\n")
        for r in body:
            f.write("\t".join(str(x) for x in r) + "\n")


# timing
tbody = []
for g in genomes:
    comp = [l.rstrip("\n").split("\t") for l in open(os.path.join(root, g, "compartments.tsv"))]
    nuc = next(int(c[2]) for c in comp if c[0] == "nuclear")
    mito = sum(int(c[2]) for c in comp if c[0] == "mito")
    pltd = sum(int(c[2]) for c in comp if c[0] == "plastid")
    t = {r["step"]: r for r in rows(os.path.join(root, g, "times.tsv"))}
    cpu = lambda s: f"{float(t[s]['user_s']) + float(t[s]['sys_s']):.0f}" if s in t else "-"
    gb = lambda s: f"{int(t[s]['maxrss_kb']) / 1048576:.2f}" if s in t else "-"
    wall = lambda s: f"{float(t[s]['wall_s']):.0f}" if s in t else "-"
    tbody.append([short(g), f"{nuc / 1e9:.2f}", f"{mito / 1e3:.0f}", f"{pltd / 1e3:.0f}" if pltd else "-",
                  cpu("search_org_nuc"), gb("search_org_nuc"), cpu("align_org_nuc"), gb("align_org_nuc"),
                  wall("profile"), cpu("profile")])
write("timing.tsv", ["genome", "nuclear_gb", "mito_kb", "plastid_kb", "search_cpu_s", "search_peak_gb",
                     "align_cpu_s", "align_peak_gb", "kmer_wall_s", "kmer_cpu_s"], tbody)

# found / mtpt
summ = rows(summary)
key = lambda r: (r["genome"], r["comparison"], r["donor"])
by = {}
for r in summ:
    by.setdefault(key(r), {})[r["engine"]] = r
fbody, mbody = [], []
for g in genomes:
    for comp, donor in [("org_vs_nuc", "mito"), ("org_vs_nuc", "plastid"), ("pltd_vs_mito", "plastid")]:
        e = by.get((g, comp, donor))
        if not e:
            continue
        s, a = e["search"], e["align"]
        line = [short(g), donor, s["recipient_bp"], a["recipient_bp"], s["recip_bp_both"],
                s["recip_bp_this_only"], a["recip_bp_this_only"], s["recip_bp_id80_95"], a["recip_bp_id80_95"]]
        (fbody if comp == "org_vs_nuc" else mbody).append(line)
hdr = ["genome", "donor", "search_bp", "align_bp", "both_bp", "search_only_bp", "align_only_bp",
       "search_bp_id80_95", "align_bp_id80_95"]
write("found.tsv", hdr, fbody)
write("mtpt.tsv", hdr, mbody)

# top loci
lbody = []
for g in genomes:
    for r in rows(os.path.join(root, g, "loci.tsv"))[:3]:
        lbody.append([short(g), r["locus"], f"{r['chrom']}:{int(r['start']) + 1}-{r['end']}", r["span"],
                      r["aligned_bp"], r["mean_pident"], r["organelle_seqs"].count(",") + 1])
write("top_loci.tsv", ["genome", "locus", "region", "span_bp", "aligned_bp", "mean_identity", "organelle_seqs"],
      lbody)

# junctions, against the read depth of sequence on both haplotypes (H) taken from the table's histogram:
# the histogram's peak nearest 2 x GenomeScope kmercov, or nearest kmercov when no peak lies within 25%
# of 2 x kmercov (a fully homozygous genome, where GenomeScope's fit puts kmercov on the only peak).
def depth_peaks(ktab):
    d = os.path.dirname(ktab)
    h = {}
    for l in open(os.path.join(d, "fastk.hist.txt")):
        f = l.split()
        if len(f) == 2 and f[0].isdigit():
            h[int(f[0])] = int(f[1])
    top = max(h)  # the last bin holds every higher count
    c = 1
    while c + 1 in h and h[c + 1] < h[c]:
        c += 1
    sm = {x: sum(h.get(x + d, 0) for d in range(-2, 3)) / 5 for x in h if c < x < min(top, 1000)}
    mx = max(sm.values())
    # local maxima, leaving out the edge next to the last bin (it rises into the bin of all higher counts)
    peaks = [x for x in sm if sm[x] > 0.05 * mx and x < 0.9 * min(top, 1000)
             and all(sm[x] >= sm.get(x + d, 0) for d in range(-4, 5) if d)]
    cov = next(float(l.split()[1]) for l in open(os.path.join(d, "fastk_genomescope_model.txt"))
               if l.startswith("kmercov"))
    near = lambda t: min(peaks, key=lambda x: abs(x - t))
    both = near(2 * cov) if abs(near(2 * cov) - 2 * cov) <= 0.25 * 2 * cov else near(cov)
    return sorted(peaks), cov, both


def call(flank_med, cross_med, zero, both):
    """The call on one junction from the median count of its 30 crossing k-mers (as a fraction r of
    the depth of sequence on both haplotypes) and of its flank. 0.65-0.75 is left unclear: inbred
    Arabidopsis, with no second haplotype, has junctions down to 0.62 from local dips in coverage."""
    if zero:
        return "k-mers missing"
    r = cross_med / both
    if r < 0.25:
        return "low"
    if r <= 0.65:
        return "insert on one haplotype" if flank_med / both >= 0.75 else "region on one haplotype"
    if r < 0.75:
        return "unclear"
    if r <= 1.5:
        return "both haplotypes"
    return "repeated"


CALLS = ["both haplotypes", "insert on one haplotype", "region on one haplotype", "unclear", "repeated", "low",
         "k-mers missing"]
jbody, dbody, cbody = [], [], []
for g in genomes:
    p = os.path.join(root, g, "junctions.tsv")
    if not os.path.exists(p):
        continue
    meta = dict(l.rstrip("\n").split("\t", 1) for l in open(os.path.join(root, g, "meta.tsv")))
    peaks, cov, both = depth_peaks(meta["ktab"])
    base = next((l.split("=")[-1].strip() for l in open(p) if l.startswith("# baseline")), "nan")
    dbody.append([short(g), ", ".join(map(str, peaks)), f"{cov:.1f}", both, base])
    n = dict.fromkeys(CALLS, 0)
    for r in rows(p):
        zero = int(r["cross_zero"].split("/")[0])
        c = call(float(r["flank_med"]), float(r["cross_med"]), zero, both)
        n[c] += 1
        jbody.append([short(g), r["window"], r["flank_med"], r["cross_min"], r["cross_med"], r["insert_med"],
                      f"{float(r['cross_med']) / both:.2f}", f"{float(r['insert_med']) / both:.1f}", c])
    cbody.append([short(g), sum(n.values())] + [n[c] for c in CALLS])
# negative control (negctl.sh): made-up junctions, nuclear sequence joined to organelle sequence
nbody = []
for g in genomes:
    p = os.path.join(root, g, "negctl.tsv")
    if not os.path.exists(p):
        continue
    neg = rows(p)
    zeros = [int(r["cross_zero"].split("/")[0]) for r in neg]
    meds = sorted(float(r["cross_med"]) for r in neg)
    nbody.append([short(g), len(neg), sum(z > 0 for z in zeros), sum(z >= 15 for z in zeros),
                  f"{meds[len(meds) // 2]:g}", f"{max(meds):g}"])
write("negctl.tsv", ["genome", "made_up_junctions", "with_missing_kmers", "half_or_more_missing",
                     "median_cross_med", "max_cross_med"], nbody)
write("depth.tsv", ["genome", "hist_peaks", "genomescope_kmercov", "both_haplotypes_depth", "random_window_median"],
      dbody)
write("junctions.tsv", ["genome", "window", "flank_med", "cross_min", "cross_med", "insert_med", "cross_x_both",
                        "insert_x_both", "call"], jbody)
write("junction_calls.tsv", ["genome", "windows"] + [c.replace(" ", "_") for c in CALLS], cbody)
