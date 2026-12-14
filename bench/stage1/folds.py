"""Tables for the repeat-folding runs, from mmom's outputs.

    folds.py folds STAGE1 FOLDED > results/folds.tsv
        per genome and organelle: repeats found, bases folded, and the organelle's
        alignments (with any host) and bases (with the nucleus) without folding
        (STAGE1/NAME) and with it (FOLDED/NAME)
    folds.py engines ALIGN SEARCH LOGS > results/fold_engines.tsv
        the same runs with mmom's fold engine (ALIGN/NAME) and a blastn search of
        each organelle against itself (SEARCH/NAME), from one job per genome that
        ran both on one node (LOGS/mmom_eng_NAME.*.out)
    folds.py timing LOGS > results/timing_fold.tsv
        whole runs, from the jobs' logs (LOGS/mmom_fin_NAME.*.out and .err; NAME Ath_t4 is
        Arabidopsis on four threads)
"""

import glob
import re
import sys

NAMES = ["Arabidopsis_thaliana", "Daucus_carota", "Rhinanthus_minor", "Acer_pseudoplatanus", "Cygnus_olor"]


def table(path):
    with open(path) as f:
        rows = [line.rstrip("\n").split("\t") for line in f if not line.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def lengths(d):
    out = {}
    for r in table(f"{d}/compartments.tsv"):
        out[r["compartment"]] = out.get(r["compartment"], 0) + int(r["length"])
    return out


def summary(d):
    return {(r["host_comp"], r["other_comp"]): r for r in table(f"{d}/summary.tsv")}


def repeats(d, comp):
    return [r for r in table(f"{d}/repeats.tsv") if r["compartment"] == comp]


def folds(stage1, folded):
    cols = ["genome", "comp", "length", "repeats", "folded_bp", "folded_len", "largest_repeat",
            "alignments_stage1", "alignments_folded", "alt_places", "other_bp_stage1", "other_bp_folded"]
    print("\t".join(cols))
    for n in NAMES:
        a, b = f"{stage1}/{n}", f"{folded}/{n}"
        size, s1, s2 = lengths(b), summary(a), summary(b)
        for comp in [c for c in size if c != "nuclear"]:
            k = ("nuclear", comp)
            if k not in s2:
                continue
            reps = repeats(b, comp)
            folded_len = int(s2[k]["other_len"])
            largest = max((int(r["end"]) - int(r["start"]) for r in reps), default=0)
            # the organelle's alignments with every host (the nucleus; for the
            # plastid, the mitochondrion too); its bases, with the nucleus
            al1 = sum(int(r["alignments"]) for (h, o), r in s1.items() if o == comp)
            al2 = sum(int(r["alignments"]) for (h, o), r in s2.items() if o == comp)
            print("\t".join(map(str, [n, comp, size[comp], len(reps), size[comp] - folded_len, folded_len, largest,
                                      al1, al2, al1 - al2, s1[k]["other_bp"], s2[k]["other_bp"]])))


def times(logs, n):
    """Each engine's fold time and the run's system time, from its job's log."""
    out = {}
    for path in glob.glob(f"{logs}/mmom_eng_{n}.*.out"):
        for line in open(path):
            m = re.match(r"(align|search): mmom(?::| \[[\d:]+\]) organelle repeats: .*\(([\d.]+) s\)$", line.strip())
            if m:
                out.setdefault(m[1], {})["fold_s"] = m[2]
            m = re.match(r"(align|search): \w+ wall_s=([\d.]+) user_s=([\d.]+) sys_s=([\d.]+)", line.strip())
            if m:
                out.setdefault(m[1], {}).update(wall_s=m[2], sys_s=m[4])
    return out


def engines(align, search, logs):
    cols = ["genome", "comp", "repeats_align", "repeats_search", "same_ends", "bp_ge1k_align", "bp_ge1k_search",
            "nuc_alignments_align", "nuc_alignments_search", "nuc_other_bp_align", "nuc_other_bp_search",
            "fold_s_align", "fold_s_search", "run_sys_s_align", "run_sys_s_search"]
    print("\t".join(cols))
    key = lambda r: tuple(r[c] for c in ["seq", "start", "end", "copy_seq", "copy_start", "copy_end", "strand"])
    big = lambda rs: sum(int(r["end"]) - int(r["start"]) for r in rs if int(r["end"]) - int(r["start"]) >= 1000)
    for n in NAMES:
        a, s = f"{align}/{n}", f"{search}/{n}"
        sa, ss, t = summary(a), summary(s), times(logs, n)
        for comp in [c for c in lengths(a) if c != "nuclear"]:
            k = ("nuclear", comp)
            ra, rs = repeats(a, comp), repeats(s, comp)
            same = len({key(r) for r in ra} & {key(r) for r in rs})
            print("\t".join(map(str, [n, comp, len(ra), len(rs), same, big(ra), big(rs),
                                      sa[k]["alignments"], ss[k]["alignments"], sa[k]["other_bp"], ss[k]["other_bp"],
                                      t["align"]["fold_s"], t["search"]["fold_s"],
                                      t["align"]["sys_s"], t["search"]["sys_s"]])))


def timing(logs):
    print("\t".join(["genome", "threads", "wall_s", "cpu_s", "sys_s", "peak_gb", "fold_s", "node"]))
    rows = []
    for path in glob.glob(f"{logs}/mmom_fin_*.out"):
        name = re.match(r"mmom_fin_(.+)\.\d+\.out$", path.rsplit("/", 1)[1])[1]
        genome, threads = ("Arabidopsis_thaliana", 4) if name == "Ath_t4" else (name, 1)
        x = {}
        lines = open(path).read().splitlines() + open(path[: -len(".out")] + ".err").read().splitlines()
        for line in lines:
            line = line.strip()
            if m := re.match(r"node=(\S+)", line):
                x["node"] = m[1]
            if m := re.match(r"mmom(?::| \[[\d:]+\]) organelle repeats: .*\(([\d.]+) s\)$", line):
                x["fold_s"] = m[1]
            if m := re.match(r"wall_s=([\d.]+) user_s=([\d.]+) sys_s=([\d.]+) maxrss_kb=(\d+)", line):
                x.update(wall=m[1], user=m[2], sys=m[3], gb=f"{int(m[4]) / 1024**2:.2f}")
        rows.append([genome, threads, x["wall"], x["user"], x["sys"], x["gb"], x["fold_s"], x["node"]])
    for r in sorted(rows):
        print("\t".join(map(str, r)))


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "folds":
        folds(*sys.argv[2:])
    elif len(sys.argv) == 5 and sys.argv[1] == "engines":
        engines(*sys.argv[2:])
    elif len(sys.argv) == 3 and sys.argv[1] == "timing":
        timing(sys.argv[2])
    else:
        sys.exit(__doc__)
