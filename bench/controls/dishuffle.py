#!/usr/bin/env python3
"""dishuffle.py IN.fa SEED > OUT.fa: shuffle each sequence keeping its length and its
dinucleotide counts (Altschul & Erickson 1985: a random Eulerian walk of the transition graph).
Bases are upper-cased first. The record names get a _shufSEED suffix."""
import sys, random
from collections import defaultdict

def records(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)

def dishuffle_walk(s, rng):
    edges = defaultdict(list)
    for a, b in zip(s, s[1:]):
        edges[a].append(b)
    last = s[-1]
    while True:
        lastedge = {v: rng.choice(out) for v, out in edges.items() if v != last and out}
        ok = True
        for v in lastedge:
            seen, u = set(), v
            while u != last:
                if u in seen or u not in lastedge:
                    ok = False
                    break
                seen.add(u)
                u = lastedge[u]
            if not ok:
                break
        if ok:
            break
    for v, out in edges.items():
        if v in lastedge:
            out.remove(lastedge[v])
            rng.shuffle(out)
            out.append(lastedge[v])
        else:
            rng.shuffle(out)
    walk, at, u = [s[0]], defaultdict(int), s[0]
    for _ in range(len(s) - 1):
        nxt = edges[u][at[u]]
        at[u] += 1
        walk.append(nxt)
        u = nxt
    return "".join(walk)

def dinucs(s):
    c = defaultdict(int)
    for a, b in zip(s, s[1:]):
        c[a + b] += 1
    return c

if __name__ == "__main__":
    path, seed = sys.argv[1], int(sys.argv[2])
    rng = random.Random(seed)
    for name, s in records(path):
        s = s.upper()
        t = dishuffle_walk(s, rng)
        assert len(t) == len(s) and dinucs(t) == dinucs(s) and t[0] == s[0] and t[-1] == s[-1]
        same = sum(a == b for a, b in zip(s, t)) / len(s)
        print(f"{name}\tlen={len(s)}\tsame_position_share={same:.3f}", file=sys.stderr)
        print(f">{name}_shuf{seed}")
        for i in range(0, len(t), 80):
            print(t[i:i + 80])
