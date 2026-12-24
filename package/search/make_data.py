#!/usr/bin/env python3
"""Writes the data files for the paper from a BASE line (km5 format) or the 1449 starters.
usage: python3 make_data.py LOGFILE_WITH_BASE_LINE OUTPREFIX
Output: OUTPREFIX-blocks.txt  (all blocks, labels zero-padded to the width of v-1, sorted; the format of
        Khoruzhii's and Kovaľ-Hetman's datasets) and OUTPREFIX-base.txt (the base blocks, one per line)."""
import sys, hashlib, itertools
import numpy as np
sys.argv = sys.argv  # same parsing as checkdf.py
src = open(sys.argv[1]).read().splitlines()
line = [l for l in src if l.startswith("BASE ")][-1]
head, body = line.split("||"); _, k, qs, hole, gens = head.split()
k = int(k); qs = [int(t) for t in qs.split(",")]; hole = [] if hole == "-" else [int(t) for t in hole.split(",")]
base = [[int(t) for t in b.split(",")] for b in body.split()]
r = len(qs); st = [1] * r
for i in range(r - 2, -1, -1): st[i] = st[i + 1] * qs[i + 1]
n = st[0] * qs[0]
def pp(q):
    p = 2
    while q % p: p += 1
    a, t = 0, q
    while t > 1: t //= p; a += 1
    return p, a
pa = [pp(q) for q in qs]
def dig(x):
    out = []
    for i in range(r):
        c = x // st[i] % qs[i]; p, a = pa[i]
        for _ in range(a): out.append(c % p); c //= p
    return out
mods = np.array([p for (p, a) in pa for _ in range(a)]); W = np.array([st[i] * pa[i][0] ** j for i in range(r) for j in range(pa[i][1])])
D = np.array([dig(x) for x in range(n)])
def dev(pts): return (((D[np.array(pts)][None] + D[:, None]) % mods) * W).sum(axis=2)
blocks = [tuple(sorted(row)) for b in base for row in dev(b).tolist()]
Hp = []
if hole:
    comp = np.array([[x // st[i] % qs[i] for i in range(r)] for x in range(n)])
    Hp = np.nonzero(np.all(comp[:, [i for i in range(r) if i not in hole]] == 0, axis=1))[0]
    blocks += sorted({tuple(sorted(row)) for row in dev(list(Hp)).tolist()})
    blocks = [b if len(b) == k else tuple(sorted(b + (n,))) for b in blocks]
v = n + (1 if hole and len(Hp) == k - 1 else 0); wdt = len(str(v - 1))
blocks = sorted(set(blocks))
assert len(blocks) == v * (v - 1) // (k * (k - 1)), len(blocks)
txt = "\n".join(",".join(str(p).zfill(wdt) for p in b) for b in blocks) + "\n"
open(sys.argv[2] + "-blocks.txt", "w").write(txt)
open(sys.argv[2] + "-base.txt", "w").write("\n".join(",".join(map(str, b)) for b in base) + "\n")
print(sys.argv[2] + "-blocks.txt", len(blocks), "blocks; SHA-256", hashlib.sha256(txt.encode()).hexdigest())
