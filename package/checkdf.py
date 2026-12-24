#!/usr/bin/env python3
"""Independent check of a design given by base blocks over a direct product of groups.
usage: python3 checkdf.py BASEFILE
Reads the last line 'BASE k <q1,q2,..> <hole> <tag> || b1 b2 ...' of BASEFILE. The group is the direct
product of components: a number q stands for the additive group of GF(q) (q a prime power), Zn for the
cyclic group of order n. Each b is a comma list of point codes x = sum_i st[i]*c_i (mixed radix,
st[i] = product of the orders of the components after i); an element c_i of GF(q_i) is written in base p_i
digits, an element of Zn as a residue. Only ADDITION is used here (digit-wise mod p, or mod n),
so this check does not depend on the multiplication used by the search or construction programs.
The design: all translates of all base blocks by the group G; if a hole H is given, also one block per
coset H + g: the coset with a point at infinity added if |H| = k-1, the coset itself if |H| = k."""
import sys, itertools, hashlib
import numpy as np

def factor_pp(q):
    p = 2
    while q % p: p += 1
    a, t = 0, q
    while t > 1:
        assert t % p == 0, "not a prime power"; t //= p; a += 1
    return p, a

line = [l for l in open(sys.argv[1]) if l.startswith("BASE ")][-1]
head, body = line.split("||")
_, k, comps, hole, gens = head.split()
k = int(k); comps = comps.split(",")
qs = [int(t[1:]) if t.startswith("Z") else int(t) for t in comps]
hole = [] if hole == "-" else [int(t) for t in hole.split(",")]
base = [[int(t) for t in b.split(",")] for b in body.split()]
r = len(qs); st = [1] * r
for i in range(r - 2, -1, -1): st[i] = st[i + 1] * qs[i + 1]
n = st[0] * qs[0]
pa = [(int(t[1:]), 1) if t.startswith("Z") else factor_pp(int(t)) for t in comps]

# coordinates of every group element as a vector of base-p digits per component
def digits(x):
    out = []
    for i in range(r):
        c = x // st[i] % qs[i]; p, a = pa[i]
        for _ in range(a): out.append(c % p); c //= p
    return out
mods = [p for (p, a) in pa for _ in range(a)]
D = np.array([digits(x) for x in range(n)], dtype=np.int64)          # n x m
mods = np.array(mods, dtype=np.int64)
weights = []
for i in range(r):
    p, a = pa[i]
    for j in range(a): weights.append(st[i] * p ** j)
weights = np.array(weights, dtype=np.int64)
def add_all(pts):
    """translates of the point list by every group element -> array (n, len(pts))"""
    P = D[np.array(pts)]                                              # len x m
    S = (P[None, :, :] + D[:, None, :]) % mods                        # n x len x m
    return (S * weights).sum(axis=2)

blocks = []
for b in base:
    assert len(b) == k and len(set(b)) == k
    blocks.append(add_all(b))
comp = np.array([[x // st[i] % qs[i] for i in range(r)] for x in range(n)])
free_axes = [i for i in range(r) if i not in hole]
inH = np.all(comp[:, free_axes] == 0, axis=1) if hole else np.zeros(n, dtype=bool)
Hpts = np.nonzero(inH)[0]
with_inf = bool(hole) and len(Hpts) == k - 1        # hole of size k-1: add a point at infinity; size k: the cosets are blocks
v = n + (1 if with_inf else 0)
allb = np.concatenate(blocks, axis=0)
extra = []
if hole:
    assert len(Hpts) in (k - 1, k), ("hole size", len(Hpts))
    T = add_all(list(Hpts))                                           # n x |H|, each coset repeated |H| times
    cos = {tuple(sorted(row)) for row in T.tolist()}
    extra = [list(c) + ([n] if with_inf else []) for c in sorted(cos)]
    allb = np.concatenate([allb, np.array(extra, dtype=np.int64)], axis=0)
print("v =", v, "| base blocks:", len(base), "| total blocks:", len(allb), "| expected v(v-1)/(k(k-1)) =", v * (v - 1) // (k * (k - 1)))
cnt = np.zeros(v * v, dtype=np.int32)
for i, j in itertools.combinations(range(k), 2):
    np.add.at(cnt, allb[:, i] * v + allb[:, j], 1)
    np.add.at(cnt, allb[:, j] * v + allb[:, i], 1)
cnt = cnt.reshape(v, v); off = ~np.eye(v, dtype=bool)
ok = bool((cnt[off] == 1).all())
print("every pair of distinct points in exactly one block:", ok, "| min", int(cnt[off].min()), "max", int(cnt[off].max()))
wdt = len(str(v - 1))
canon = "\n".join(",".join(str(p).zfill(wdt) for p in b) for b in sorted(tuple(sorted(x)) for x in allb.tolist())) + "\n"
print("SHA-256 of the block list (labels = point codes, zero-padded, sorted):", hashlib.sha256(canon.encode()).hexdigest())
print("PASS" if ok and len(allb) == v * (v - 1) // (k * (k - 1)) else "FAIL")
