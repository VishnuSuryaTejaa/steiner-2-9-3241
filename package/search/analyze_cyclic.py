#!/usr/bin/env python3
"""Analyse a km5 solution over G = Z_p x Z_q (no hole): multiplier group, starters, difference check.
usage: python3 analyze_cyclic.py LOGFILE   (uses the last BASE line; point code = q*a + x)"""
import sys, itertools
lines = open(sys.argv[1]).read().splitlines()
base_line = [l for l in lines if l.startswith("BASE ")][-1]
head, body = base_line.split("||")
_, k, qs, hole, gens = head.split()
k = int(k); qs = [int(t) for t in qs.split(",")]
assert hole == "-" and len(qs) == 2
p, q = qs
B = [frozenset((c // q, c % q) for c in map(int, b.split(","))) for b in body.split()]
fam = set(B)
print("spec:", head.strip(), "| base blocks:", len(B), "distinct:", len(fam), "| expected:", (p * q - 1) // (k * (k - 1)))
mul = lambda m, S: frozenset(((m[0] * a) % p, (m[1] * x) % q) for (a, x) in S)
M = [(u, w) for u in range(1, p) for w in range(1, q) if all(mul((u, w), b) in fam for b in B)]
def order(m):
    t, c = 1, m
    while c != (1, 1): c = ((c[0] * m[0]) % p, (c[1] * m[1]) % q); t += 1
    return t
cyc = [m for m in M if order(m) == len(M)]
print("multiplier group order:", len(M), "| cyclic:", bool(cyc), "| generators (first 8):", cyc[:8])
g = cyc[0]
seen, starters = set(), []
for b in B:
    if b in seen: continue
    orb, c = {b}, mul(g, b)
    while c not in orb: orb.add(c); c = mul(g, c)
    seen |= orb
    stab = [m for m in M if mul(m, b) == b]
    starters.append((sorted(b), len(orb), len(stab)))
starters.sort(key=lambda t: (-t[2], t[0]))
for s, n, st in starters: print("orbit %2d, stabiliser %2d:" % (n, st), " ".join("(%d,%d)" % t for t in s))
cnt = {}
for b in B:
    for (a1, x1), (a2, x2) in itertools.permutations(b, 2):
        d = ((a1 - a2) % p, (x1 - x2) % q); cnt[d] = cnt.get(d, 0) + 1
ok = len(cnt) == p * q - 1 and (0, 0) not in cnt and all(c == 1 for c in cnt.values())
print("difference check: every nonzero element of Z_%d x Z_%d exactly once: %s" % (p, q, ok))
