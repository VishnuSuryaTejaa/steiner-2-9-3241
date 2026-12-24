#!/usr/bin/env python3
"""Stand-alone check that a block list is a Steiner system S(2,k,v).

usage: python3 verify_blocklist.py FILE
FILE: one block per line, point labels 0..v-1 separated by commas.
Checks: every block has k distinct labels, and every pair of distinct points lies in exactly one block.
Needs only Python 3 and numpy. Prints PASS or FAIL with counts and the SHA-256 of the file."""
import sys, hashlib, itertools
import numpy as np

raw = open(sys.argv[1], "rb").read()
rows = [list(map(int, line.split(","))) for line in raw.decode().split() if line.strip()]
k = len(rows[0]); B = np.array(rows, dtype=np.int64)
v = int(B.max()) + 1
ok = all(len(r) == k for r in rows) and all(len(set(r)) == k for r in rows) and int(B.min()) == 0
need = v * (v - 1) // (k * (k - 1))
cnt = np.zeros(v * v, dtype=np.uint8)
for i, j in itertools.combinations(range(k), 2):
    lo = np.minimum(B[:, i], B[:, j]); hi = np.maximum(B[:, i], B[:, j])
    np.add.at(cnt, lo * v + hi, 1)
cnt = cnt.reshape(v, v)
upper = np.triu(np.ones((v, v), dtype=bool), 1)
pairs_ok = bool((cnt[upper] == 1).all()) and not cnt[~upper].any()
print("file:", sys.argv[1]); print("SHA-256:", hashlib.sha256(raw).hexdigest())
print("v =", v, " k =", k, " blocks =", len(rows), " expected v(v-1)/(k(k-1)) =", need)
print("PASS" if ok and pairs_ok and len(rows) == need else "FAIL")
