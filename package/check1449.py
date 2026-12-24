#!/usr/bin/env python3
"""Independent check of the S(2,9,1449) construction.
usage: python3 check1449.py [S-2-9-1449.txt]   (compares with the file; writes it if it does not exist)

Points: (a, z, x) with a in GF(4) = {0,1,2,3} (addition is XOR), z in Z2, x in Z181,
plus one point at infinity.  Encoding: p = 362*a + 181*z + x, infinity = 1448.
Blocks: the 4 starter blocks below, each multiplied in the Z181 coordinate by the five
fifth roots of unity mod 181 (20 base blocks), every base block translated by all
1448 group elements, plus the 181 blocks GF(4) x Z2 x {x} together with infinity.
"""
import hashlib, itertools, sys
import numpy as np

Q = 181
STARTERS = [
    [(0,1,26),(0,1,174),(0,1,162),(1,0,105),(2,0,104),(3,0,153),(1,0,170),(2,0,177),(3,0,15)],
    [(1,0,43),(2,0,65),(3,0,73),(1,0,102),(2,0,70),(3,0,9),(1,1,72),(2,1,92),(3,1,17)],
    [(1,1,110),(2,1,40),(3,1,31),(0,0,45),(0,0,148),(0,0,169),(1,0,133),(2,0,180),(3,0,49)],
    [(0,1,13),(0,1,87),(0,1,81),(0,0,67),(0,0,156),(0,0,139),(1,0,20),(2,0,106),(3,0,55)],
]
V = 8 * Q + 1
INF = V - 1
ROOTS5 = sorted(r for r in range(1, Q) if pow(r, 5, Q) == 1)
assert len(ROOTS5) == 5, ROOTS5

def enc(a, z, x):
    return 2 * Q * a + Q * z + (x % Q)

# 1. Relative difference family check: the 20 base blocks must give every element of
#    G minus the subgroup H = GF(4) x Z2 x {0} exactly once as a difference.
base = [[(a, z, (nu * x) % Q) for (a, z, x) in B] for B in STARTERS for nu in ROOTS5]
diff = np.zeros((4, 2, Q), dtype=np.int32)
for B in base:
    for (p, r) in itertools.permutations(B, 2):
        diff[p[0] ^ r[0], p[1] ^ r[1], (p[2] - r[2]) % Q] += 1
in_H = diff[:, :, 0]
outside = diff[:, :, 1:]
print("base blocks:", len(base), "fifth roots of unity mod 181:", ROOTS5)
print("difference check: all elements outside H exactly once:", bool((outside == 1).all()),
      "| none inside H:", bool((in_H == 0).all()))

# 2. Develop the full design and check every pair of points lies in exactly one block.
blocks = []
for B in base:
    for al in range(4):
        for ze in range(2):
            for t in range(Q):
                blocks.append(tuple(sorted(enc(a ^ al, z ^ ze, x + t) for (a, z, x) in B)))
for t in range(Q):
    blocks.append(tuple(sorted([enc(a, z, t) for a in range(4) for z in range(2)] + [INF])))
expected = V * (V - 1) // 72
print("points:", V, "blocks:", len(blocks), "expected b = v(v-1)/72 =", expected)
assert all(len(set(b)) == 9 for b in blocks)
cnt = np.zeros((V, V), dtype=np.int16)
arr = np.array(blocks, dtype=np.int64)
for i, j in itertools.combinations(range(9), 2):
    np.add.at(cnt, (arr[:, i], arr[:, j]), 1)
    np.add.at(cnt, (arr[:, j], arr[:, i]), 1)
off = ~np.eye(V, dtype=bool)
print("pair check: every pair of distinct points in exactly one block:", bool((cnt[off] == 1).all()),
      "| min", int(cnt[off].min()), "max", int(cnt[off].max()))
print("distinct blocks:", len(set(blocks)))

canon = "\n".join(",".join("%04d" % p for p in b) for b in sorted(blocks)) + "\n"
print("SHA-256 of the rebuilt block list (labels zero-padded to 4 digits, sorted, one block per line):",
      hashlib.sha256(canon.encode()).hexdigest())

# 3. Compare with the block list file, if one is named; if the named file does not exist, write it.
if len(sys.argv) > 1:
    import os
    if not os.path.exists(sys.argv[1]):
        open(sys.argv[1], "w").write(canon)
        print("wrote", sys.argv[1])
    raw = open(sys.argv[1], "rb").read()
    print("file SHA-256:", hashlib.sha256(raw).hexdigest(), "| identical to the rebuilt list:", raw == canon.encode())
    fb = set(tuple(sorted(int(t) for t in line.split(","))) for line in raw.decode().split() if line.strip())
    print("file blocks:", len(fb), "| same block set as rebuilt design:", fb == set(blocks))
