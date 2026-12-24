#!/usr/bin/env python3
"""Builds and checks the cyclic S(2,9,433), S(2,9,937) and S(2,9,1009) used in the paper (Sections 5.3 and 6.1).

For q = 433, 937 and 1009 (primes, q = 1 mod 72), g is a primitive root (g = 5 for 433 and 937, g = 11 for 1009)
and B is an evenly distributed set from the SageMath designs database: its 72 differences meet every coset of E = <g^36> (the subgroup of index 36)
exactly twice. The base blocks are x^j * B with x = g^36 and 0 <= j < (q-1)/72. The script checks that B is
evenly distributed, that the base blocks form a (Z_q, 9, 1) difference family, develops them and checks that
every pair of points lies in exactly one block. For q = 433 it also compares the six base blocks with the ones
printed in the paper. It writes the base blocks to S-2-9-q-checkdf.txt, the input format of checkdf.py.
Plain Python 3, no packages."""
import hashlib
from itertools import combinations

DATA = {433: (5, [0, 1, 5, 57, 110, 145, 248, 267, 347]), 937: (5, [0, 1, 5, 265, 328, 587, 773, 828, 866]),
        1009: (11, [0, 1, 11, 251, 944, 497, 700, 99, 545])}
PRINTED_433 = [[0, 1, 5, 57, 110, 145, 248, 267, 347], [0, 64, 112, 125, 184, 187, 201, 284, 320],
               [0, 85, 129, 199, 206, 240, 277, 307, 423], [0, 29, 163, 179, 194, 205, 226, 244, 408],
               [0, 28, 40, 124, 130, 132, 175, 198, 292], [0, 60, 69, 93, 115, 142, 221, 375, 395]]

for q, (g, B) in DATA.items():
    assert all(q % d for d in range(2, int(q ** 0.5) + 1)) and q % 72 == 1
    ps = [p for p in range(2, q) if (q - 1) % p == 0 and all(p % d for d in range(2, p))]
    assert all(pow(g, (q - 1) // p, q) != 1 for p in ps), "g is not a primitive root"
    log = {pow(g, e, q): e for e in range(q - 1)}
    cosets = [0] * 36
    for a, b in combinations(B, 2):
        for d in ((a - b) % q, (b - a) % q):
            cosets[log[d] % 36] += 1
    assert cosets == [2] * 36, "not evenly distributed"
    x = pow(g, 36, q)
    fam = [sorted(pow(x, j, q) * b % q for b in B) for j in range((q - 1) // 72)]
    cnt = [0] * q
    for F in fam:
        for a in F:
            for b in F:
                if a != b:
                    cnt[(a - b) % q] += 1
    assert cnt[0] == 0 and all(c == 1 for c in cnt[1:]), "not a difference family"
    with open(f"S-2-9-{q}-checkdf.txt", "w", newline="\n") as f:
        f.write(f"BASE 9 Z{q} - cyclic || " + " ".join(",".join(map(str, F)) for F in fam) + "\n")
    blocks = sorted({tuple(sorted((a + t) % q for a in F)) for F in fam for t in range(q)})
    assert len(blocks) == q * (q - 1) // 72
    seen = bytearray(q * q)
    for blk in blocks:
        for a, b in combinations(blk, 2):
            assert not seen[a * q + b], "pair repeated"
            seen[a * q + b] = 1
    assert sum(seen) == q * (q - 1) // 2
    if q == 433:
        assert fam == PRINTED_433, "base blocks differ from the paper"
    txt = "\n".join(",".join("%04d" % a for a in blk) for blk in blocks) + "\n"
    print(f"q = {q}: B evenly distributed; x = {g}^36 = {x} (order {(q - 1) // 36}); {len(fam)} base blocks form a "
          f"(Z_{q},9,1) difference family; {len(blocks)} blocks, every pair once; SHA-256 of the block list "
          f"{hashlib.sha256(txt.encode()).hexdigest()}")
    for F in fam:
        print("   ", ",".join(map(str, F)))
