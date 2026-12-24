#!/usr/bin/env python3
"""Builds the cyclic S(2,9,3241) from the seven starters in S-2-9-3241-starters.txt.

The base blocks are 163^j * Ci mod 3241 (0 <= j < 21). The script checks that they are 45 blocks forming a
(Z_3241, 9, 1) difference family, writes S-2-9-3241-base.txt (the 45 base blocks) and S-2-9-3241.txt (the
145845 translates: labels zero-padded to 4 digits, comma-separated, sorted) and prints the SHA-256 of the block
list. Plain Python 3, no packages. Check the block list independently with verify_blocklist.py."""
import hashlib
n, m = 3241, 163
C = [tuple(map(int, line.split(","))) for line in open("S-2-9-3241-starters.txt") if line[0].isdigit()]
assert len(C) == 7 and all(len(set(B)) == 9 for B in C)
assert pow(m, 21, n) == 1 and pow(m, 3, n) != 1 and pow(m, 7, n) != 1          # 163 has order 21
assert pow(m, 3, n) == 771 and pow(m, 7, n) == 947
assert {771 * x % n for x in C[0]} == set(C[0])                                 # C1 is fixed by 771
assert all({947 * x % n for x in B} == set(B) for B in C[1:])                   # C2..C7 are fixed by 947
fam = sorted({tuple(sorted(pow(m, j, n) * x % n for x in B)) for B in C for j in range(21)})
assert len(fam) == 45
cnt = [0] * n
for B in fam:
    for x in B:
        for y in B:
            if x != y:
                cnt[(x - y) % n] += 1
assert cnt[0] == 0 and all(c == 1 for c in cnt[1:]), "not a difference family"
open("S-2-9-3241-base.txt", "w").write("\n".join(",".join(map(str, B)) for B in fam) + "\n")
blocks = sorted({tuple(sorted((x + t) % n for x in B)) for B in fam for t in range(n)})
assert len(blocks) == n * (n - 1) // 72
txt = "\n".join(",".join("%04d" % x for x in B) for B in blocks) + "\n"
open("S-2-9-3241.txt", "w").write(txt)
print("difference family: ok; base blocks:", len(fam), "; blocks:", len(blocks),
      "; SHA-256:", hashlib.sha256(txt.encode()).hexdigest())
