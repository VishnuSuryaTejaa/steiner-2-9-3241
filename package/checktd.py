"""Checks the transversal designs TD(10,54) and TD(10,90) used for the orders 4321 and 6913.

1. Rebuilds the OA(8100,10,90,2) (eight MOLS of order 90, that is a TD(10,90)) from the data printed in
   Section 11 of C. D. Rosin, Improved lower bounds for mutually orthogonal Latin squares (MOLS) at 33 orders,
   arXiv:2611.16299, and checks it.
2. Checks MOLS files in the format of Rosin's repository github.com/Constructive-Codes/MOLS (first line "n m",
   then m Latin squares of order n; lines that start with # are ignored), if any are named: mols_054_09.txt.gz
   (nine MOLS of order 54, so a TD(11,54) and hence a TD(10,54)) and mols_090_08.txt.gz (eight MOLS of order 90).

usage: python3 checktd.py [mols_054_09.txt.gz mols_090_08.txt.gz ...]   (.gz files are read as they are)

This program was written separately from Rosin's construction and checking programs.
"""
import gzip
import sys
from itertools import combinations

# ---- 1. Rosin, Section 11 ---------------------------------------------------------------------------------
# F = F_3[u]/(u^2+1) and K = F[v]/(v^2-(1+u)); the label a0+3a1+9b0+27b1 stands for a0+a1u+b0v+b1uv in K.
def dig(x): return [(x // 3 ** i) % 3 for i in range(4)]
def lab(d): return sum((d[i] % 3) * 3 ** i for i in range(4))
def fmul(a, c): return ((a[0] * c[0] - a[1] * c[1]) % 3, (a[0] * c[1] + a[1] * c[0]) % 3)   # u^2 = -1
def fadd(a, c): return ((a[0] + c[0]) % 3, (a[1] + c[1]) % 3)
def kadd(x, y):
    X, Y = dig(x), dig(y)
    return lab([X[i] + Y[i] for i in range(4)])
def kmul(x, y):
    X, Y = dig(x), dig(y)
    A, B, C, D = (X[0], X[1]), (X[2], X[3]), (Y[0], Y[1]), (Y[2], Y[3])
    r = fadd(fmul(A, C), fmul(fmul(B, D), (1, 1)))   # v^2 = 1+u
    s = fadd(fmul(A, D), fmul(B, C))
    return lab([r[0], r[1], s[0], s[1]])
def kpow(x, n):
    r = 1
    for _ in range(n):
        r = kmul(r, x)
    return r

ok = True
def check(name, cond):
    global ok
    print(name + ":", "PASS" if cond else "FAIL")
    ok = ok and bool(cond)

def is_oa(rows, k, n):
    """True if rows form an OA(n^2,k,n,2): every ordered pair of symbols once in every pair of columns."""
    if len(rows) != n * n or any(len(r) != k or min(r) < 0 or max(r) >= n for r in rows):
        return False
    return all(len({(r[i], r[j]) for r in rows}) == n * n for i, j in combinations(range(k), 2))

check("K is a field of order 81", all(sorted(kmul(x, y) for y in range(1, 81)) == list(range(1, 81))
                                      for x in range(1, 81)))
beta, alpha = 31, 62
check("alpha = -beta, beta has order 10, alpha has order 5",
      kadd(alpha, beta) == 0
      and kpow(beta, 10) == 1 and all(kpow(beta, i) != 1 for i in range(1, 10))
      and kpow(alpha, 5) == 1 and all(kpow(alpha, i) != 1 for i in range(1, 5)))
W = [0, 1, 2, 9, 10, 11, 18, 19, 20]           # the plane <1,v> over F_3, in the order printed
z = [None, 54, 59, 47, 51, 0, 69, 13, 4, 40]   # z_1..z_9 as printed (z_0 is not used)
base = [[kmul(w, kpow(beta, c)) for c in range(10)] for w in W]                 # the 9 full rows B_w
for h, w in enumerate(W):                                                       # the 90 rows R_{w,t}
    for t in range(10):
        base.append([81 + h if c == t else
                     kmul(kpow(alpha, t), kadd(kmul(w, kpow(beta, (c - t) % 10)), z[(c - t) % 10]))
                     for c in range(10)])
rows = [[e if e >= 81 else kadd(e, x) for e in r] for x in range(81) for r in base]   # develop over K
rows += [[81 + x, 81 + y] + [81 + kadd(x, kmul(a, y)) for a in range(1, 9)]          # fill the hole
         for x in range(9) for y in range(9)]
check("Rosin, Section 11: the %d rows form an OA(8100,10,90,2), so 8 MOLS of order 90 and a TD(10,90)"
      % len(rows), is_oa(rows, 10, 90))

# ---- 2. MOLS files ----------------------------------------------------------------------------------------
def read_mols(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        nums = [int(t) for line in f if not line.lstrip().startswith("#")
                for t in line.replace(",", " ").split()]
    n, m, vals = nums[0], nums[1], nums[2:]
    if len(vals) != m * n * n:
        raise SystemExit("%s: %d entries, expected %d" % (path, len(vals), m * n * n))
    return n, m, [[vals[s * n * n + i * n: s * n * n + (i + 1) * n] for i in range(n)] for s in range(m)]

for path in sys.argv[1:]:
    n, m, L = read_mols(path)
    rows = [[i, j] + [L[s][i][j] for s in range(m)] for i in range(n) for j in range(n)]
    check("%s: %d MOLS of order %d, an OA(%d,%d,%d,2), so a TD(%d,%d)" % (path, m, n, n * n, m + 2, n, m + 2, n),
          is_oa(rows, m + 2, n))

print("ALL PASS" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
