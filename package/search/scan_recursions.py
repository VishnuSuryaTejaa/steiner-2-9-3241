"""Scan of two standard recursions over the orders still undecided for block size 9 (Section 6.1 of the paper).

For every order v of Table 3 of the paper it lists each way of writing v as
  T9(Q,A,w) = 8(9Q+A)+w, 0 <= A <= Q, w in {1,9}   (Lemma 3 for A >= 1, master TD(10,Q);
                                                     for A = 0 the master is a TD(9,Q))
  D(q)      = 80(q-1)+w, w in {1,9}                 (Kovaľ-Hetman, Lemma 4; master TD(10,q))
in which every filler (8Q+w, 8A+w for A >= 1, or 8(q-1)+w) is an admissible order (1 or 9 mod 72)
that is not itself in Table 3. Such an order would follow from the recursion as soon as the master exists.
It then prints the set of masters needed and marks those for which the MOLS bound N(n) is large enough
(N(n) >= 8 for a TD(10,n), N(n) >= 7 for a TD(9,n)) according to the table KNOWN below.

The routes do not depend on the MOLS bounds; only the last column does. For a prime power n the bound is
n - 1. Every master that occurs has n prime power or n in KNOWN, and KNOWN holds the best lower bounds for
N(n) known to us in December 2026: the MOLS table of Miller, Abel, Valkov and Fraser, Symmetry 16 (2024) 1678,
which already includes the bounds of Abel, Janiszczak and Staszewski (Des. Codes Cryptogr. 93 (2025)
3565-3573); the later improvements of Rosin (arXiv:2611.16299) do not change it for these n. For n = 10 a TD(10,10) cannot exist: 8 MOLS of order 10 would
complete to an affine plane of order 10, and there is none
(Lam, Thiel and Swiercz, Canad. J. Math. 41 (1989) 1117-1123). Edit KNOWN to rerun the scan with other bounds.

usage: python3 scan_recursions.py
"""
OPEN = [145, 153, 217, 225, 297, 361, 505, 793, 865, 945, 1017, 1081, 1305, 1441, 1513, 1585, 1593, 1665, 1729,
        1809, 1881, 1945, 1953, 2233, 2241, 2305, 2385, 2449, 2457, 2737, 2745, 2889, 3025, 3097, 3105, 3385,
        3393, 3601, 3745, 3753, 4033, 4401, 4465, 4473, 4833, 6625, 6705, 7345, 7425, 9505, 10017, 12529, 14473,
        14553, 14625, 14689, 15049]
assert len(OPEN) == 57
OPENSET = set(OPEN)

def admissible(v): return v % 72 in (1, 9)
def known(v): return v == 9 or (v > 9 and admissible(v) and v not in OPENSET)   # S(2,9,9) is a single block

def is_prime_power(n):
    if n < 2: return False
    p = next(d for d in range(2, n + 1) if n % d == 0)
    while n % p == 0: n //= p
    return n == 1

# Lower bounds for N(n), the number of MOLS of order n, for the n that are not prime powers and occur below
# (sources in the docstring); an n that is missing here counts as unknown (bound 0) and is reported.
KNOWN = {10: 2, 46: 4, 55: 6, 56: 7, 91: 7, 126: 6, 161: 7, 170: 6, 190: 6}

MISSING = set()
def N(n):
    if is_prime_power(n): return n - 1
    if n not in KNOWN: MISSING.add(n)
    return KNOWN.get(n, 0)

routes = {}
for v in OPEN:
    r = []
    for w in (1, 9):
        if (v - w) % 8: continue
        m = (v - w) // 8                       # = 9Q + A
        for Q in range(1, m // 9 + 1):
            A = m - 9 * Q
            if A < 0 or A > Q: continue
            if not known(8 * Q + w): continue
            if A >= 1 and not known(8 * A + w): continue
            r.append(("TD(10,%d)" % Q if A >= 1 else "TD(9,%d)" % Q, "T9(%d,%d,%d)" % (Q, A, w),
                      (8 * Q + w,) + ((8 * A + w,) if A >= 1 else ())))
        if (v - w) % 80 == 0:
            q = (v - w) // 80 + 1
            if known(8 * (q - 1) + w):
                r.append(("TD(10,%d)" % q, "D(%d), w=%d" % (q, w), (8 * (q - 1) + w,)))
    routes[v] = r

def master_ok(m):
    k, n = m[3:-1].split(",")
    return N(int(n)) >= int(k) - 2

needed = {}
for v in OPEN:
    for m, name, fillers in routes[v]:
        needed.setdefault(m, []).append((v, name, fillers))
print("orders of Table 3 with at least one route:", sum(1 for v in OPEN if routes[v]), "of", len(OPEN))
for m in sorted(needed, key=lambda s: (int(s.split(",")[1][:-1]), s)):
    n = int(m.split(",")[1][:-1])
    print("%-11s N(%d) >= %-3d %s  routes: %s" % (m, n, N(n), "AVAILABLE" if master_ok(m) else "not known",
          "; ".join("%d = %s, fillers %s" % (v, name, ",".join(map(str, f))) for v, name, f in needed[m])))
settled = sorted({v for m in needed if master_ok(m) for v, _, _ in needed[m]})
print("orders of Table 3 that follow from a known master:", settled if settled else "none")
if MISSING: print("WARNING: no bound in KNOWN for N(n), n =", sorted(MISSING))
