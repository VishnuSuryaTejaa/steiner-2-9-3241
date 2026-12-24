#!/usr/bin/env python3
r"""Search for point-regular S(2,9,9q) over F_q x L, L = F_3^2, of Kovaľ-Hetman Lemma 6 shape.

Starter S = {(0,00)} u {(+-a_i, h_i) : i = 1..4} with h_1..h_4 distinct nonzero elements of L
and a_1 = 1 (no loss: scaling).  The base blocks are r*S (r multiplies the F_q-coordinate) for r in
R, where M = R u -R = {g^e : e mod n in T}; n divides (q-1)/2, |T| = n/4, 0 in T.  The family is a
relative difference family (all of (F_q\{0}) x L once) iff, for each of the five classes
{00}, {+-h} of L, the four x-values D_h (up to sign) have logarithms mod n forming a complement of
T in Z_n.  Adding the q fibres {x} x L as blocks then gives an S(2,9,9q).

usage: python3 search9q.py q [--build] [--n16]      (q a prime, or 169 = 13^2)
"""
import sys
from itertools import combinations, product
import numpy as np


def field(q):
    if q == 169:
        p, r = 13, 2
    else:
        p, r = q, None
    a = np.arange(q) % p
    b = np.arange(q) // p
    A, B = np.meshgrid(a, a, indexing="ij")
    C, D = np.meshgrid(b, b, indexing="ij")
    add = (A + B) % p + p * ((C + D) % p)
    sub = (A - B) % p + p * ((C - D) % p)
    if r is None:
        mul = (A * B) % p
    else:
        mul = (A * B + r * C * D) % p + p * ((A * D + C * B) % p)
    for g in range(2, q):
        x, seen = 1, []
        for _ in range(q - 1):
            seen.append(x)
            x = int(mul[x, g])
        if len(set(seen)) == q - 1:
            break
    log = np.full(q, -1)
    exp = np.array(seen)
    log[exp] = np.arange(q - 1)
    return add, sub, mul, log, exp, g


L = [(i, j) for i in range(3) for j in range(3)]
LSTAR = [h for h in L if h != (0, 0)]


def neg(h):
    return ((-h[0]) % 3, (-h[1]) % 3)


def dif(h, k):
    return ((h[0] - k[0]) % 3, (h[1] - k[1]) % 3)


REPS = []
for h in LSTAR:
    if neg(h) not in REPS:
        REPS.append(h)                       # one of each pair {h, -h}


def valid_shapes():
    out = []
    for H in combinations(LSTAR, 4):
        ok = True
        for h in LSTAR:
            c = 2 * (h in H) + 2 * (neg(h) in H)
            c += 4 * sum(1 for i in range(4) for j in range(4) if i != j and dif(H[i], H[j]) == h)
            if c != 8:
                ok = False
                break
        if ok:
            out.append(H)
    return out


def class_terms(H):
    """For each class, list of terms (i, j, sign): value a_i (j None) or a_i + sign*a_j."""
    cls = {(0, 0): [("dbl", i) for i in range(4)]}
    for h in REPS:
        t = []
        for i in range(4):
            if H[i] == h or H[i] == neg(h):
                t.append(("one", i))
        for i in range(4):
            for j in range(4):
                if i != j and dif(H[i], H[j]) == h:
                    t += [("sub", i, j), ("add", i, j)]
        assert len(t) == 4, (H, h, t)
        cls[h] = t
    return cls


def tables(n, T):
    """ok[code] for sorted 4-tuples of residues mod n whose sums with T cover Z_n."""
    ok = np.zeros(n ** 4, dtype=bool)
    for r in product(range(n), repeat=4):
        if list(r) != sorted(r):
            continue
        s = {(x + t) % n for x in r for t in T}
        if len(s) == n:
            ok[r[0] + n * r[1] + n * n * r[2] + n ** 3 * r[3]] = True
    return ok


def search(q, H, n, T, add, sub, mul, log, limit=10 ** 9):
    cls = class_terms(H)
    ok = tables(n, T)
    two = 2
    lgn = np.where(log >= 0, log % n, 255)
    units = np.arange(1, q)
    A3, A4 = np.meshgrid(units, units, indexing="ij")
    A3, A4 = A3.ravel(), A4.ravel()
    sols = []
    for a2 in range(1, q):
        a = [np.full_like(A3, 1), np.full_like(A3, a2), A3, A4]
        good = np.ones(A3.shape, dtype=bool)
        for h, terms in cls.items():
            res = []
            for t in terms:
                if t[0] == "dbl":
                    val = mul[two, a[t[1]]]
                elif t[0] == "one":
                    val = a[t[1]]
                elif t[0] == "sub":
                    val = sub[a[t[1]], a[t[2]]]
                else:
                    val = add[a[t[1]], a[t[2]]]
                res.append(lgn[val])
            R = np.sort(np.stack(res), axis=0)
            bad = R[3] == 255; R = np.where(R == 255, 0, R)
            code = R[0] + n * R[1] + n * n * R[2] + n ** 3 * np.where(bad, 0, R[3])
            good &= ~bad & ok[code]
            if not good.any():
                break
        for idx in np.nonzero(good)[0]:
            sols.append((1, a2, int(A3[idx]), int(A4[idx])))
            if len(sols) >= limit:
                return sols
    return sols


def build_and_check(q, H, avals, n, T, add, sub, mul, log, exp):
    negx = [int(sub[0, x]) for x in range(q)]
    S = [(0, (0, 0))]
    for ai, hi in zip(avals, H):
        S += [(ai, hi), (negx[ai], hi)]
    R = [int(exp[e]) for e in range((q - 1) // 2) if e % n in T]
    assert len(R) == (q - 1) // 8
    fam = [[(int(mul[r, x]), h) for (x, h) in S] for r in R]
    seen = set()
    for blk in fam:
        for u in blk:
            for w in blk:
                if u != w:
                    d = (int(sub[u[0], w[0]]), dif(u[1], w[1]))
                    assert d[0] != 0 and d not in seen
                    seen.add(d)
    assert len(seen) == (q - 1) * 9
    v = 9 * q
    lab = lambda x, h: 9 * x + 3 * h[0] + h[1]
    blocks = set()
    for blk in fam:
        for t in range(q):
            for u in L:
                blocks.add(tuple(sorted(lab(int(add[x, t]), ((h[0] + u[0]) % 3, (h[1] + u[1]) % 3)) for x, h in blk)))
    for x in range(q):
        blocks.add(tuple(sorted(lab(x, h) for h in L)))
    assert len(blocks) == v * (v - 1) // 72
    cnt = np.zeros((v, v), dtype=np.uint8)
    for b in blocks:
        for i, j in combinations(b, 2):
            cnt[i, j] += 1
    assert (cnt[np.triu_indices(v, 1)] == 1).all()
    return fam, sorted(blocks)


def main():
    q = int(sys.argv[1])
    build = "--build" in sys.argv
    add, sub, mul, log, exp, g = field(q)
    shapes = valid_shapes()
    print(f"q = {q}, primitive element code {g}; {len(shapes)} admissible L-shapes")
    # The six shapes are the pairs of lines through 0 in F_3^2; GL(2,3) permutes them
    # 2-transitively and commutes with the multipliers, so one shape suffices.
    if "--allshapes" not in sys.argv:
        shapes = shapes[:1]
    nmax = 16 if "--n16" in sys.argv else 8
    ns = [n for n in (4, 8, 16) if n <= nmax and ((q - 1) // 2) % n == 0]
    total = 0
    for H in shapes:
        for n in ns:
            for rest in combinations(range(1, n), n // 4 - 1):
                T = (0,) + rest
                sols = search(q, H, n, T, add, sub, mul, log, limit=50)
                total += len(sols)
                if sols:
                    print("FOUND", "H =", ["%d%d" % h for h in H], "n =", n, "T =", T,
                          "count>=", len(sols), "first a =", sols[0])
                    if build:
                        fam, blocks = build_and_check(q, H, sols[0][:4], n, T, add, sub, mul, log, exp)
                        print("BUILT and CHECKED S(2,9,%d): %d blocks, every pair once" % (9 * q, len(blocks)))
                        with open("S-2-9-%d-9q-starters.txt" % (9 * q), "w") as f:
                            f.write("# q=%d H=%s n=%d T=%s a=%s; points (x, h1h2), label 9x+3h1+h2\n"
                                    % (q, H, n, T, sols[0]))
                            for blk in fam:
                                f.write(" ".join("(%d,%d%d)" % (x, h[0], h[1]) for x, h in blk) + "\n")
                        with open("S-2-9-%d-blocks.txt" % (9 * q), "w") as f:
                            for b in blocks:
                                f.write(",".join("%04d" % p for p in b) + "\n")
                        return
    print("total solutions found:", total, "(n values tried: %s)" % ns)


if __name__ == "__main__":
    main()
