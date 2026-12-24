#!/usr/bin/env python3
r"""Exhaustive search, with no assumption on the multipliers, for S(2,9,9q) of Kovaľ-Hetman Lemma 6 shape.

Points F_q x L, L = F_3^2.  Starter S = {(0,00)} u {(+-a_i, h_i) : i = 1..4}, with the L-shape
(h_1..h_4) = (01, 02, 10, 20) (GL(2,3) permutes the admissible shapes transitively and commutes with
the multipliers) and a_1 = 1 (scaling).  The family {rS : r in R}, |R| = (q-1)/8, plus the q fibres
{x} x L, is an S(2,9,9q) iff M = R u -R satisfies   D'_h (+) T' = Z_N   for the five classes h, where
N = (q-1)/2, T' = log(M) mod N (|T'| = N/4), and D'_h is the set of logarithms mod N of the four
x-values of class h (search9q.py, class_terms).  Translating T' is a symmetry, so 0 in T'.
Every (a_2, a_3, a_4) is tried, and for each an exact search decides whether ANY T' is a common
complement of the five D'_h.  No periodicity, subgroup or coset assumption is made.

usage: python3 brute9q.py q        (q = p or p^2, p an odd prime, q = 1 mod 8)
"""
import sys
import time
import importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("s9q", __file__.replace("brute9q.py", "search9q.py"))
s9q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s9q)


def field(q):
    """F_p, or F_{p^2} = F_p[s]/(s^2 - r) with element a + p*b standing for a + b*s."""
    p = next(d for d in range(2, q + 1) if q % d == 0)
    if p == q:
        r = None
    else:
        assert p * p == q, "q must be a prime or the square of a prime"
        squares = {(x * x) % p for x in range(1, p)}
        r = next(x for x in range(2, p) if x not in squares)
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
    log[np.array(seen)] = np.arange(q - 1)
    return add, sub, mul, log, g, p, r


def common_complement(masks, N):
    """masks: bitmasks (N bits) of the five D'_h.  Return a T' (0 in T', |T'| = N/4) with
    D'_h (+) T' = Z_N for every h, or None.  Exact cover: the smallest residue not yet covered
    for the first class must be covered by one of its four translates d + t."""
    full = (1 << N) - 1
    size = N // 4

    def rot(x, t):
        return ((x << t) | (x >> (N - t))) & full if t else x

    first = [d for d in range(N) if masks[0] >> d & 1]
    sol = [0]

    def rec(cov):
        if len(sol) == size:
            return True
        c0 = cov[0]
        z = ((~c0) & (c0 + 1)).bit_length() - 1
        for d in first:
            t = (z - d) % N
            new = []
            for m, c in zip(masks, cov):
                rm = rot(m, t)
                if rm & c:
                    break
                new.append(c | rm)
            else:
                sol.append(t)
                if rec(new):
                    return True
                sol.pop()
        return False

    return list(sol) if rec(list(masks)) else None


def period_order(T, N):
    return sum(1 for p in range(N) if {(t + p) % N for t in T} == set(T))


def main():
    q = int(sys.argv[1])
    assert q % 8 == 1
    t0 = time.time()
    add, sub, mul, log, g, p, r = field(q)
    N = (q - 1) // 2
    H = s9q.valid_shapes()[0]
    cls = s9q.class_terms(H)
    print(f"q = {q} (p = {p}, s^2 = {r}), primitive element code {g}, shape {['%d%d' % h for h in H]}, N = {N}")
    units = np.arange(1, q)
    A3, A4 = np.meshgrid(units, units, indexing="ij")
    A3, A4 = A3.ravel(), A4.ravel()
    lg = np.where(log >= 0, log % N, -1)
    tried = passed = 0
    sols = []
    for a2 in range(1, q):
        a = [np.full_like(A3, 1), np.full_like(A3, a2), A3, A4]
        Rs = []
        good = np.ones(A3.shape, dtype=bool)
        for h, terms in cls.items():
            res = []
            for t in terms:
                if t[0] == "dbl":
                    val = mul[2, a[t[1]]]
                elif t[0] == "one":
                    val = a[t[1]]
                elif t[0] == "sub":
                    val = sub[a[t[1]], a[t[2]]]
                else:
                    val = add[a[t[1]], a[t[2]]]
                res.append(lg[val])
            R = np.stack(res)
            good &= (R >= 0).all(axis=0)
            S = np.sort(R, axis=0)
            good &= (np.diff(S, axis=0) != 0).all(axis=0)
            Rs.append(R)
        tried += A3.size
        idx = np.nonzero(good)[0]
        passed += idx.size
        for i in idx:
            masks = []
            for R in Rs:
                m = 0
                for e in R[:, i]:
                    m |= 1 << int(e)
                masks.append(m)
            T = common_complement(masks, N)
            if T:
                sols.append(((1, a2, int(A3[i]), int(A4[i])), sorted(T)))
    print(f"candidates (a_2, a_3, a_4): {tried}; with five sets of four distinct nonzero logs: {passed}")
    print(f"solutions: {len(sols)}  ({time.time() - t0:.1f} s)")
    from collections import Counter
    print("period-subgroup orders of the T' found:", dict(Counter(period_order(T, N) for _, T in sols)))
    for a, T in sols[:10]:
        print("  a =", a, " T' =", T)


if __name__ == "__main__":
    main()
