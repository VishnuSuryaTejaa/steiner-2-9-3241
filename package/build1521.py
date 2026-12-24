#!/usr/bin/env python3
r"""Builds and checks Greig's S(2,9,1521) (Section 5.2 of the paper).

Greig, J. Combin. Math. Combin. Comput. 27 (1998) 33-52, Theorem 3.3 with the row GD(9,1,9) of Table 1, gives
21 base blocks over GF(9) x GF(169):
    {(0;0)} u {(x^(2i); y^(4a + gamma_i + 84j)) : 0 <= i <= 3, j = 0,1},   0 <= a <= 20,
with GF(9) = F_3[x]/(x^2 - 2x - 1), GF(169) = F_13[y]/(y^2 + y + 2) (his Table A.1) and, for q = 169,
(gamma_1, gamma_2, gamma_3) = (30, 11, 5) (his Table A.5); gamma_0 = 0.

In the notation of Lemma 4 of the paper (called Lemma 9q below) the point set is F_169 x L with L = F_3^2, the starter is
    S = {(0,00), (+-1,10), (+-c1,20), (+-c2,01), (+-c3,02)}
and the base blocks are r*S (the F_169-coordinate multiplied by r) for r in R = {g^(4j) : 0 <= j < 21}.
With g = y and (c1, c2, c3) = (y^11, y^30, y^5), and GF(9) identified with L by the F_3-linear map that sends
1 to 10 and x^2 to 01, Greig's base blocks are exactly these.

The script
  1. checks the search below on a case from the literature (Kovaľ and Hetman's R1737, q = 193), checks their
     R873 (q = 97), and checks that an altered family is rejected;
  2. rebuilds Greig's 21 base blocks from his printed data, checks that they form a
     (GF(9) x GF(169), GF(9) x {0}, 9, 1) relative difference family, and checks that they coincide with the
     base blocks of Lemma 9q for g = y and (c1, c2, c3) = (y^11, y^30, y^5);
  3. counts the triples (c1, c2, c3) that satisfy the hypothesis of Lemma 9q (the paper states 128);
  4. develops the design (translates of the base blocks and the 169 sets {x} x L), checks that every pair of
     points lies in exactly one block, writes the block list and prints its SHA-256.
It also writes the 21 base blocks, as point labels, in the input format of checkdf.py.

Usage:  python3 build1521.py [OUT_PREFIX]
Writes OUT_PREFIX-starters.txt, OUT_PREFIX-checkdf.txt and OUT_PREFIX-blocks.txt (default prefix S-2-9-1521)
into the current directory.
Plain Python 3, no packages.
"""
import hashlib
import sys
from itertools import combinations


class Field:
    """F_p, or F_{p^2} = F_p[y]/(y^2 - r1*y - r0); elements are ints a + p*b standing for a + b*y."""

    def __init__(self, p, r1=None, r0=None, g=None):
        self.p = p
        self.q = p if r1 is None else p * p
        q = self.q
        self.add = [[0] * q for _ in range(q)]
        self.mul = [[0] * q for _ in range(q)]
        for u in range(q):
            a, b = u % p, u // p
            for v in range(q):
                c, d = v % p, v // p
                self.add[u][v] = (a + c) % p + p * ((b + d) % p)
                if r1 is None:
                    self.mul[u][v] = (u * v) % p
                else:   # (a + b y)(c + d y) = ac + (ad + bc) y + bd (r1 y + r0)
                    self.mul[u][v] = (a * c + r0 * b * d) % p + p * ((a * d + b * c + r1 * b * d) % p)
        self.neg = [((-(u % p)) % p) + p * ((-(u // p)) % p) for u in range(q)]
        cands = [g] if g is not None else range(2, q)
        for g in cands:
            lg, u = {}, 1
            for e in range(q - 1):
                if u in lg:
                    break
                lg[u] = e
                u = self.mul[u][g]
            if len(lg) == q - 1:
                self.g, self.log = g, lg
                break
        else:
            raise ValueError("no primitive element")
        self.exp = [0] * (q - 1)
        for u, e in self.log.items():
            self.exp[e] = u

    def sub(self, u, v):
        return self.add[u][self.neg[v]]

    def name(self, u):
        if self.q == self.p:
            return str(u)
        return f"{u % self.p}+{u // self.p}y"


L = [(h1, h2) for h1 in range(3) for h2 in range(3)]
H10, H20, H01, H02 = (1, 0), (2, 0), (0, 1), (0, 2)


def starter(F, c1, c2, c3):
    pts = [(0, (0, 0))]
    for c, h in ((1, H10), (c1, H20), (c2, H01), (c3, H02)):
        pts += [(c, h), (F.neg[c], h)]
    return pts


def family(F, c1, c2, c3, R=None):
    s1 = starter(F, c1, c2, c3)
    if R is None:   # R = {g^(4j) : 0 <= j < (q-1)/8}
        R = [F.exp[4 * j] for j in range((F.q - 1) // 8)]
    return [[(F.mul[r][x], h) for (x, h) in s1] for r in R]


def is_relative_df(F, fam):
    """Every (x,h) with x != 0 occurs exactly once as a difference; none with x == 0."""
    seen = set()
    for blk in fam:
        for (x, h), (y, k) in ((u, v) for u in blk for v in blk if u != v):
            d = (F.sub(x, y), ((h[0] - k[0]) % 3, (h[1] - k[1]) % 3))
            if d[0] == 0 or d in seen:
                return False
            seen.add(d)
    return len(seen) == (F.q - 1) * 9


def search(F):
    """All (c1,c2,c3) for which each of the five sets of Lemma 9q has one element in each coset of the
    fourth powers. The condition does not depend on the primitive element or on R."""
    q = F.q
    cls = [-1] + [F.log[x] % 4 for x in range(1, q)]

    def distinct(*xs):
        cs = [cls[x] for x in xs]
        return -1 not in cs and len(set(cs)) == 4

    one = 1
    sols = []
    good1 = [c1 for c1 in range(1, q) if distinct(one, c1, F.add[one][c1], F.sub(c1, one))]
    for c1 in good1:
        for c2 in range(1, q):
            for c3 in range(1, q):
                if len({0, cls[c1], cls[c2], cls[c3]}) != 4:
                    continue
                if not distinct(c2, c3, F.add[c3][c2], F.sub(c3, c2)):
                    continue
                if not distinct(F.add[one][c2], F.sub(one, c2), F.add[c3][c1], F.sub(c3, c1)):
                    continue
                if not distinct(F.add[one][c3], F.sub(one, c3), F.add[c2][c1], F.sub(c2, c1)):
                    continue
                sols.append((c1, c2, c3))
    return sols


def selftest():
    # Kovaľ and Hetman's R1737 (q = 193) has the form of Lemma 9q and must be found by the search; their R873
    # (q = 97) uses other multipliers 5^t and is only checked as a family. An altered family must be rejected.
    F = Field(193)
    assert F.g == 5
    assert (18, 13, 29) in search(F)
    fam = family(F, 18, 13, 29)
    assert is_relative_df(F, fam)
    fam[0][1] = (F.add[fam[0][1][0]][1], fam[0][1][1])
    assert not is_relative_df(F, fam)
    F = Field(97)
    assert F.g == 5
    R97 = [pow(5, t, 97) for t in (0, 2, 4, 6, 16, 18, 20, 22, 32, 34, 36, 38)]
    assert is_relative_df(F, family(F, 22, 19, 30, R97))
    print("selftest: R1737 found by the search, R873 and R1737 pass, an altered family fails")


def greig_check(F):
    """Rebuild Greig's base blocks over GF(9) x GF(169) and compare them with Lemma 9q."""
    def mul9(u, v):          # GF(9): u = (a, b) stands for a + b x, with x^2 = 2x + 1
        a, b = u
        c, d = v
        return ((a * c + b * d) % 3, (a * d + b * c + 2 * b * d) % 3)
    X = [(1, 0)]
    for _ in range(7):
        X.append(mul9(X[-1], (0, 1)))
    assert len(set(X)) == 8 and mul9(X[-1], (0, 1)) == (1, 0), "x is not primitive in GF(9)"
    gamma = (0, 30, 11, 5)   # gamma_0 = 0; (30, 11, 5) is the row q = 169 of Greig's Table A.5
    assert F.exp[84] == F.neg[1]
    blocks = [[((0, 0), 0)] + [(X[2 * i], F.exp[(4 * a + gamma[i] + 84 * j) % 168]) for i in range(4)
                               for j in range(2)] for a in range(21)]
    seen = set()
    for blk in blocks:
        for (s, x), (t, y) in ((u, v) for u in blk for v in blk if u != v):
            d = (((s[0] - t[0]) % 3, (s[1] - t[1]) % 3), F.sub(x, y))
            assert d[1] != 0 and d not in seen, "Greig's data do not give a relative difference family"
            seen.add(d)
    assert len(seen) == 9 * 168
    phi = lambda u: ((u[0] + u[1]) % 3, (2 * u[1]) % 3)     # F_3-linear, 1 -> 10, x^2 -> 01
    assert phi(X[0]) == H10 and phi(X[2]) == H01 and phi(X[4]) == H20 and phi(X[6]) == H02
    mapped = sorted(sorted((x, phi(s)) for s, x in blk) for blk in blocks)
    c1, c2, c3 = F.exp[11], F.exp[30], F.exp[5]
    ours = sorted(sorted(blk) for blk in family(F, c1, c2, c3))
    assert mapped == ours, "Greig's base blocks differ from those of Lemma 9q"
    print("Greig's data (q = 169, gammas 30, 11, 5): a relative difference family over GF(9) x GF(169);"
          " its 21 base blocks are those of Lemma 9q with g = y, (c1,c2,c3) = (y^11,y^30,y^5) =",
          F.name(c1), F.name(c2), F.name(c3))
    return c1, c2, c3


def main():
    prefix = sys.argv[1] if len(sys.argv) > 1 else "S-2-9-1521"
    selftest()
    F = Field(13, r1=12, r0=11, g=13)   # F_169 = F_13[y]/(y^2 + y + 2), i.e. y^2 = 12y + 11; g = y (code 13)
    assert F.g == 13
    print("F_169 = F_13[y]/(y^2+y+2), primitive element g = y")
    c1, c2, c3 = greig_check(F)
    sols = search(F)
    print("triples (c1,c2,c3) satisfying the hypothesis of Lemma 9q:", len(sols))
    assert len(sols) == 128 and (c1, c2, c3) in sols
    fam = family(F, c1, c2, c3)
    assert len(fam) == 21 and is_relative_df(F, fam)
    print("21 base blocks, relative difference family: True")

    write_outputs(F, fam, c1, c2, c3, prefix)


def label(x, h):
    return 9 * x + 3 * h[0] + h[1]           # x = a + 13 b, so labels 0..1520


def write_outputs(F, fam, c1, c2, c3, prefix, check_pairs=True):
    """Write the starters and the checkdf.py input, develop the design, check every pair (unless
    check_pairs is False), write the block list and print its SHA-256."""
    with open(prefix + "-starters.txt", "w", newline="\n") as f:
        f.write("# Greig's S(2,9,1521) (JCMCC 27 (1998), Theorem 3.3, Tables 1, A.1 and A.5, q = 169)\n")
        f.write("# F_169 = F_13[y]/(y^2+y+2); x = a+13b stands for a+b*y; L = F_3^2 written h1h2\n")
        f.write(f"# g = y (code {F.g}); c1, c2, c3 = y^11, y^30, y^5 = codes {c1}, {c2}, {c3}\n")
        f.write("# base blocks g^(4j) * S, 0 <= j < 21; point label = 9*x + 3*h1 + h2\n")
        for blk in fam:
            f.write(" ".join(f"({F.name(x)},{h[0]}{h[1]})" for x, h in blk) + "\n")
    # checkdf.py: group GF(169) x GF(9) (additive), point code 9*c0 + c1 with c0 = a + 13b and c1 = 3*h1 + h2,
    # which is the label used here; the hole is component 1, i.e. {0} x L, whose cosets are blocks.
    with open(prefix + "-checkdf.txt", "w", newline="\n") as f:
        f.write("BASE 9 169,9 1 F169xF9 || "
                + " ".join(",".join(str(label(x, h)) for x, h in blk) for blk in fam) + "\n")
    blocks = set()
    for blk in fam:
        for t in range(F.q):
            for u in L:
                blocks.add(tuple(sorted(label(F.add[x][t], ((h[0] + u[0]) % 3, (h[1] + u[1]) % 3))
                                        for x, h in blk)))
    for x in range(F.q):
        blocks.add(tuple(sorted(label(x, h) for h in L)))
    v = 1521
    assert len(blocks) == v * (v - 1) // 72 == 32110
    if check_pairs:
        seen = bytearray(v * v)
        for b in blocks:
            for i, j in combinations(b, 2):
                assert not seen[i * v + j], "pair repeated"
                seen[i * v + j] = 1
        assert sum(seen) == v * (v - 1) // 2
    lines = sorted(",".join(f"{p:04d}" for p in b) for b in blocks)
    data = ("\n".join(lines) + "\n").encode()
    with open(prefix + "-blocks.txt", "wb") as f:
        f.write(data)
    print("blocks:", len(lines), "every pair once:", True if check_pairs else "not checked here")
    print("SHA-256", hashlib.sha256(data).hexdigest(), prefix + "-blocks.txt")

if __name__ == "__main__":
    main()
