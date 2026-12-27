# A cyclic Steiner system S(2,9,3241): data and programs

Data and programs for the note "A cyclic Steiner system S(2,9,3241), and six further orders for block
size 9 that follow from known designs".

In a Steiner system S(2,9,v) every pair of the v points lies in exactly one block of size 9.

| design | blocks | status |
|---|---|---|
| S(2,9,3241), cyclic | 145,845 | new to our knowledge: 3241 was on the list of undecided orders (Abel, Bluskov and Greig, Australas. J. Combin. 30 (2004), Table 2) |
| S(2,9,1449) | 29,141 | explicit, found independently; an S(2,9,1449) also follows from the construction of Buratti and Zuanni (1998) with the corrected family of their addendum (2000), checked by Kovaľ and Hetman; not claimed new |
| S(2,9,1521) | 32,110 | Greig's design (J. Combin. Math. Combin. Comput. 27 (1998), Theorem 4.6, q = 169), rebuilt from his printed data; not new |
| S(2,9,433), S(2,9,937), S(2,9,1009), cyclic | 2,598, 12,181 and 14,126 | from evenly distributed sets in the SageMath designs database; not new (according to Greig, Ars Combin. 60 (2001), Section 6 and Lemma 6.5, a cyclic S(2,9,937) is already in Greig, Congr. Numer. 77 (1990)) |

The orders 4321, 6913, 13753, 13833, 13969 and 15057 follow from these designs, the S(2,9,721) and
S(2,9,801) of Section 4 of the paper (both already listed as constructed in Greig, Ars Combin. 60 (2001)), and known transversal designs, by a standard recursion (Lemma 3 of the
paper); those six designs are not built here. Kovaľ and Hetman have since built S(2,9,4321) and S(2,9,6913)
explicitly, in version 1.1 of their record (Zenodo doi:10.5281/zenodo.25601105).

## Point labels and file format

Block lists: one block per line, its 9 labels in increasing order, zero-padded to 4 digits and separated by
commas, the lines in lexicographic order (the format of Kovaľ and Hetman, Zenodo doi:10.5281/zenodo.25137352).
Every line, including the last, ends with a single line feed (LF).

* **S(2,9,3241)**: the points are the residues 0..3240 of Z_3241. Base blocks 163^j * C_i (mod 3241),
  0 <= j < 21, for the seven starters C_1..C_7 in `S-2-9-3241-starters.txt`; they are 45 distinct blocks
  forming a (Z_3241, 9, 1) difference family. The design is the set of their 145,845 translates.
* **S(2,9,1449)**: the point (a, z, x) of F_4 x Z_2 x Z_181 has label 362a + 181z + x, and the point at
  infinity has label 1448. F_4 = {0, 1, w, w^2} with w^2 = w + 1 is coded 0, 1, 2, 3, so that addition is
  bitwise XOR. The four starters and the construction are in the paper (Section 5.1) and in `check1449.py`.
* **S(2,9,1521)**: the element a + by of F_169 = F_13[y]/(y^2 + y + 2) is coded x = a + 13b, and the point
  (x, h1h2) of F_169 x F_3^2 has label 9x + 3h1 + h2. `build1521.py` builds the design and writes its block list.
* **S(2,9,433), S(2,9,937) and S(2,9,1009)**: the points are the residues mod q. `checkeds.py` builds the three designs.

## Files

| file | contents |
|---|---|
| `S-2-9-3241.txt` | the 145,845 blocks of the cyclic S(2,9,3241) |
| `S-2-9-3241-starters.txt` | its seven starters C_1..C_7 and the multiplier 163 |
| `S-2-9-3241-base.txt` | its 45 base blocks |
| `S-2-9-1449.txt` | the 29,141 blocks of S(2,9,1449) |
| `S-2-9-1449-base.txt` | its 20 base blocks, as labels |
| `S-2-9-1521-starters.txt` | the 21 base blocks of Greig's S(2,9,1521), written in F_169 x F_3^2 (written by `build1521.py`) |
| `S-2-9-v-checkdf.txt`, v = 433, 937, 1009, 1449, 1521, 3241 | the base blocks of each design, as input for `checkdf.py` (those for 433, 937, 1009 and 1521 are written by `checkeds.py` and `build1521.py`) |
| `build3241.py` | builds S(2,9,3241) from the starters, checks the difference family, writes the block list (plain Python) |
| `check1449.py` | builds S(2,9,1449) from the four starters, checks the relative difference family and every pair, compares with `S-2-9-1449.txt` |
| `build1521.py` | rebuilds Greig's 21 base blocks from his printed data (Greig 1998, Theorem 3.3 and Tables 1, A.1 and A.5), checks that they form a relative difference family and coincide with the base blocks of Lemma 4 of the paper, counts by an exhaustive search the triples that satisfy the hypothesis of Lemma 4 (128), develops the design, checks every pair, writes its block list (plain Python; under a minute) |
| `checkeds.py` | builds the cyclic S(2,9,433), S(2,9,937) and S(2,9,1009), checks the difference families and every pair (plain Python) |
| `checktd.py` | rebuilds the eight MOLS of order 90 (a TD(10,90), used for v = 6913) from the data printed in Section 11 of Rosin, arXiv:2611.16299, and checks them; given Rosin's files `mols_054_09.txt.gz` and `mols_090_08.txt.gz` (github.com/Constructive-Codes/MOLS) it also checks his nine MOLS of order 54 and eight MOLS of order 90 (plain Python; written separately from Rosin's programs) |
| `checkdf.py` | general checker: reads base blocks over a product of cyclic groups and additive groups of finite fields, uses only the group addition, develops the design, checks every pair, prints the SHA-256 of the block list it develops |
| `verify_blocklist.py` | stand-alone check of any block list: every pair of points exactly once (Python 3 + numpy) |
| `reproduce.sh` | runs all the checks below |
| `reproduce_log.txt` | the output of `sh reproduce.sh` on Google Colab on 24 December 2026 |
| `search/scan_recursions.py` | the scan of Section 6.1 of the paper: every way to obtain one of the 57 undecided orders by Lemma 3 (also with A = 0) or by the construction D(q), and the Latin square bounds for the masters (plain Python) |
| `search/km5.cpp` | prescribed-automorphism (Kramer-Mesner) exact-cover search for relative difference families (C++17) |
| `search/analyze_cyclic.py`, `search/make_data.py` | helpers that read a `km5` solution; they work in Z_7 x Z_463 coordinates (point code 463a + x), whose image under n = 463a + 2779x (mod 3241) is the cyclic form used here |
| `search/brute9q.py`, `search/search9q.py` | exhaustive search behind Proposition 8 of the paper (orders 9q with q = 17, 25, 113, and the control q = 97; Python 3 + numpy) |
| `search/brute9q_log.txt` | output of `brute9q.py` for q = 17, 25, 113 and the control q = 97 |
| `SHA256SUMS` | checksums of all other files |

## Checking

    sh reproduce.sh

or step by step (Python 3; `verify_blocklist.py`, `check1449.py`, `checkdf.py` and the search programs also
need numpy):

    python3 build3241.py                        # rewrites S-2-9-3241.txt; prints its SHA-256
    python3 verify_blocklist.py S-2-9-3241.txt  # PASS
    python3 check1449.py S-2-9-1449.txt         # rebuilds 1449 and compares with the file (writes it if missing)
    python3 verify_blocklist.py S-2-9-1449.txt  # PASS
    python3 build1521.py                        # writes S-2-9-1521-blocks.txt; prints its SHA-256
    python3 verify_blocklist.py S-2-9-1521-blocks.txt
    python3 checkeds.py                         # 433, 937 and 1009
    python3 checktd.py                          # TD(10,90) from Rosin's printed data
    python3 checkdf.py S-2-9-1449-checkdf.txt   # PASS; likewise for 433, 937, 1009, 1521 and 3241
    python3 search/scan_recursions.py           # the scan of Section 6.1

In December 2026 `sh reproduce.sh` ran to the end without error on Google Colab (Python 3 with numpy): every
check printed PASS (the check of 433, 937 and 1009 prints its results instead), both altered copies printed FAIL, every checksum in `SHA256SUMS` matched, and the SHA-256
of `S-2-9-1521-blocks.txt` was the one printed in the paper. The output of the last run is in
`reproduce_log.txt`. That run came before the log was added to `SHA256SUMS`, so a new run also
prints `reproduce_log.txt: OK`. For versions 1.1 and 1.2 of the note, only this README changed among the files listed in
`SHA256SUMS`, and its line there was updated each time.

The transversal designs used for v = 4321 and v = 6913 are eight MOLS of order 54 (Abel, Janiszczak and
Staszewski, Des. Codes Cryptogr. 93 (2025) 3565-3573), or nine (Rosin, arXiv:2611.16299, a preprint), and
eight MOLS of order 90 (Rosin). On 23 December 2026, on Google Colab, `checktd.py` rebuilt Rosin's eight MOLS
of order 90 from his printed data, and `python3 checktd.py mols_054_09.txt.gz mols_090_08.txt.gz` passed on
his files (SHA-256 b2d18076d567ab554beac7e7ea916b3fdc438032007c84cc838cdacf6c3eb569 and
35d008673ec3f2ad954b6ae7ba44878e38a2f23143b1611b77742a812116566d). Those two files are not included here.

SHA-256 of the block lists:

    7db91aa5de2f92f49500e3a3173b43c0981b3dc12d8a705d220748ae2343e81e  S-2-9-3241.txt
    e91c6550b2b3e1fd9944121f2f783b9bc49ccb59b060ba6c52aec871d729c989  S-2-9-1449.txt
    d8225bc7ea5bd91d7537b1f46c619569a7bb1e25b61914af097c58f800cb9c42  S-2-9-1521-blocks.txt (written by build1521.py)

The search of Proposition 8 (`python3 search/brute9q.py 113`) takes a few minutes; its output is in
`search/brute9q_log.txt`.

## License

Data: CC BY 4.0. Code: MIT.

## Use of AI

The author used an AI system (Claude, by Anthropic) for choosing the problem, the literature search, the
constructions and computer searches, all the programs (the checking programs included) and the checks, and the
writing of the text and proofs. The checking programs were written separately from the search programs. The checks were run on Google Colab.
