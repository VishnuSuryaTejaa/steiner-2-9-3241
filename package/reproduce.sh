#!/bin/sh
# Runs every check described in Section 7 of the paper. Needs python3; verify_blocklist.py, check1449.py and
# checkdf.py also need numpy.
# build3241.py, build1521.py and checkeds.py rewrite their output files; the checksum test at the end confirms
# that the files listed in SHA256SUMS are unchanged.
set -e
cd "$(dirname "$0")"
T="${TMPDIR:-/tmp}"
echo "== S(2,9,3241)";  python3 build3241.py;  python3 verify_blocklist.py S-2-9-3241.txt
echo "== S(2,9,1449)";  python3 check1449.py S-2-9-1449.txt;  python3 verify_blocklist.py S-2-9-1449.txt
echo "== S(2,9,1521), Greig 1998";  python3 build1521.py;  python3 verify_blocklist.py S-2-9-1521-blocks.txt
echo "== S(2,9,433), S(2,9,937) and S(2,9,1009)";  python3 checkeds.py
echo "== TD(10,90) rebuilt from Rosin, arXiv:2611.16299, Section 11";  python3 checktd.py
echo "== general checker"
for v in 433 937 1009 1449 1521 3241; do
  echo "-- S-2-9-$v-checkdf.txt";  python3 checkdf.py "S-2-9-$v-checkdf.txt"
done
echo "== general checker on copies with one point altered (each must print FAIL)"
sed 's/|| 207,/|| 208,/' S-2-9-1449-checkdf.txt > "$T/neg-1449.txt";  python3 checkdf.py "$T/neg-1449.txt"
sed 's/|| 0,218,/|| 1,218,/' S-2-9-3241-checkdf.txt > "$T/neg-3241.txt";  python3 checkdf.py "$T/neg-3241.txt"
rm -f "$T/neg-1449.txt" "$T/neg-3241.txt"
echo "== scan of two recursions over the undecided orders (Section 6.1)";  python3 search/scan_recursions.py
echo "== checksums"
if command -v sha256sum >/dev/null 2>&1; then sha256sum -c SHA256SUMS; else shasum -a 256 -c SHA256SUMS; fi
E=d8225bc7ea5bd91d7537b1f46c619569a7bb1e25b61914af097c58f800cb9c42
G=$(python3 -c "import hashlib; print(hashlib.sha256(open('S-2-9-1521-blocks.txt', 'rb').read()).hexdigest())")
if [ "$G" = "$E" ]; then
  echo "S-2-9-1521-blocks.txt: SHA-256 $G, as printed in the paper: PASS"
else
  echo "S-2-9-1521-blocks.txt: SHA-256 $G differs from $E: FAIL";  exit 1
fi
