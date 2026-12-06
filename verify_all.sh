#!/usr/bin/env bash
# Verification of srg(1170,350,115,100), srg(12972,1190,199,100) and of the screens
# (about 5 minutes; Python 3 with numpy, networkx, igraph; g++ optional). SLOW=1 adds the structure checks, the switching
# search and the all-lambda screen to v <= 300 (about 30 minutes more).
# Optional: KKW=<dir with 5-*-1.des.gz from doi:10.5281/zenodo.17153238> enables the direct tests on known designs.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python}
export MPLCONFIGDIR=${MPLCONFIGDIR:-$(mktemp -d)}
echo "== checksums"
sha256sum -c SHA256SUMS
echo "== rebuild from the three seed orbits (standard library) and compare byte for byte"
WORK=$(mktemp -d)
$PY code/construct.py "$WORK"
cmp "$WORK"/steiner_4_6_27.blocks data/steiner_4_6_27.blocks
cmp "$WORK"/srg1170_350_115_100.g6 graphs/srg1170_350_115_100.g6
rm -rf "$WORK"
echo "== design, edge rule, A^2 identity"
$PY code/verify.py
echo "== the proof in exact integer arithmetic (13 G_2 projector), complement file"
$PY code/verify_harmonic.py
echo "== parameter screens (4-designs, b <= 20000; 6-designs, b <= 100000)"
$PY code/screen_params.py 400 20000 | cmp - logs/screen_v400_b20000.tsv
$PY code/screen_general.py 2 400 20000 | cut -f1-4,9 | tail -n +2 | sort > "${TMPDIR:-/tmp}/g2.$$"
cut -f1-4,9 logs/screen_v400_b20000.tsv | tail -n +2 | sort | cmp - "${TMPDIR:-/tmp}/g2.$$"; rm -f "${TMPDIR:-/tmp}/g2.$$"
$PY code/screen_general.py 3 200 100000 | cmp - logs/general_E3_b100000.tsv
echo "screens reproduce logs/"
echo "== all-lambda screen, v <= 150"
$PY code/screen_all_lambda.py 150 | cmp - logs/screen_all_lambda_v150.tsv && echo "all-lambda screen reproduces logs/"
echo "== srg(12972,1190,199,100): rebuild from the shortened QR code, independent checks"
WORK=$(mktemp -d)
$PY code/construct_12972.py "$WORK"
cmp "$WORK"/qr47_dodecads.blocks data/qr47_dodecads.blocks
cmp "$WORK"/srg12972_1190_199_100.g6.gz graphs/srg12972_1190_199_100.g6.gz
if command -v g++ >/dev/null; then
  g++ -std=c++20 -O3 -march=native code/verify_12972.cpp -o "$WORK"/qr48-verify
  gzip -dc graphs/srg12972_1190_199_100.g6.gz | "$WORK"/qr48-verify data/qr47_dodecads.blocks
fi
rm -rf "$WORK"
(cd code && $PY verify_12972.py)
if [ -n "${SLOW:-}" ]; then
  echo "== slow structure checks (cliques, stabilizer certificate, bliss, sections)"
  (cd code && $PY cliques_12972.py --exact --stabilizer && $PY aut_12972.py && $PY sections_12972.py)
  (cd code && $PY gm4.py --rook-control && $PY gm4.py 1 4)
  $PY code/screen_all_lambda.py 300 | cmp - <(grep -v '^#EXIT' logs/screen_all_lambda_v300.tsv) && echo "all-lambda screen v <= 300 reproduces logs/"
fi
echo "== controls: Golay dodecads (M24 graph) and this design"
$PY -I code/known_designs.py . --controls-only
if [ -n "${KKW:-}" ]; then
  echo "== known Steiner 5-designs and the published S(5,7,28)"
  $PY -I code/known_designs.py "$KKW"
  $PY -I code/check_kkw.py "$KKW"/5-28-7-1.des.gz
fi
echo "ALL CHECKS PASSED"
