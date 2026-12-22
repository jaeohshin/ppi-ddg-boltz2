#!/usr/bin/env sh
# Rebuild every figure, then the manuscript and the supplement.
#   ./build.sh            check the numbers, regenerate figures, compile
#   ./build.sh --no-figs  check the numbers and compile only
# verify_numbers.py recomputes every manuscript number this repository can
# reproduce and exits non-zero on a disagreement, so a stale figure or a
# mistyped table stops the build rather than reaching the PDF.
set -e
cd "$(dirname "$0")"
PY=${PY:-python3}
echo "== verify_numbers"; "$PY" verify_numbers.py > build_verify.log || {
  echo "numbers disagree with the manuscript:"; grep MISMATCH build_verify.log; exit 1; }
tail -1 build_verify.log
if [ "$1" != "--no-figs" ]; then
  for f in fig1_method fig2_reader_vs_head fig3_blocks fig4_external; do
    echo "== $f"; "$PY" "$f.py"
  done
fi
mkdir -p build
TEX=${TEX:-./tectonic}
"$TEX" -X compile main.tex --outdir build
"$TEX" -X compile si.tex   --outdir build
echo "built build/main.pdf and build/si.pdf"
