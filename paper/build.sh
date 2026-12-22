#!/usr/bin/env sh
# Rebuild every figure, then the manuscript and the supplement.
#   ./build.sh            regenerate figures and compile
#   ./build.sh --no-figs  compile only
set -e
cd "$(dirname "$0")"
PY=${PY:-python3}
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
