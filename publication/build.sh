#!/usr/bin/env bash
# Build the journal PDF from a paper markdown (default doc/final_publication.md,
# read-only) using pandoc + REVTeX 4.2, via preprocess.py.
# Usage: build.sh [SRC.md] [GEN.md]   (defaults: current long paper)
# Requires: pandoc >= 3, texlive (pdflatex), texlive-publishers (revtex4-2).
set -euo pipefail
cd "$(dirname "$0")"

SRC="${1:-../doc/final_publication.md}"
OUT="${2:-build/publication_gen.md}"
BASE="$(basename "$OUT" _gen.md)"

mkdir -p build
cp -r ../doc/figures build/ 2>/dev/null || true
cp figures_extra/*.png build/figures/ 2>/dev/null || true

python3 preprocess.py "$SRC" "$OUT"
export CL10_DOI_JSON="${CL10_DOI_JSON-doi.json}"
pandoc "$OUT" \
  --lua-filter=filter.lua \
  --template=template.tex \
  -s -o "build/${BASE}.tex"

cd build
for i in 1 2 3; do
  pdflatex -interaction=nonstopmode "${BASE}.tex" >/dev/null
done
cd ..
cp "build/${BASE}.pdf" "${BASE}.pdf"

echo "OK: $(pwd)/${BASE}.pdf"
pdfinfo "${BASE}.pdf" | grep -E 'Pages|Page size'
