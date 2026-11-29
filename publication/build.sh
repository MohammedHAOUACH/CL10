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
# Each paper carries its own verified DOI map: doi_<base>.json when it exists
# (doi_paper_exact.json for doc/paper_exact.md), else the consolidated paper's
# doi.json. CL10_DOI_JSON overrides; empty disables injection.
DOI_DEFAULT="doi.json"
[ -f "doi_${BASE}.json" ] && DOI_DEFAULT="doi_${BASE}.json"
export CL10_DOI_JSON="${CL10_DOI_JSON-$DOI_DEFAULT}"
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
