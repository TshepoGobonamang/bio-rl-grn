#!/bin/sh
# Build the standalone manuscript with standard pdfLaTeX and BibTeX.
set -eu

build_dir=$(CDPATH= cd "$(dirname "$0")" && pwd)
cd "$build_dir"

for build_tool in pdflatex bibtex python3; do
    if ! command -v "$build_tool" >/dev/null 2>&1; then
        printf 'Required build tool not found: %s\n' "$build_tool" >&2
        exit 127
    fi
done

pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex

python3 verify_references.py --minimum 60 --output CITATION_CHECK.json

printf '\nBuilt %s/main.pdf\n' "$build_dir"

