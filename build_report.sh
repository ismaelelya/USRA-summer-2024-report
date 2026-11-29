#!/bin/sh
set -eu
cd "$(dirname "$0")"

if ! command -v latexmk >/dev/null 2>&1; then
    PATH="$HOME/Library/TinyTeX/bin/universal-darwin:$PATH"
    export PATH
fi
if ! command -v latexmk >/dev/null 2>&1 || ! command -v biber >/dev/null 2>&1; then
    printf 'Install LaTeX with latexmk and Biber, then rerun this script.\n' >&2
    exit 127
fi

LC_ALL=C latexmk -pdf -interaction=nonstopmode -halt-on-error report.tex
