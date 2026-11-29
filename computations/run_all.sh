#!/bin/sh
set -eu

if [ "$#" -ne 1 ]; then
    printf 'Usage: %s NEW_DIRECTORY\n' "$0" >&2
    exit 2
fi

source_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
raw_log="$source_dir/../output saturation.txt"
if [ ! -f "$raw_log" ]; then
    raw_log="$source_dir/../../output saturation.txt"
fi
if [ ! -f "$raw_log" ]; then
    printf 'Cannot locate output saturation.txt alongside the computations.\n' >&2
    exit 1
fi

mkdir -- "$1"
cd -- "$1"
mkdir -p computations/results
cp "$source_dir"/*.py "$source_dir"/*.ipynb computations/
cp -R "$source_dir/inputs" computations/
cp "$raw_log" .

python3 computations/audit.py --max-n 25
python3 computations/antidiagonal_unimodality.py
python3 computations/antidiagonal_closed_formula.py
python3 computations/check_oeis_snapshot.py

python3 computations/path_attempt_certificates.py
python3 computations/path_inequality_attempt.py stronger --output computations/results/path_attempt_stronger_obstructions.json
python3 computations/path_inequality_attempt.py exhaustive --first 26 --last 50 --output computations/results/path_attempt_exhaustive_26_50.json
python3 computations/path_inequality_attempt.py random --first 40 --last 300 --trials 10000 --seed 224224 --output computations/results/path_attempt_random_40_300.json
python3 computations/path_inequality_attempt.py slices --first 3 --last 30 --output computations/results/path_attempt_slices_3_30.json
python3 computations/path_inequality_attempt.py slices --first 31 --last 45 --output computations/results/path_attempt_slices_31_45.json

python3 computations/path_positive_recurrence.py --colours 3 --max-n 1000 --output computations/results/path_attempt_three_colours_1000.json
python3 computations/path_positive_recurrence.py --colours 4 --max-n 200 --output computations/results/path_attempt_four_colours_200.json
python3 computations/path_positive_recurrence.py --colours 5 --max-n 120 --output computations/results/path_attempt_five_colours_120.json
python3 computations/path_positive_recurrence.py --colours 6 --max-n 80 --output computations/results/path_attempt_six_colours_80.json

sage -python computations/sage_audit.py --max-n 6
sage -python computations/execute_notebooks.py
