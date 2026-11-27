#!/usr/bin/env bash
# Code smoke test on SYNTHETIC data (no network). Checks that steps 2-7 run; the numbers mean nothing.
set -euo pipefail
PY="${PYTHON:-python3}"
cd "$(dirname "$0")/.."
T=tests/tmp
"$PY" tests/make_synthetic_raw.py --n 4000 --out-dir $T
"$PY" src/02_build_dataset.py --raw $T/raw_entries.json --out $T/entries_table.csv
"$PY" src/02b_add_extra_columns.py --table $T/entries_table.csv --extra $T/raw_extra.json --out $T/entries_table_ext.csv
"$PY" src/03_analyze_statistics.py --table $T/entries_table.csv --out $T/results.json
"$PY" src/04_cluster_robust_regression.py --table $T/entries_table.csv --out $T/cluster_robust.json > /dev/null
"$PY" src/05_make_figure.py --table $T/entries_table.csv --out $T/Fig1.png
"$PY" src/06_r2_decomposition.py --table $T/entries_table.csv --out $T/r2.json > /dev/null
"$PY" src/07_extended_analyses.py --table $T/entries_table_ext.csv --out $T/extended_results.json \
      --fig $T/Fig2.png --pilot-ids $T/pilot_ids.json --quick
"$PY" src/09_fill_manuscript_values.py --outputs $T --list > $T/values.txt
echo "Smoke test passed (synthetic data; ignore the numbers)."
