#!/usr/bin/env bash
# Reproduce the whole analysis. Step 1 downloads ~0.6 GB of JSON from RCSB (about 10 minutes).
# Use SKIP_FETCH=1 to reuse an existing data/raw_entries.json.
set -euo pipefail
PY="${PYTHON:-python3}"
cd "$(dirname "$0")"
mkdir -p data outputs
if [[ "${SKIP_FETCH:-0}" != "1" ]]; then
  "$PY" src/01_fetch_pdb_entries.py --out data/raw_entries.json
fi
"$PY" src/02_build_dataset.py --raw data/raw_entries.json --out data/entries_table.csv
"$PY" src/03_analyze_statistics.py --table data/entries_table.csv --out outputs/results.json
"$PY" src/04_cluster_robust_regression.py --table data/entries_table.csv --out outputs/cluster_robust.json
"$PY" src/05_make_figure.py --table data/entries_table.csv --out outputs/Fig1_resolution_by_ss_class.png
"$PY" src/06_r2_decomposition.py --table data/entries_table.csv --out outputs/r2_decomposition.json
echo "All done. Compare outputs/ with expected_results/."
