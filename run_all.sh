#!/usr/bin/env bash
# Reproduce the whole analysis.
#   Step 1 downloads ~0.6 GB of JSON from RCSB (about 10 minutes); SKIP_FETCH=1 reuses data/raw_entries.json.
#   Step 1b downloads the v1.1 extra fields for the same entry IDs; SKIP_EXTRA_FETCH=1 reuses data/raw_extra.json.
#   Step 8 downloads mmCIF files for up to 3,000 structures (cached in data/mmcif/); SKIP_CONTACTS=1 skips it.
#   PILOT_IDS=path/to/pilot_ids.json makes step 7 also refit without the exploratory pilot entries.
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
# ---- v1.1 extended analyses ----
if [[ "${SKIP_EXTRA_FETCH:-0}" != "1" ]]; then
  "$PY" src/01b_fetch_extra_fields.py --raw data/raw_entries.json --out data/raw_extra.json
fi
"$PY" src/02b_add_extra_columns.py --table data/entries_table.csv --extra data/raw_extra.json --out data/entries_table_ext.csv
PILOT_ARG=()
if [[ -n "${PILOT_IDS:-}" ]]; then PILOT_ARG=(--pilot-ids "$PILOT_IDS"); fi
"$PY" src/07_extended_analyses.py --table data/entries_table_ext.csv --out outputs/extended_results.json \
      --fig outputs/Fig2_effect_by_subgroup.png ${PILOT_ARG[@]+"${PILOT_ARG[@]}"}
if [[ "${SKIP_CONTACTS:-0}" != "1" ]]; then
  "$PY" src/08_crystal_contacts.py --table data/entries_table.csv --out outputs/crystal_contacts.csv \
        --summary outputs/crystal_contacts_summary.json
fi
"$PY" src/09_fill_manuscript_values.py --outputs outputs --list
echo "All done. Compare outputs/ with expected_results/ (steps 3-6)."
echo "To fill the manuscript: python src/09_fill_manuscript_values.py --outputs outputs --docx <manuscript>.docx <SI>.docx"
