#!/usr/bin/env python3
"""Build data/entries_table.csv straight from the archived Zenodo zip, without unzipping it.

The archived input (https://doi.org/10.5281/zenodo.24601243, file pdb_snapshot_27nov2026.zip) holds a
570 MB raw_entries.json. Step 2 loads that file in one go, which needs several GB of memory. This script
streams the entries one at a time (ijson) through the SAME entry_row() function and the SAME class rule
as src/02_build_dataset.py, so it gives the same table with little memory. It was used for the
28 Nov 2026 validation run (205,624 usable entries; 62,979 helix-rich, 122,259 mixed, 20,386 beta-rich).

Usage
  pip install ijson
  python tests/build_table_from_archive.py --zip pdb_snapshot_27nov2026.zip --out data/entries_table.csv
"""
import argparse, importlib.util, os, sys, time, zipfile
import numpy as np, pandas as pd
import ijson

HERE = os.path.dirname(os.path.abspath(__file__))
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
spec = importlib.util.spec_from_file_location('step2', os.path.join(HERE, '..', 'src', '02_build_dataset.py'))
step2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(step2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--zip', default='pdb_snapshot_27nov2026.zip')
    ap.add_argument('--member', default='raw_entries.json')
    ap.add_argument('--out', default='data/entries_table.csv')
    a = ap.parse_args()
    t, rows, n = time.time(), [], 0
    with zipfile.ZipFile(a.zip) as z, z.open(a.member) as f:
        for e in ijson.items(f, 'item', use_float=True):
            n += 1
            r = step2.entry_row(e)
            if r:
                rows.append(r)
            if n % 50000 == 0:
                print(n, 'entries read', flush=True)
    df = pd.DataFrame(rows)
    df['cls'] = np.where(df.helix >= 0.5, 'helix-rich', np.where(df.sheet >= 0.5, 'β-rich', 'mixed'))
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    df.to_csv(a.out, index=False)
    print('raw entries', n, ' usable', len(df))
    print(df.cls.value_counts().to_string())
    print(f'done in {time.time() - t:.0f} s -> {a.out}')


if __name__ == '__main__':
    main()
