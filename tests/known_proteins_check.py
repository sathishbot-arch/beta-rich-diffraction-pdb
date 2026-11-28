#!/usr/bin/env python3
"""Check the class assignment on 20 well-known proteins whose fold class is textbook knowledge.

The 20 entries are run through the SAME entry_row() and 0.50 class rule as src/02_build_dataset.py and
compared with their fold class (all-alpha, all-beta, alpha/beta or alpha+beta). The classes in this study
follow secondary-structure CONTENT (>= 50% of residues), not fold, so all-beta folds with 40-50% strand
are expected to fall in 'mixed' and some alpha/beta folds with > 50% helix in 'helix-rich'. The check that
matters is that no all-alpha protein is called beta-rich and no all-beta protein is called helix-rich.

Input
  default : expected_results/validation/known_proteins_raw.json. These records were fetched on
            28 Nov 2026 with the step-1 GraphQL query and reduced to the fields step 2 reads (entity
            descriptions shortened to 20-40 characters; Pfam names not kept, so the Ig flag comes
            from the description).
  --live  : fetch the same 20 entries now with step 1's own fetch_batch() (needs internet; values may
            change if the PDB re-annotates an entry).

Usage
  python tests/known_proteins_check.py [--live] [--out tests/tmp/known_proteins_classification.csv]
Exit code 0 = no helix-rich <-> beta-rich swap, 1 = at least one swap.
"""
import argparse, importlib.util, json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'src')
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(SRC, fname))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


# PDB ID -> (textbook fold, expected class under a fold-based reading)
KNOWN = {
    '1A6M': ('all-α (globin)', 'helix-rich'), '2DN2': ('all-α (globin)', 'helix-rich'),
    '1CLL': ('all-α (EF-hand)', 'helix-rich'), '1C3W': ('all-α (membrane 7TM)', 'helix-rich'),
    '2LZM': ('mainly α (lysozyme-like)', 'helix-rich'), '1ROP': ('all-α (4-helix bundle)', 'helix-rich'),
    '1EMA': ('all-β (β-can)', 'β-rich'), '1STP': ('all-β (β-barrel)', 'β-rich'),
    '3CNA': ('all-β (lectin β-sandwich)', 'β-rich'), '2SOD': ('all-β (Greek key barrel)', 'β-rich'),
    '1TEN': ('all-β (FN3)', 'β-rich'), '1CBS': ('all-β (lipocalin-like barrel)', 'β-rich'),
    '1F41': ('all-β (prealbumin-like)', 'β-rich'), '1IGT': ('all-β (Ig domains)', 'β-rich'),
    '1TIM': ('α/β (TIM barrel)', 'mixed'), '4AKE': ('α/β (P-loop kinase)', 'mixed'),
    '1UBQ': ('α+β (β-grasp)', 'mixed'), '1RX2': ('α/β (DHFR)', 'mixed'),
    '5P21': ('α/β (P-loop GTPase)', 'mixed'), '1LYZ': ('α+β (lysozyme)', 'mixed'),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--raw', default=os.path.join(HERE, '..', 'expected_results', 'validation', 'known_proteins_raw.json'))
    ap.add_argument('--live', action='store_true')
    ap.add_argument('--out', default='tests/tmp/known_proteins_classification.csv')
    a = ap.parse_args()
    step2 = load('step2', '02_build_dataset.py')
    if a.live:
        raw = load('step1', '01_fetch_pdb_entries.py').fetch_batch(list(KNOWN))
    else:
        raw = json.load(open(a.raw, encoding='utf-8'))
    df = pd.DataFrame([r for r in map(step2.entry_row, raw) if r])
    df['cls'] = np.where(df.helix >= 0.5, 'helix-rich', np.where(df.sheet >= 0.5, 'β-rich', 'mixed'))
    mod = 1 - df.unobs
    df['cls_modelled'] = np.where(df.helix / mod >= 0.5, 'helix-rich', np.where(df.sheet / mod >= 0.5, 'β-rich', 'mixed'))
    df['fold'] = df.id.map(lambda i: KNOWN[i][0]); df['fold_class'] = df.id.map(lambda i: KNOWN[i][1])
    order = {'helix-rich': 0, 'β-rich': 1, 'mixed': 2}
    df = df.sort_values(['fold_class', 'sheet'], key=lambda s: s.map(order) if s.name == 'fold_class' else -s)
    cols = ['id', 'fold', 'res', 'helix', 'sheet', 'unobs', 'cls', 'cls_modelled', 'fold_class', 'ig', 'membrane']
    pd.set_option('display.width', 200)
    print(df[cols].round(3).to_string(index=False))
    agree = int((df.cls == df.fold_class).sum()); agree_m = int((df.cls_modelled == df.fold_class).sum())
    swaps = int(((df.cls != df.fold_class) & (df.cls != 'mixed') & (df.fold_class != 'mixed')).sum())
    print(f'\nentries {len(df)}; class = fold class: {agree} (modelled-residue rule: {agree_m}); '
          f'helix-rich <-> β-rich swaps: {swaps}')
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    df[cols].to_csv(a.out, index=False)
    print('PASS: no helix-rich <-> β-rich swap' if swaps == 0 else 'FAIL: helix-rich <-> β-rich swap found')
    sys.exit(0 if swaps == 0 else 1)


if __name__ == '__main__':
    main()
