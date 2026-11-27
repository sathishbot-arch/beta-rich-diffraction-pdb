#!/usr/bin/env python3
"""Step 2b - Add the v1.1 columns to the step-2 table (the step-2 table itself is not changed).

New columns
  helix_mod, sheet_mod : helix / strand fraction with only MODELLED residues in the denominator
                         (helix / (1 - unobs)). Step 2 uses the full sample sequence, so unmodelled
                         residues count as 'not helix, not strand'.
  cls_mod              : class from helix_mod / sheet_mod (same 0.50 rule)
  wilsonB              : reported Wilson B (A^2); empty if not reported or outside 1-300 A^2
  temp_K, temp_grp     : data-collection temperature; 'cryo' (<= 200 K), 'room' (> 200 K), 'unreported'
  source_grp           : 'synchrotron', 'XFEL', 'home source', 'other', 'unreported'
  cath_cls             : 'mainly alpha', 'mainly beta', 'alpha beta', 'mixed CATH', 'none'
                         (from the CATH class of every domain on the first instance of each protein
                         entity; an entry gets a single class only if all its domains share it)
  cath_ndom            : number of CATH domains used

Usage: python src/02b_add_extra_columns.py --table data/entries_table.csv --extra data/raw_extra.json \
           --out data/entries_table_ext.csv
"""
import argparse, json, re
import numpy as np, pandas as pd
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

CATH_NAMES = {'1': 'mainly alpha', '2': 'mainly beta', '3': 'alpha beta', '4': 'few SS'}


def first(x):
    """GraphQL returns some categories as lists; take the first record (or the dict itself)."""
    if isinstance(x, list):
        return x[0] if x else {}
    return x or {}


def to_float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def source_group(src):
    s = (src or '').lower()
    if not s:
        return 'unreported'
    if 'free electron' in s or 'xfel' in s or 'free-electron' in s:
        return 'XFEL'
    if 'synchrotron' in s:
        return 'synchrotron'
    if any(k in s for k in ('rotating', 'sealed', 'tube', 'liquid anode', 'metaljet', 'microfocus', 'anode')):
        return 'home source'
    return 'other'


def cath_class_of(annotation):
    """CATH class digit from the lineage (depth 1) or, failing that, from an ID like '2.60.40.10'."""
    for lin in annotation.get('annotation_lineage') or []:
        if lin.get('depth') == 1 and str(lin.get('id', ''))[:1] in CATH_NAMES:
            return str(lin['id'])[:1]
    m = re.match(r'^([1-4])\.', str(annotation.get('annotation_id') or ''))
    return m.group(1) if m else None


def extra_row(e):
    wb = to_float(first(e.get('reflns')).get('B_iso_Wilson_estimate'))
    if not (1 <= wb <= 300):
        wb = np.nan
    t = to_float(first(e.get('diffrn')).get('ambient_temp'))
    if not (0 < t < 400):
        t = np.nan
    temp_grp = 'unreported' if np.isnan(t) else ('cryo' if t <= 200 else 'room')
    src = first(e.get('diffrn_source')).get('source')
    classes = []
    for p in e.get('polymer_entities') or []:
        if (p.get('entity_poly') or {}).get('rcsb_entity_polymer_type') != 'Protein':
            continue
        for inst in (p.get('polymer_entity_instances') or [])[:1]:
            for a in inst.get('rcsb_polymer_instance_annotation') or []:
                if a.get('type') == 'CATH':
                    c = cath_class_of(a)
                    if c:
                        classes.append(c)
    if not classes:
        cath = 'none'
    elif len(set(classes)) == 1:
        cath = CATH_NAMES[classes[0]]
    else:
        cath = 'mixed CATH'
    return dict(id=e['rcsb_id'], wilsonB=wb, temp_K=t, temp_grp=temp_grp,
                source_grp=source_group(src), cath_cls=cath, cath_ndom=len(classes))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--extra', default='data/raw_extra.json')
    ap.add_argument('--out', default='data/entries_table_ext.csv')
    a = ap.parse_args()
    df = pd.read_csv(a.table)
    den = (1 - df.unobs).clip(lower=0.05)
    df['helix_mod'] = (df.helix / den).clip(upper=1)
    df['sheet_mod'] = (df.sheet / den).clip(upper=1)
    df['cls_mod'] = np.where(df.helix_mod >= 0.5, 'helix-rich', np.where(df.sheet_mod >= 0.5, 'β-rich', 'mixed'))
    ex = pd.DataFrame([extra_row(e) for e in json.load(open(a.extra, encoding='utf-8'))])
    out = df.merge(ex, on='id', how='left')
    for c, fill in [('temp_grp', 'unreported'), ('source_grp', 'unreported'), ('cath_cls', 'none')]:
        out[c] = out[c].fillna(fill)
    out.to_csv(a.out, index=False)
    print('rows', len(out), ' with extra fields', int(out.id.isin(ex.id).sum()))
    print('Wilson B reported:', int(out.wilsonB.notna().sum()))
    print(out.temp_grp.value_counts().to_string()); print(out.source_grp.value_counts().to_string())
    print(out.cath_cls.value_counts().to_string())
    print('class change when only modelled residues count:\n', pd.crosstab(out.cls, out.cls_mod).to_string())


if __name__ == '__main__':
    main()
