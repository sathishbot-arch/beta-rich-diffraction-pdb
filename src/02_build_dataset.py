#!/usr/bin/env python3
"""Step 2 - Turn the raw RCSB JSON into one row per entry and assign secondary-structure classes.

Per entry (protein entities only, weighted by sample sequence length):
  helix = fraction of residues covered by PROMOTIF helices (HELIX_P, includes 3-10 helices)
  sheet = fraction of residues covered by PROMOTIF strands (SHEET)
Entries with < 30 protein residues or no resolution are dropped.

Classes
  helix-rich : helix >= 0.50
  beta-rich  : sheet >= 0.50   (written as 'β-rich')
  mixed      : everything else

Flags
  ig       : antibody/Fab/Ig-like entry (entity description keywords, excluding names such as
             'myosin heavy chain' or 'ferritin heavy chain', OR a Pfam immunoglobulin-domain annotation)
  membrane : any entity annotated by mpstruc, PDBTM or OPM
Other columns: covariates used in step 3, plus c30/c50 = 30%/50% sequence-identity group of the
largest protein entity (used for redundancy removal).

Usage: python src/02_build_dataset.py --raw data/raw_entries.json --out data/entries_table.csv
"""
import argparse, json, re
import numpy as np, pandas as pd
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

IG_DESC = re.compile(r'antibod|\bfab\b|fab fragment|immunoglobulin|nanobod|\bvhh\b|scfv|heavy chain|light chain|'
                     r't[- ]cell receptor|\bigg|\bige\b|\bigm\b|\bigA\b|sybody|monobody|fv fragment', re.I)
NOT_IG_DESC = re.compile(r'myosin|ferritin|clathrin|dynein|kinesin|tubulin|neurofilament|spectrin|kininogen|'
                         r'fibrinogen|ceruloplasmin', re.I)
IG_PFAM = re.compile(r'immunoglobulin|Ig[- ]like|V-set|C1-set|C2-set|I-set', re.I)
MEMBRANE_SOURCES = ('mpstruc', 'PDBTM', 'OPM')


def phasing_method(m):
    """Group free-text pdbx_method_to_determine_struct into a few categories."""
    if not m:
        return 'unreported'
    m = m.upper()
    if 'MOLECULAR REPLACEMENT' in m or m.strip() in ('MR',):
        return 'MR'
    if 'MAD' in m:
        return 'MAD'
    if 'SAD' in m or 'SIRAS' in m:
        return 'SAD'
    if 'MIR' in m or 'SIR' in m or 'ISOMORPH' in m:
        return 'SIR/MIR'
    if 'FOURIER' in m or 'REFINEMENT' in m or 'FROM' in m or 'KNOWN' in m or 'ISOSTRUCT' in m:
        return 'Fourier/refine-from-known'
    return 'other'


def host_class(host):
    if host == 'none/natural':
        return 'none/natural'
    if 'escherichia' in host.lower():
        return 'E. coli'
    if re.search(r'spodoptera|trichoplusia|drosophila', host, re.I):
        return 'insect'
    if re.search(r'homo sapiens|cricetulus|mus musculus|chlorocebus|cercopithecus', host, re.I):
        return 'mammalian'
    if re.search(r'pichia|komagataella|saccharomyces', host, re.I):
        return 'yeast'
    return 'other'


def entry_row(e):
    info = e.get('rcsb_entry_info') or {}
    res = (info.get('resolution_combined') or [None])[0]
    if res is None:
        return None
    eh = es = el = unobs = 0
    plen = []; ig = mem = False
    orgs, hosts, g30, g50 = {}, {}, {}, {}
    for p in e.get('polymer_entities') or []:
        if p['entity_poly']['rcsb_entity_polymer_type'] != 'Protein':
            continue
        n = p['entity_poly']['rcsb_sample_sequence_length'] or 0
        inst = p.get('polymer_entity_instances') or []
        if not inst or not inst[0]['rcsb_polymer_instance_feature_summary']:
            continue
        f = {x['type']: x['coverage'] or 0 for x in inst[0]['rcsb_polymer_instance_feature_summary']}
        eh += f.get('HELIX_P', 0) * n; es += f.get('SHEET', 0) * n; el += n
        unobs += f.get('UNOBSERVED_RESIDUE_XYZ', 0) * n; plen.append(n)
        desc = (p.get('rcsb_polymer_entity') or {}).get('pdbx_description') or ''
        ann = p.get('rcsb_polymer_entity_annotation') or []
        if (IG_DESC.search(desc) and not NOT_IG_DESC.search(desc)) or \
           any(a['type'] == 'Pfam' and IG_PFAM.search(a['name'] or '') for a in ann):
            ig = True
        if any(a['type'] in MEMBRANE_SOURCES for a in ann):
            mem = True
        for o in p.get('rcsb_entity_source_organism') or []:
            if o.get('scientific_name'):
                orgs[o['scientific_name']] = orgs.get(o['scientific_name'], 0) + n
        for h in p.get('rcsb_entity_host_organism') or []:
            if h.get('scientific_name'):
                hosts[h['scientific_name']] = hosts.get(h['scientific_name'], 0) + n
        for g in p.get('rcsb_polymer_entity_group_membership') or []:
            if g['aggregation_method'] == 'sequence_identity' and g['similarity_cutoff'] == 30:
                g30[g['group_id']] = g30.get(g['group_id'], 0) + n
            if g['aggregation_method'] == 'sequence_identity' and g['similarity_cutoff'] == 50:
                g50[g['group_id']] = g50.get(g['group_id'], 0) + n
    if el < 30:
        return None
    ref = (e.get('refine') or [{}])[0] or {}
    xc = (e.get('exptl_crystal') or [{}])[0] or {}
    olig = 'unknown'
    for a in (e.get('assemblies') or [])[:1]:            # first biological assembly
        for s in a.get('rcsb_struct_symmetry') or []:
            if s.get('kind') == 'Global Symmetry':
                olig = s['oligomeric_state']
    olig_group = ('monomer' if olig == 'Monomer' else 'homo-oligomer' if olig.startswith('Homo')
                  else 'hetero-oligomer' if olig.startswith('Hetero') else 'unknown')
    host = max(hosts, key=hosts.get) if hosts else 'none/natural'
    return dict(
        id=e['rcsb_id'], res=res, helix=eh / el, sheet=es / el,
        mw=info.get('molecular_weight'), nres=el, meanlen=np.mean(plen),
        nchains=info.get('deposited_polymer_entity_instance_count'),
        has_na=(info.get('polymer_entity_count_nucleic_acid') or 0) > 0,
        year=int(e['rcsb_accession_info']['deposit_date'][:4]),
        rfree=ref.get('ls_R_factor_R_free'), method=phasing_method(ref.get('pdbx_method_to_determine_struct')),
        matthews=xc.get('density_Matthews'), solvent=xc.get('density_percent_sol'),
        sg=(e.get('symmetry') or {}).get('space_group_name_H_M'),
        sgproj=bool(e.get('pdbx_SG_project')), olig=olig_group,
        org=max(orgs, key=orgs.get) if orgs else 'unknown', hostc=host_class(host),
        ig=ig, membrane=mem, unobs=unobs / el,
        c30=max(g30, key=g30.get) if g30 else 'none_' + e['rcsb_id'],
        c50=max(g50, key=g50.get) if g50 else 'none_' + e['rcsb_id'])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--raw', default='data/raw_entries.json')
    ap.add_argument('--out', default='data/entries_table.csv')
    a = ap.parse_args()
    rows = [r for r in map(entry_row, json.load(open(a.raw, encoding='utf-8'))) if r]
    df = pd.DataFrame(rows)
    df['cls'] = np.where(df.helix >= 0.5, 'helix-rich', np.where(df.sheet >= 0.5, 'β-rich', 'mixed'))
    df.to_csv(a.out, index=False)
    print('usable entries:', len(df))
    print(df.cls.value_counts().to_string())
    print(f'Ig fraction {df.ig.mean():.4f}  membrane fraction {df.membrane.mean():.4f}')


if __name__ == '__main__':
    main()
