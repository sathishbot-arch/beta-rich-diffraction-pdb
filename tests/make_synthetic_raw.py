#!/usr/bin/env python3
"""Make SYNTHETIC raw files with the same JSON layout as steps 1 and 1b, for a code smoke test only.

The values are random. Nothing produced from these files means anything, and none of it is used in
the manuscript. The point is to check that steps 2-7 run end to end without a network connection.

Usage: python tests/make_synthetic_raw.py --n 4000 --out-dir tests/tmp
"""
import argparse, json, os
import numpy as np

SG = ['P 21 21 21', 'P 1 21 1', 'C 1 2 1', 'P 21 21 2', 'P 1', 'P 43 21 2', 'I 2 2 2', 'P 61 2 2',
      'P 31 2 1', 'H 3', 'P 41 21 2', 'C 2 2 21', 'F 4 3 2', 'P 65']
ORG = ['Homo sapiens', 'Escherichia coli', 'Mus musculus', 'Saccharomyces cerevisiae', 'Thermus thermophilus',
       'Bos taurus', 'Rattus norvegicus', 'Arabidopsis thaliana', 'Gallus gallus', 'Bacillus subtilis', 'Danio rerio']
HOST = ['Escherichia coli', 'Spodoptera frugiperda', 'Homo sapiens', 'Komagataella pastoris', None]
METH = ['MOLECULAR REPLACEMENT', 'SAD', 'MAD', 'MIR', 'FOURIER SYNTHESIS', None, 'OTHER']
OLIG = ['Monomer', 'Homo 2-mer', 'Hetero 2-mer', 'Homo 4-mer']
SRC = ['SYNCHROTRON', 'ROTATING ANODE', 'FREE ELECTRON LASER', None]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=4000)
    ap.add_argument('--out-dir', default='tests/tmp')
    a = ap.parse_args()
    rng = np.random.default_rng(123)
    raw, extra = [], []
    for i in range(a.n):
        pid = f'T{i:05d}'
        fr = rng.dirichlet([2, 1.2, 1.5])          # helix, strand, other
        n_ent = int(rng.choice([1, 1, 1, 2]))
        unobs = float(rng.uniform(0, 0.15))
        ents, ex_ents = [], []
        for k in range(n_ent):
            L = int(rng.integers(60, 600))
            ig = rng.random() < 0.05
            ents.append({'rcsb_id': f'{pid}_{k + 1}',
                         'entity_poly': {'rcsb_entity_polymer_type': 'Protein', 'rcsb_sample_sequence_length': L},
                         'rcsb_polymer_entity': {'pdbx_description': 'Fab heavy chain' if ig else 'Some enzyme'},
                         'rcsb_entity_source_organism': [{'scientific_name': str(rng.choice(ORG))}],
                         'rcsb_entity_host_organism': ([{'scientific_name': h}] if (h := rng.choice(HOST)) else []),
                         'rcsb_polymer_entity_group_membership': [
                             {'group_id': f'G30_{int(rng.integers(0, a.n // 6))}', 'aggregation_method': 'sequence_identity', 'similarity_cutoff': 30},
                             {'group_id': f'G50_{int(rng.integers(0, a.n // 4))}', 'aggregation_method': 'sequence_identity', 'similarity_cutoff': 50}],
                         'rcsb_polymer_entity_annotation': ([{'type': 'OPM', 'name': 'x'}] if rng.random() < 0.04 else []),
                         'polymer_entity_instances': [{'rcsb_polymer_instance_feature_summary': [
                             {'type': 'HELIX_P', 'coverage': float(fr[0] * (1 - unobs))},
                             {'type': 'SHEET', 'coverage': float(fr[1] * (1 - unobs))},
                             {'type': 'UNOBSERVED_RESIDUE_XYZ', 'coverage': unobs}]}]})
            cath = '1' if fr[0] > 0.5 else '2' if fr[1] > 0.5 else str(rng.choice(['1', '2', '3']))
            ex_ents.append({'entity_poly': {'rcsb_entity_polymer_type': 'Protein', 'rcsb_sample_sequence_length': L},
                            'polymer_entity_instances': [{'rcsb_polymer_instance_annotation': [
                                {'type': 'CATH', 'annotation_id': f'{cath}.10.20.30', 'name': 'x',
                                 'annotation_lineage': [{'id': cath, 'name': 'c', 'depth': 1}]}]}]})
        base = 2.0 - 0.15 * fr[1] + rng.normal(0, 0.35)
        res = float(np.clip(round(base, 2), 0.8, 4.5))
        raw.append({'rcsb_id': pid,
                    'rcsb_entry_info': {'resolution_combined': [res], 'molecular_weight': float(rng.uniform(8, 300)),
                                        'deposited_polymer_monomer_count': 300, 'polymer_entity_count_protein': n_ent,
                                        'polymer_entity_count_nucleic_acid': int(rng.random() < 0.05),
                                        'deposited_polymer_entity_instance_count': int(rng.integers(1, 6))},
                    'rcsb_accession_info': {'deposit_date': f'{int(rng.integers(1990, 2027))}-05-01T00:00:00Z'},
                    'refine': [{'ls_R_factor_R_free': float(rng.uniform(0.15, 0.32)),
                                'pdbx_method_to_determine_struct': rng.choice(METH)}],
                    'exptl_crystal': [{'density_Matthews': float(rng.uniform(1.7, 4.0)), 'density_percent_sol': 50.0}],
                    'symmetry': {'space_group_name_H_M': str(rng.choice(SG))},
                    'pdbx_SG_project': [{'initial_of_center': 'X'}] if rng.random() < 0.05 else None,
                    'assemblies': [{'rcsb_struct_symmetry': [{'kind': 'Global Symmetry', 'oligomeric_state': str(rng.choice(OLIG))}]}],
                    'polymer_entities': ents})
        extra.append({'rcsb_id': pid,
                      'reflns': [{'B_iso_Wilson_estimate': float(10 * res + rng.normal(0, 5)) if rng.random() < 0.6 else None}],
                      'diffrn': [{'ambient_temp': float(rng.choice([100, 100, 100, 293]))}],
                      'diffrn_source': [{'source': rng.choice(SRC), 'type': 'x', 'pdbx_synchrotron_site': None}],
                      'polymer_entities': ex_ents})
    os.makedirs(a.out_dir, exist_ok=True)
    json.dump(raw, open(os.path.join(a.out_dir, 'raw_entries.json'), 'w'))
    json.dump(extra, open(os.path.join(a.out_dir, 'raw_extra.json'), 'w'))
    json.dump([r['rcsb_id'] for r in raw[:300]], open(os.path.join(a.out_dir, 'pilot_ids.json'), 'w'))
    print('synthetic files written to', a.out_dir)


if __name__ == '__main__':
    main()
