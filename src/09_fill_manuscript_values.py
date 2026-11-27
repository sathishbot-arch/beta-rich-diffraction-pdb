#!/usr/bin/env python3
"""Step 9 - Put the v1.1 numbers into the manuscript, so that no value is typed by hand.

The revised manuscript and SI contain tokens such as [[WB_ADJ]] (highlighted yellow). This script
reads the JSON outputs, formats each value, and replaces every token it can fill. Tokens it cannot
fill (for example the pilot-exclusion values when no --pilot-ids file was given) stay in place and
are listed at the end, so nothing is silently left out.

It also checks that the step-3 numbers still match expected_results/ (the 26 Nov 2026 snapshot).
If they do not (for example after a fresh download), it says so: the numbers already written in the
manuscript then need updating as well.

Usage
  python src/09_fill_manuscript_values.py --outputs outputs --list
  python src/09_fill_manuscript_values.py --outputs outputs \
      --docx Beta_Rich_Diffraction_Communication_v2.docx --out Beta_Rich_Diffraction_Communication_v2_filled.docx
"""
import argparse, json, math, os, re, sys
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

MINUS = '−'


def num(x, d=2):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return 'n/a'
    s = f'{x:.{d}f}'
    return s.replace('-', MINUS)


def ci(c, d=2):
    return f'{num(c[0], d)} to {num(c[1], d)}'


def pval(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return 'n/a'
    if p == 0:
        return '< 10⁻³⁰⁰'
    if p >= 0.001:
        return f'{p:.3f}'
    e = int(math.floor(math.log10(p))); m = p / 10 ** e
    sup = str(e).translate(str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return f'{m:.0f} × 10{sup}'


def thousands(n):
    return f'{int(n):,}'


def load(path):
    return json.load(open(path, encoding='utf-8')) if os.path.exists(path) else None


def build_values(od):
    v = {}
    ext = load(os.path.join(od, 'extended_results.json'))
    cc = load(os.path.join(od, 'crystal_contacts_summary.json'))
    if ext:
        A = ext['A_continuous']
        v['CONT_N'] = thousands(A['adjusted_per_10pp_strand']['N'])
        v['CONT_RATIO'] = num(A['adjusted_per_10pp_strand']['effect_pct'] / A['adjusted_per_10pp_helix']['effect_pct'], 1)
        v['SP30_SHEET_RHO'] = num(A['spearman_dedup30']['sheet_rho'], 3)
        v['SP30_HELIX_RHO'] = num(A['spearman_dedup30']['helix_rho'], 3)
        for k, key in [('CONT_STRAND', 'adjusted_per_10pp_strand'), ('CONT_HELIX', 'adjusted_per_10pp_helix'),
                       ('CONT_STRAND_CL', 'adjusted_per_10pp_strand_cluster')]:
            v[k + '_PCT'] = num(A[key]['effect_pct'], 2); v[k + '_CI'] = ci(A[key]['CI95'], 2)
        for b, r in A['median_res_by_strand_bin'].items():
            tag = re.sub(r'[^0-9]', '', b.split(',')[0])[:3] or 'X'
            v[f'BIN_{tag}_N'] = thousands(r['N']); v[f'BIN_{tag}_MED'] = num(r['median'], 2)
        for t in ('0.40', '0.60', '0.50'):
            r = ext['B_thresholds'][t]; tag = t.replace('0.', '')
            v[f'THR{tag}_NH'] = thousands(r['nH']); v[f'THR{tag}_NB'] = thousands(r['nB'])
            v[f'THR{tag}_DELTA'] = num(r['cliffs_delta'], 3)
            v[f'THR{tag}_ADJ'] = num(r['adjusted']['effect_pct']); v[f'THR{tag}_ADJ_CI'] = ci(r['adjusted']['CI95'])
            v[f'THR{tag}_D30'] = num(r['dedup30']['cliffs_delta'], 3)
            v[f'THR{tag}_ADJ_N'] = thousands(r['adjusted']['N'])
        C = ext['C_modelled_residues']
        v['MOD_NCHANGED'] = thousands(C['n_changed_class'])
        v['MOD_NH'] = thousands(C['reclassified']['nH']); v['MOD_NB'] = thousands(C['reclassified']['nB'])
        v['MOD_DELTA'] = num(C['reclassified']['cliffs_delta'], 3)
        v['MOD_ADJ'] = num(C['reclassified_adjusted']['effect_pct']); v['MOD_ADJ_CI'] = ci(C['reclassified_adjusted']['CI95'])
        v['MOD_ADJ_N'] = thousands(C['reclassified_adjusted']['N'])
        v['UNOBS_N'] = thousands(C['original_classes_plus_unobs_covariate']['N'])
        v['UNOBS_ADJ'] = num(C['original_classes_plus_unobs_covariate']['effect_pct'])
        v['UNOBS_ADJ_CI'] = ci(C['original_classes_plus_unobs_covariate']['CI95'])
        v['UNOBS_MED_H'] = num(100 * C['median_unobs_by_class']['helix-rich'], 1)
        v['UNOBS_MED_B'] = num(100 * C['median_unobs_by_class']['β-rich'], 1)
        D = ext['D_CATH']; m = D['mainly_beta_vs_mainly_alpha']
        v['CATH_NA'] = thousands(m['nH']); v['CATH_NB'] = thousands(m['nB'])
        v['CATH_MEDA'] = num(m['medH'], 2); v['CATH_MEDB'] = num(m['medB'], 2); v['CATH_DELTA'] = num(m['cliffs_delta'], 3)
        v['CATH_ADJ'] = num(D['adjusted']['effect_pct']); v['CATH_ADJ_CI'] = ci(D['adjusted']['CI95'])
        v['CATH_ADJ_N'] = thousands(D['adjusted']['N'])
        v['CATH30_DELTA'] = num(D['dedup30']['cliffs_delta'], 3)
        v['CATH_AGREE_NH'] = thousands(D['both_methods_agree']['nH']); v['CATH_AGREE_NB'] = thousands(D['both_methods_agree']['nB'])
        v['CATH_MB_MIXED'] = thousands(D['crosstab_promotif_vs_cath'].get('mainly beta', {}).get('mixed', 0))
        v['CATH_AGREE_DELTA'] = num(D['both_methods_agree']['cliffs_delta'], 3)
        E = ext['E_WilsonB']
        v['WB_N'] = thousands(E['N_with_wilsonB']); v['WB_PCTCOV'] = num(E['pct_with_wilsonB'], 1)
        v['WB_MEDH'] = num(E['by_class']['helix-rich']['median'], 1); v['WB_MEDB'] = num(E['by_class']['β-rich']['median'], 1)
        v['WB_DELTA'] = num(E['cliffs_delta_wilsonB'], 3)
        v['WB_ADJ'] = num(E['adjusted_logWilsonB']['effect_pct']); v['WB_ADJ_CI'] = ci(E['adjusted_logWilsonB']['CI95'])
        v['WB_ADJ_N'] = thousands(E['adjusted_logWilsonB']['N'])
        v['WB_ADJRES'] = num(E['adjusted_logWilsonB_plus_logres']['effect_pct'])
        v['WB_ADJRES_CI'] = ci(E['adjusted_logWilsonB_plus_logres']['CI95'])
        v['WB_RES_ADJ'] = num(E['adjusted_logres_same_subset']['effect_pct'])
        F = ext['F_data_collection']
        v['COLL_N'] = thousands(F['adjusted_plus_temp_source']['N'])
        v['COLL_ADJ'] = num(F['adjusted_plus_temp_source']['effect_pct']); v['COLL_ADJ_CI'] = ci(F['adjusted_plus_temp_source']['CI95'])
        cs = F['cryo_synchrotron_only']
        v['CRYO_N'] = thousands(cs['adjusted']['N']); v['CRYO_DELTA'] = num(cs['cliffs_delta'], 3)
        v['CRYO_ADJ'] = num(cs['adjusted']['effect_pct']); v['CRYO_ADJ_CI'] = ci(cs['adjusted']['CI95'])
        v['CRYO_NH'] = thousands(cs['nH']); v['CRYO_NB'] = thousands(cs['nB'])
        v['N_ROOMTEMP'] = thousands(F['counts_temp'].get('room', 0))
        v['N_XFEL'] = thousands(F['counts_source'].get('XFEL', 0))
        G = ext['G_mediators']
        v['TOTAL_N'] = thousands(G['total_effect_without_matthews_spacegroup']['N'])
        v['TOTAL_ADJ'] = num(G['total_effect_without_matthews_spacegroup']['effect_pct'])
        v['TOTAL_ADJ_CI'] = ci(G['total_effect_without_matthews_spacegroup']['CI95'])
        H = ext['H_pilot_excluded']
        if H.get('status') == 'run':
            v['PILOT_NREM'] = thousands(H['n_removed']); v['PILOT_DELTA'] = num(H['comparison']['cliffs_delta'], 3)
            v['PILOT_N'] = thousands(H['adjusted']['N'])
            v['PILOT_ADJ'] = num(H['adjusted']['effect_pct']); v['PILOT_ADJ_CI'] = ci(H['adjusted']['CI95'])
        I = ext['I_bootstrap']
        v['BOOT_DELTA_CI'] = ci(I['cliffs_delta_all']['CI95'], 3)
        v['BOOT30_DELTA_CI'] = ci(I['cliffs_delta_dedup30']['CI95'], 3)
        v['BOOT30_HL_CI'] = ci(I['HL_shift_dedup30_A']['CI95'], 2)
        v['BOOT_B'] = thousands(I['B'])
    if cc:
        h, b = cc['by_class'].get('helix-rich', {}), cc['by_class'].get('β-rich', {})
        v['CC_NOK'] = thousands(cc['n_ok']); v['CC_NATT'] = thousands(cc['n_attempted'])
        if h and b:
            v['CC_NH'] = thousands(h['N']); v['CC_NB'] = thousands(b['N'])
            v['CC_DENS_H'] = num(h['median_contact_per100'], 1); v['CC_DENS_B'] = num(b['median_contact_per100'], 1)
            v['CC_DENS_DELTA'] = num(cc['contact_density_cliffs_delta_beta_gt_helix'], 3)
            v['CC_DENS_P'] = pval(cc['contact_density_MWU_p'])
            v['CC_E_CONT_B'] = num(100 * b['pooled_strand_share_contacts'], 1)
            v['CC_E_EXP_B'] = num(100 * b['pooled_strand_share_exposed'], 1)
            v['CC_E_ENR_B'] = num(b['strand_enrichment_in_contacts'], 2)
            v['CC_H_CONT_H'] = num(100 * h['pooled_helix_share_contacts'], 1)
            v['CC_H_EXP_H'] = num(100 * h['pooled_helix_share_exposed'], 1)
            v['CC_H_ENR_H'] = num(h['helix_enrichment_in_contacts'], 2)
            v['CC_E_CONT_H'] = num(100 * h['pooled_strand_share_contacts'], 1)
            v['CC_E_EXP_H'] = num(100 * h['pooled_strand_share_exposed'], 1)
            v['CC_E_ENR_H'] = num(h['strand_enrichment_in_contacts'], 2)
            v['CC_H_CONT_B'] = num(100 * b['pooled_helix_share_contacts'], 1)
            v['CC_H_EXP_B'] = num(100 * b['pooled_helix_share_exposed'], 1)
            v['CC_H_ENR_B'] = num(b['helix_enrichment_in_contacts'], 2)
            v['CC_MEDRES_H'] = num(h['median_res'], 2); v['CC_MEDRES_B'] = num(b['median_res'], 2)
            v['CC_RHO_H'] = num(h['spearman_contact_density_vs_res'][0], 3)
            v['CC_RHO_B'] = num(b['spearman_contact_density_vs_res'][0], 3)
            v['CC_CLS_NO'] = num(cc['class_effect_pct_without_contacts']['effect'])
            v['CC_CLS_NO_CI'] = ci(cc['class_effect_pct_without_contacts']['CI95'])
            v['CC_CLS_WITH'] = num(cc['class_effect_pct_with_contacts']['effect'])
            v['CC_CLS_WITH_CI'] = ci(cc['class_effect_pct_with_contacts']['CI95'])
    return v


def core_values(od):
    """Numbers from steps 3, 4 and 6 that the text quotes (Table 1 and the tables of the SI are built from the JSON directly)."""
    v = {}
    r = load(os.path.join(od, 'results.json'))
    cr = load(os.path.join(od, 'cluster_robust.json'))
    r2 = load(os.path.join(od, 'r2_decomposition.json'))
    if r:
        sa, s30 = r['summary_all'], r['summary_dedup30']
        t, t30 = r['tests_all']['helix-rich vs β-rich'], r['tests_dedup30']['helix-rich vs β-rich']
        v['N_TOTAL'] = thousands(r['N_total'])
        for k, c in (('H', 'helix-rich'), ('M', 'mixed'), ('B', 'β-rich')):
            v['N_' + k] = thousands(sa[c]['N']); v['MED_' + k] = num(sa[c]['median'], 2)
            v['MED30_' + k] = num(s30[c]['median'], 2); v['N30_' + k] = thousands(s30[c]['N'])
        v['DELTA_ALL'] = num(t['cliffs_delta'], 3); v['DELTA30'] = num(t30['cliffs_delta'], 3)
        v['P_SUP'] = f"{round(100 * (1 + t['cliffs_delta']) / 2):d}"
        v['HL_ALL'] = num(t['HL_shift_A'], 2); v['HL30'] = num(t30['HL_shift_A'], 2)
        v['KS_D'] = num(t['KS_D'], 3); v['MWU_P'] = pval(t['MWU_p'])
        v['KW_H'] = f"{round(r['tests_all']['kruskal_H']):d}"
        v['DELTA_HM'] = num(r['tests_all']['helix-rich vs mixed']['cliffs_delta'], 2)
        sd = r['dedup30_20seeds']['cliff_range']; v['SEEDS_LO'] = num(sd[0], 2); v['SEEDS_HI'] = num(sd[1], 2)
        v['HELIX_PCT_RES'] = num(100 * r['overall']['helix_res_weighted'], 1)
        v['SHEET_PCT_RES'] = num(100 * r['overall']['sheet_res_weighted'], 1)
        v['SP_SHEET_RHO'] = num(r['spearman']['sheet'][0], 3); v['SP_HELIX_RHO'] = num(r['spearman']['helix'][0], 3)
        cp = r['confounder_profile']
        for key, fld, d in (('MR', 'pct_MR', 1), ('SADMAD', 'pct_SAD_MAD', 1), ('ECOLI', 'pct_Ecoli_host', 1),
                            ('EUK', 'pct_euk_host', 1), ('HUMAN', 'pct_human', 1), ('SG', 'pct_SGproject', 1),
                            ('MW', 'median_MW_kDa', 0), ('LEN', 'median_chain_len', 0), ('P2', 'pct_P212121', 1),
                            ('MATT', 'median_Matthews', 2), ('IG', 'pct_Ig', 1), ('MEM', 'pct_membrane', 1),
                            ('YEAR', 'median_year', 0)):
            v[f'CP_{key}_B'] = num(cp['β-rich'][fld], d); v[f'CP_{key}_H'] = num(cp['helix-rich'][fld], d)
        v['CP_IG_B0'] = num(cp['β-rich']['pct_Ig'], 0)
        ig = r['beta_Ig_vs_nonIg']; v['IG_MED'] = num(ig['Ig']['median'], 1); v['NONIG_MED'] = num(ig['nonIg']['median'], 1)
        ti = r['tests_no_Ig']['helix-rich vs β-rich']; v['NOIG_DELTA'] = num(ti['cliffs_delta'], 2); v['NOIG_HL'] = num(ti['HL_shift_A'], 2)
        v['MEM_MED'] = num(r['helix_mem_vs_nonmem']['mem']['median'], 1)
        g = r['regression']
        v['UNADJ'] = num(g['unadjusted']['beta_vs_helix_pct']); v['ADJ'] = num(g['adjusted']['beta_vs_helix_pct'])
        v['ADJ_CI'] = ci(g['adjusted']['CI95']); v['RFREE_ADJ'] = num(g['adjusted+Rfree(sensitivity)']['beta_vs_helix_pct'])
        var = [g[k]['beta_vs_helix_pct'] for k in g if k.startswith('adjusted') and 'Rfree' not in k]
        v['ADJ_RANGE_LO'] = num(max(var)); v['ADJ_RANGE_HI'] = num(min(var))
        v['ADJ30'] = num(g['adjusted_dedup30']['beta_vs_helix_pct'])
        v['ADJ_N'] = thousands(g['adjusted']['N']); v['ADJ30_N'] = thousands(g['adjusted_dedup30']['N'])
        v['MEDREG_A'] = num(g['median_regression_adjusted']['beta_vs_helix_A'], 3)
        v['MEDREG_A2'] = num(abs(g['median_regression_adjusted']['beta_vs_helix_A']), 2)
        st = r['stratified']
        o = st['olig']
        v['MONO_MEDB'] = num(o['monomer']['medB'], 2); v['MONO_MEDH'] = num(o['monomer']['medH'], 2)
        v['MONO_DELTA'] = num(o['monomer']['cliff'], 2); v['HOMO_DELTA'] = num(o['homo-oligomer']['cliff'], 2)
        v['HETERO_DELTA'] = num(o['hetero-oligomer']['cliff'], 2); v['HETERO_P'] = f"{o['hetero-oligomer']['p']:.2f}"
        mw = list(st['MW_tertile'].items())
        for i, (k, x) in enumerate(mw, 1):
            v[f'MWT{i}_DELTA'] = num(x['cliff'], 2)
        cuts = [float(re.findall(r'[\d.]+', k)[1]) for k, _ in mw[:2]]
        v['MWT_CUT1'] = f'{round(cuts[0]):d}'; v['MWT_CUT2'] = f'{round(cuts[1]):d}'
        yb = list(st['year_bin'].values())
        v['ERA0_DELTA'] = num(yb[0]['cliff'], 2); v['ERA_LAST_DELTA'] = num(yb[-1]['cliff'], 2)
        mid = [x['cliff'] for x in yb[1:-1]]; v['ERA_MID_LO'] = num(min(mid), 2); v['ERA_MID_HI'] = num(max(mid), 2)
        v['MR_DELTA'] = num(st['method']['MR']['cliff'], 2); v['SAD_DELTA'] = num(st['method']['SAD']['cliff'], 2)
    if cr:
        c = cr['cluster_robust_adjusted']; v['CR_CI'] = ci(c['CI95']); v['CR_NCL'] = thousands(c['n_clusters'])
        it = cr['class_x_logMW_interaction']; v['INT_P'] = pval(it['p_interaction'])
        for k, x in it['implied_pct_at_kDa'].items():
            v[f'INT_{k}'] = num(x, 0)
    if r2:
        a = r2['all']
        v['R2_FOLD'] = num(a['single']['Fold class'], 3); v['R2_FOLD_PCT'] = num(100 * a['single']['Fold class'], 1)
        v['R2_MW_PCT'] = num(100 * a['single']['Molecular weight alone'], 0)
        v['R2_SOLV_PCT'] = num(100 * a['single']['Solvent content (Matthews)'], 0)
        v['R2_YEAR_PCT'] = num(100 * a['single']['Deposition year'], 1)
        v['R2_PHASE_PCT'] = num(100 * a['single']['Phasing method'], 1)
        v['R2_SG_PCT'] = num(100 * a['single']['Space group'], 1)
        v['R2_FULL_PCT'] = num(100 * a['full'], 0)
        v['R2_FOLD_ADD_PCT'] = num(100 * a['drop_one']['Fold class'], 1)
    return v


def check_core(od, here):
    new = load(os.path.join(od, 'results.json'))
    old = load(os.path.join(here, '..', 'expected_results', 'results.json'))
    if not new or not old:
        return 'core check skipped (results.json not found)'
    same = (new['N_total'] == old['N_total'] and new['summary_all'] == old['summary_all']
            and new['regression']['adjusted'] == old['regression']['adjusted'])
    return ('core numbers match expected_results/ (same snapshot): the existing manuscript numbers stand'
            if same else 'WARNING: core numbers differ from expected_results/ (different snapshot?). '
                         'The numbers already in the manuscript must be updated from outputs/ too.')


def fill_docx(src, dst, values, figures):
    from docx import Document
    from docx.shared import Inches
    doc = Document(src)
    pat = re.compile(r'\[\[([A-Z0-9_]+)\]\]')
    left = set()

    def do_par(p):
        for run in p.runs:
            m = re.fullmatch(r'\s*\[\[(FIG\d)\]\]\s*', run.text)
            if m:
                path = figures.get(m.group(1))
                if path and os.path.exists(path):
                    run.text = ''
                    run.font.highlight_color = None
                    run.add_picture(path, width=Inches(6.0))
                else:
                    left.add(m.group(1))
                continue
            if '[[' not in run.text:
                continue
            def rep(m):
                k = m.group(1)
                if k in values:
                    return values[k]
                left.add(k); return m.group(0)
            new = pat.sub(rep, run.text)
            if new != run.text:
                run.text = new
                if not pat.search(new):
                    run.font.highlight_color = None
    for p in doc.paragraphs:
        do_par(p)
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    do_par(p)
    doc.save(dst)
    return sorted(left)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outputs', default='outputs')
    ap.add_argument('--docx', nargs='*', default=[])
    ap.add_argument('--out', nargs='*', default=[])
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--fig2', default=None, help='default: <outputs>/Fig2_effect_by_subgroup.png')
    a = ap.parse_args()
    vals = build_values(a.outputs)
    vals.update(core_values(a.outputs))
    print(check_core(a.outputs, os.path.dirname(os.path.abspath(__file__))))
    if a.list:
        for k in sorted(vals):
            print(f'{k:20s} {vals[k]}')
    if a.docx:
        outs = a.out or [d.replace('.docx', '_filled.docx') for d in a.docx]
        for src, dst in zip(a.docx, outs):
            figs = {'FIG2': a.fig2 or os.path.join(a.outputs, 'Fig2_effect_by_subgroup.png')}
            left = fill_docx(src, dst, vals, figs)
            print(f'{src} -> {dst}')
            print('  tokens left unfilled:', ', '.join(left) if left else 'none')


if __name__ == '__main__':
    main()
