#!/usr/bin/env python3
"""Step 7 - Extended checks added in v1.1 (answers to the pre-submission review).

Input: data/entries_table_ext.csv from step 2b. Output: outputs/extended_results.json and
outputs/Fig2_effect_by_subgroup.png. The step-3 numbers are not changed.

 A  continuous    strand and helix fraction as continuous variables (Spearman; adjusted OLS per
                  +10 percentage points; median resolution by strand-fraction bin)
 B  thresholds    class cut-offs of 0.40, 0.50 and 0.60 (an entry needs the cut-off AND more helix
                  than strand, or vice versa)
 C  modelled      fractions computed over modelled residues only; and the original classes with the
                  unmodelled fraction added as a covariate
 D  CATH          an independent classification: CATH 'mainly beta' vs 'mainly alpha' entries
 E  Wilson B      log(Wilson B) by class, adjusted, without and with log(resolution) in the model
 F  collection    data-collection temperature and radiation source added to the adjusted model;
                  and the model refitted on cryo + synchrotron entries only
 G  mediators     the adjusted model without solvent content and space group, which may lie on the
                  causal path (total vs direct effect)
 H  pilot         refit with the entries of the exploratory pilot sample removed (needs --pilot-ids)
 I  bootstrap     2,000-resample CIs for Cliff's delta (all; 30% clusters) and the Hodges-Lehmann
                  shift (30% clusters)
 J  subgroups     Cliff's delta with 1,000-resample CIs by subgroup -> Figure 2 (forest plot)

Effects from OLS on log(y) are given as % change for beta-rich vs helix-rich (negative = smaller
value for beta-rich, i.e. better resolution or lower Wilson B). Cliff's delta > 0 means beta-rich
has the lower (better) value. Seeds are fixed, so the output is deterministic for a given table.

Usage
  python src/07_extended_analyses.py --table data/entries_table_ext.csv --out outputs/extended_results.json \
      --fig outputs/Fig2_effect_by_subgroup.png [--pilot-ids data/pilot_ids.json] [--quick]
--quick uses 200 bootstrap resamples (for testing only).
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, scipy.stats as S, statsmodels.formula.api as smf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from common import CLASSES, F_ADJUSTED, prepare, regression_frame, dedup
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

BETA = 'C(cls)[T.β-rich]'
rng = np.random.default_rng(7)
pct = lambda x: round(float(100 * (np.exp(x) - 1)), 2)


# ---------------------------------------------------------------- helpers
def cliffs_delta(h, b):
    """P(helix value > beta value) - P(<). Positive = beta-rich lower (better)."""
    if len(h) == 0 or len(b) == 0:
        return float('nan')
    u = S.mannwhitneyu(h, b).statistic
    return float(2 * u / (len(h) * len(b)) - 1)


def hl_shift(h, b, k=200_000):
    i = rng.integers(0, len(h), k); j = rng.integers(0, len(b), k)
    return float(np.median(h[i] - b[j]))


def boot_ci(stat, h, b, B):
    v = [stat(rng.choice(h, len(h)), rng.choice(b, len(b))) for _ in range(B)]
    return [round(float(np.percentile(v, 2.5)), 3), round(float(np.percentile(v, 97.5)), 3)]


def split(d, col='res'):
    return d.loc[d.cls == 'helix-rich', col].values, d.loc[d.cls == 'β-rich', col].values


def compare(d, col='res'):
    h, b = split(d, col)
    return dict(nH=int(len(h)), nB=int(len(b)), medH=round(float(np.median(h)), 3) if len(h) else None,
                medB=round(float(np.median(b)), 3) if len(b) else None,
                cliffs_delta=round(cliffs_delta(h, b), 3))


def with_cls(d, labels):
    d = d.copy()
    d['cls'] = pd.Categorical(labels, categories=CLASSES)
    return d


def fit(d, formula, term=BETA, cluster=False):
    dd = d.dropna(subset=[c for c in ('matthews', 'mw') if c in d.columns])
    dd = dd[dd.matthews.between(1.5, 6)] if 'matthews' in formula else dd
    if cluster:
        m = smf.ols(formula, dd).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(dd.c30)[0]})
    else:
        m = smf.ols(formula, dd).fit(cov_type='HC3')
    return dict(N=int(m.nobs), effect_pct=pct(m.params[term]),
                CI95=[pct(x) for x in m.conf_int().loc[term]], p=float(m.pvalues[term]))


def classify(helix, sheet, t):
    return np.where((helix >= t) & (helix > sheet), 'helix-rich',
                    np.where((sheet >= t) & (sheet > helix), 'β-rich', 'mixed'))


# ---------------------------------------------------------------- analyses
def part_continuous(df):
    r = {}
    for name, d in [('all', df), ('dedup30', dedup(df, 'c30', 0))]:
        rs, ps = S.spearmanr(d.sheet, d.res); rh, ph = S.spearmanr(d.helix, d.res)
        r['spearman_' + name] = dict(N=len(d), sheet_rho=round(float(rs), 4), sheet_p=float(ps),
                                     helix_rho=round(float(rh), 4), helix_p=float(ph))
    d = df.copy(); d['sheet10'] = 10 * d.sheet; d['helix10'] = 10 * d.helix
    f = F_ADJUSTED.replace('C(cls)', 'sheet10 + helix10')
    r['adjusted_per_10pp_strand'] = fit(d, f, 'sheet10')
    r['adjusted_per_10pp_helix'] = fit(d, f, 'helix10')
    r['adjusted_per_10pp_strand_cluster'] = fit(d, f, 'sheet10', cluster=True)
    bins = pd.cut(df.sheet, [-0.001, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0])
    r['median_res_by_strand_bin'] = {str(k): dict(N=int(len(v)), median=round(float(v.res.median()), 3))
                                     for k, v in df.groupby(bins, observed=True)}
    return r


def part_thresholds(df):
    r = {}
    for t in (0.4, 0.5, 0.6):
        d = with_cls(df, classify(df.helix, df.sheet, t))
        c = compare(d); c['adjusted'] = fit(d, F_ADJUSTED)
        c['dedup30'] = compare(dedup(d, 'c30', 0))
        r[f'{t:.2f}'] = c
    return r


def part_modelled(df):
    d = with_cls(df, df.cls_mod.values)
    r = {'reclassified': compare(d), 'reclassified_adjusted': fit(d, F_ADJUSTED),
         'n_changed_class': int((df.cls.astype(str) != df.cls_mod).sum()),
         'original_classes_plus_unobs_covariate': fit(df, F_ADJUSTED + ' + unobs'),
         'median_unobs_by_class': {c: round(float(df.loc[df.cls == c, 'unobs'].median()), 3) for c in CLASSES}}
    return r


def part_cath(df):
    lab = df.cath_cls.map({'mainly alpha': 'helix-rich', 'mainly beta': 'β-rich'}).fillna('mixed')
    d = with_cls(df, lab.values)
    r = {'crosstab_promotif_vs_cath': pd.crosstab(df.cls.astype(str), df.cath_cls).to_dict(),
         'mainly_beta_vs_mainly_alpha': compare(d), 'adjusted': fit(d, F_ADJUSTED),
         'dedup30': compare(dedup(d, 'c30', 0))}
    agree = df[df.cath_cls.isin(['mainly alpha', 'mainly beta'])]
    both = with_cls(agree, np.where((agree.cls.astype(str) == 'helix-rich') & (agree.cath_cls == 'mainly alpha'),
                                    'helix-rich', np.where((agree.cls.astype(str) == 'β-rich') &
                                                           (agree.cath_cls == 'mainly beta'), 'β-rich', 'mixed')))
    r['both_methods_agree'] = compare(both)
    return r


def part_wilson(df):
    d = df.dropna(subset=['wilsonB']).copy()
    d['logwb'] = np.log(d.wilsonB)
    r = {'N_with_wilsonB': int(len(d)), 'pct_with_wilsonB': round(100 * len(d) / len(df), 1),
         'by_class': {c: dict(N=int((d.cls == c).sum()), median=round(float(d.loc[d.cls == c, 'wilsonB'].median()), 1))
                      for c in CLASSES},
         'cliffs_delta_wilsonB': compare(d, 'wilsonB')['cliffs_delta'],
         'resolution_same_subset': compare(d)}
    fw = F_ADJUSTED.replace('logres ~', 'logwb ~')
    r['adjusted_logWilsonB'] = fit(d, fw)
    r['adjusted_logWilsonB_plus_logres'] = fit(d, fw + ' + logres')
    r['adjusted_logres_same_subset'] = fit(d, F_ADJUSTED)
    return r


def part_collection(df):
    f = F_ADJUSTED + ' + C(temp_grp) + C(source_grp)'
    sub = df[(df.temp_grp == 'cryo') & (df.source_grp == 'synchrotron')]
    return {'counts_temp': df.temp_grp.value_counts().to_dict(), 'counts_source': df.source_grp.value_counts().to_dict(),
            'adjusted_plus_temp_source': fit(df, f),
            'cryo_synchrotron_only': dict(compare(sub), adjusted=fit(sub, F_ADJUSTED))}


def part_mediators(df):
    dd = regression_frame(df)    # same rows for both models
    f_total = F_ADJUSTED.replace(' + C(sgc)', '').replace(' + matthews', '')
    return {'direct_effect_full_model': fit(dd, F_ADJUSTED), 'total_effect_without_matthews_spacegroup': fit(dd, f_total)}


def part_pilot(df, path):
    if not path:
        return {'status': 'not run: no --pilot-ids file given'}
    pilot = set(json.load(open(path, encoding='utf-8')))
    d = df[~df.id.isin(pilot)]
    return {'status': 'run', 'n_pilot_ids': len(pilot), 'n_removed': int(len(df) - len(d)),
            'comparison': compare(d), 'adjusted': fit(d, F_ADJUSTED),
            'dedup30': compare(dedup(d, 'c30', 0))}


def part_bootstrap(df, B):
    h, b = split(df)
    d30 = dedup(df, 'c30', 0); h3, b3 = split(d30)
    return {'B': B,
            'cliffs_delta_all': dict(value=round(cliffs_delta(h, b), 3), CI95=boot_ci(cliffs_delta, h, b, B)),
            'cliffs_delta_dedup30': dict(value=round(cliffs_delta(h3, b3), 3), CI95=boot_ci(cliffs_delta, h3, b3, B)),
            'HL_shift_dedup30_A': dict(value=round(hl_shift(h3, b3), 3), CI95=boot_ci(hl_shift, h3, b3, B)),
            'note': 'The full-set HL shift CI is not re-estimated: resolutions are reported in 0.01 A steps and '
                    'the full-set shift is the same 0.10 A in almost every resample.'}


def part_subgroups(df, B):
    groups = [('All entries', df), ('One per 30% cluster', dedup(df, 'c30', 0)), ('Without antibodies', df[~df.ig])]
    groups += [(f'Monomer', df[df.olig == 'monomer']), ('Homo-oligomer', df[df.olig == 'homo-oligomer']),
               ('Hetero-oligomer', df[df.olig == 'hetero-oligomer'])]
    t = pd.qcut(df.mw, 3, labels=['MW lowest third', 'MW middle third', 'MW highest third'])
    groups += [(str(k), v) for k, v in df.groupby(t, observed=True)]
    era = pd.cut(df.year, [0, 1999, 2009, 2019, 2100], labels=['Deposited before 2000', '2000-2009', '2010-2019', '2020 onwards'])
    groups += [(str(k), v) for k, v in df.groupby(era, observed=True)]
    groups += [('MR-phased', df[df.method == 'MR']), ('SAD/MAD-phased', df[df.method.isin(['SAD', 'MAD'])])]
    rows = []
    for name, d in groups:
        h, b = split(d)
        if len(h) < 30 or len(b) < 30:
            continue
        rows.append(dict(group=name, nH=int(len(h)), nB=int(len(b)), delta=round(cliffs_delta(h, b), 3),
                         CI95=boot_ci(cliffs_delta, h, b, B)))
    return rows


def forest_plot(rows, path, dpi):
    fig, ax = plt.subplots(figsize=(6.6, 0.36 * len(rows) + 1.1))
    y = np.arange(len(rows))[::-1]
    for yi, r in zip(y, rows):
        ax.plot(r['CI95'], [yi, yi], color='k', lw=1.2)
        ax.plot(r['delta'], yi, 'o', color='#00798c', ms=5)
        ax.text(1.02, yi, f"{r['nH']:,} / {r['nB']:,}", transform=ax.get_yaxis_transform(), va='center', fontsize=7.5)
    ax.axvline(0, color='grey', lw=0.8, ls='--')
    ax.set_yticks(y, [r['group'] for r in rows], fontsize=8.5)
    ax.set_xlabel("Cliff's δ (helix-rich vs β-rich resolution); > 0 means β-rich is better", fontsize=8.5)
    ax.text(1.02, 1.0, 'n helix / n β', transform=ax.transAxes, fontsize=7.5, va='bottom')
    ax.grid(axis='x', alpha=0.3)
    plt.tight_layout()
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    plt.savefig(path, dpi=dpi)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table_ext.csv')
    ap.add_argument('--out', default='outputs/extended_results.json')
    ap.add_argument('--fig', default='outputs/Fig2_effect_by_subgroup.png')
    ap.add_argument('--pilot-ids')
    ap.add_argument('--dpi', type=int, default=600)
    ap.add_argument('--quick', action='store_true')
    a = ap.parse_args()
    B_main, B_sub = (200, 200) if a.quick else (2000, 1000)
    df = prepare(pd.read_csv(a.table))
    out = {'N_total': len(df)}
    steps = [('A_continuous', lambda: part_continuous(df)), ('B_thresholds', lambda: part_thresholds(df)),
             ('C_modelled_residues', lambda: part_modelled(df)), ('D_CATH', lambda: part_cath(df)),
             ('E_WilsonB', lambda: part_wilson(df)), ('F_data_collection', lambda: part_collection(df)),
             ('G_mediators', lambda: part_mediators(df)), ('H_pilot_excluded', lambda: part_pilot(df, a.pilot_ids)),
             ('I_bootstrap', lambda: part_bootstrap(df, B_main)), ('J_subgroups', lambda: part_subgroups(df, B_sub))]
    for k, f in steps:
        print('running', k, flush=True)
        out[k] = f()
    forest_plot(out['J_subgroups'], a.fig, a.dpi)
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    json.dump(out, open(a.out, 'w', encoding='utf-8'), indent=1, ensure_ascii=False, default=str)
    print('results ->', a.out, ' figure ->', a.fig)


if __name__ == '__main__':
    main()
