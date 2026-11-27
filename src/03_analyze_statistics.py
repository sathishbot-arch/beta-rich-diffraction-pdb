#!/usr/bin/env python3
"""Step 3 - All statistics reported in the communication.

Outputs one JSON file with:
  summary_*  : N, median, mean, IQR, fraction <= 2.0 A per class, for the full set and subsets
  tests_*    : Kruskal-Wallis; pairwise Mann-Whitney U, two-sample KS, Cliff's delta,
               Hodges-Lehmann shift (median of pairwise differences, estimated from 2e6 random pairs)
               with bootstrap 95% CI (300 resamples; full set and 30%-cluster sets only)
               Positive delta / shift = helix-rich (first class) has the larger, i.e. worse, resolution.
  dedup30_20seeds : range of median difference and delta over 20 random cluster representatives
  regression : OLS on log(resolution) with HC3 SEs (effect reported as % change, beta-rich vs helix-rich),
               unadjusted, fully adjusted, + R-free (sensitivity only; R-free tracks resolution),
               subsets (<=3.0 A, no Ig, no membrane, MR only, >=2010, 30%/50% dedup),
               and median (quantile 0.5) regression in Angstrom
  confounder_profile / confounder_p : how the classes differ in method, host, organism, size, etc.
  stratified : helix-rich vs beta-rich within phasing method, era, MW tertile, oligomeric state, host

Usage: python src/03_analyze_statistics.py --table data/entries_table.csv --out outputs/results.json
Random seeds are fixed (numpy default_rng(1); dedup seeds 0..19), so results are deterministic
for a given input table.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, scipy.stats as S, statsmodels.formula.api as smf
sys.path.insert(0, os.path.dirname(__file__))
from common import CLASSES, F_UNADJUSTED, F_ADJUSTED, prepare, dedup
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

rng = np.random.default_rng(1)   # NB: draw order matters for exact reproduction of the bootstrap CIs
BETA = 'C(cls)[T.β-rich]'
MIXED = 'C(cls)[T.mixed]'
PAIRS = [('helix-rich', 'β-rich'), ('helix-rich', 'mixed'), ('mixed', 'β-rich')]


def summarize(d):
    r = {}
    for c in CLASSES:
        x = d.loc[d.cls == c, 'res']
        r[c] = dict(N=int(len(x)), median=round(x.median(), 3), mean=round(x.mean(), 3),
                    q1=round(x.quantile(.25), 3), q3=round(x.quantile(.75), 3), frac_le2=round((x <= 2).mean(), 3))
    return r


def cliffs_delta(a, b):
    """P(a > b) - P(a < b), computed from the Mann-Whitney U statistic."""
    u = S.mannwhitneyu(a, b).statistic
    return 2 * u / (len(a) * len(b)) - 1


def hodges_lehmann(a, b, k=2_000_000):
    """Median of pairwise differences a_i - b_j, estimated from k random pairs."""
    i = rng.integers(0, len(a), k); j = rng.integers(0, len(b), k)
    return float(np.median(a[i] - b[j]))


def hodges_lehmann_ci(a, b, B=300):
    v = []
    for _ in range(B):
        v.append(hodges_lehmann(rng.choice(a, len(a)), rng.choice(b, len(b)), 200_000))
    return [round(float(np.percentile(v, 2.5)), 3), round(float(np.percentile(v, 97.5)), 3)]


def tests(d, ci=True):
    g = {c: d.loc[d.cls == c, 'res'].values for c in CLASSES}
    kw = S.kruskal(*g.values())
    r = {'kruskal_p': float(kw.pvalue), 'kruskal_H': float(kw.statistic)}
    for a, b in PAIRS:
        x, y = g[a], g[b]
        ks = S.ks_2samp(x, y)
        r[f'{a} vs {b}'] = dict(MWU_p=float(S.mannwhitneyu(x, y).pvalue), KS_p=float(ks.pvalue),
                                KS_D=round(float(ks.statistic), 3), cliffs_delta=round(cliffs_delta(x, y), 3),
                                HL_shift_A=round(hodges_lehmann(x, y), 3),
                                HL_CI95=hodges_lehmann_ci(x, y) if ci else None,
                                median_diff=round(float(np.median(x) - np.median(y)), 3))
    return r


def ols(d, formula):
    """OLS on log(resolution), HC3 SEs. Returns beta-rich vs helix-rich as % change in resolution."""
    dd = d
    if 'matthews' in formula:
        dd = dd.dropna(subset=['matthews', 'mw'])
        dd = dd[dd.matthews.between(1.5, 6)]
    if 'rfree' in formula:
        dd = dd.dropna(subset=['rfree'])
    m = smf.ols(formula, dd).fit(cov_type='HC3')
    pct = lambda x: round(100 * (np.exp(x) - 1), 2)
    return dict(N=int(m.nobs), beta_vs_helix_pct=pct(m.params[BETA]),
                CI95=[pct(x) for x in m.conf_int().loc[BETA]], p=float(m.pvalues[BETA]),
                mixed_vs_helix_pct=pct(m.params[MIXED]), mixed_p=float(m.pvalues[MIXED]), R2=round(m.rsquared, 3))


def median_regression(d, formula):
    """Quantile (median) regression on resolution in Angstrom; beta-rich vs helix-rich."""
    dd = d.dropna(subset=['matthews', 'mw']); dd = dd[dd.matthews.between(1.5, 6)]
    m = smf.quantreg(formula.replace('logres', 'res'), dd).fit(q=0.5, max_iter=5000)
    return dict(N=int(m.nobs), beta_vs_helix_A=round(m.params[BETA], 3),
                CI95=[round(x, 3) for x in m.conf_int().loc[BETA]], p=float(m.pvalues[BETA]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--out', default='outputs/results.json')
    a = ap.parse_args()
    df = prepare(pd.read_csv(a.table))
    out = {'N_total': len(df), 'summary_all': summarize(df), 'tests_all': tests(df)}

    # ---- subsets / robustness sets ----
    subsets = {'res<=3.0': df[df.res <= 3.0], 'no_Ig': df[~df.ig], 'no_membrane': df[~df.membrane],
               'no_Ig_no_membrane_no_NA': df[~df.ig & ~df.membrane & ~df.has_na],
               'dedup30': dedup(df, 'c30', 0), 'dedup50': dedup(df, 'c50', 0),
               'dedup30_noIg': dedup(df[~df.ig], 'c30', 0),
               'MR_only': df[df.method == 'MR'], 'year>=2010': df[df.year >= 2010]}
    for k, v in subsets.items():
        out['summary_' + k] = summarize(v)
        out['tests_' + k] = tests(v, ci=k.startswith('dedup30'))

    # ---- 30%-cluster deduplication repeated with 20 random representatives ----
    md, cd = [], []
    for s in range(20):
        v = dedup(df, 'c30', s)
        h = v.loc[v.cls == 'helix-rich', 'res'].values; b = v.loc[v.cls == 'β-rich', 'res'].values
        md.append(np.median(h) - np.median(b)); cd.append(cliffs_delta(h, b))
    out['dedup30_20seeds'] = dict(median_diff_range=[round(min(md), 3), round(max(md), 3)],
                                  cliff_range=[round(min(cd), 3), round(max(cd), 3)])

    # ---- regressions ----
    reg = {'unadjusted': ols(df, F_UNADJUSTED), 'adjusted': ols(df, F_ADJUSTED),
           'adjusted+Rfree(sensitivity)': ols(df, F_ADJUSTED + ' + rfree')}
    for k in ['res<=3.0', 'no_Ig', 'no_membrane', 'no_Ig_no_membrane_no_NA', 'dedup30', 'dedup50',
              'dedup30_noIg', 'year>=2010']:
        reg['adjusted_' + k] = ols(subsets[k], F_ADJUSTED)
    reg['adjusted_MR_only'] = ols(subsets['MR_only'], F_ADJUSTED.replace(' + C(meth)', ''))
    reg['median_regression_adjusted'] = median_regression(df, F_ADJUSTED)
    reg['median_regression_adjusted_dedup30'] = median_regression(subsets['dedup30'], F_ADJUSTED)
    out['regression'] = reg

    # ---- confounder profile per class ----
    prof = {}
    for c in CLASSES:
        v = df[df.cls == c]
        prof[c] = dict(
            N=len(v), pct_MR=round(100 * (v.method == 'MR').mean(), 1),
            pct_SAD_MAD=round(100 * v.method.isin(['SAD', 'MAD']).mean(), 1),
            pct_unreported_method=round(100 * (v.method == 'unreported').mean(), 1),
            pct_Ecoli_host=round(100 * (v.hostc == 'E. coli').mean(), 1),
            pct_natural=round(100 * (v.hostc == 'none/natural').mean(), 1),
            pct_euk_host=round(100 * v.hostc.isin(['insect', 'mammalian', 'yeast']).mean(), 1),
            pct_human=round(100 * (v.org == 'Homo sapiens').mean(), 1), pct_SGproject=round(100 * v.sgproj.mean(), 1),
            median_year=float(v.year.median()), pct_Ig=round(100 * v.ig.mean(), 1),
            pct_membrane=round(100 * v.membrane.mean(), 1), median_MW_kDa=round(v.mw.median(), 1),
            median_chain_len=round(v.meanlen.median(), 0), median_chains_ASU=float(v.nchains.median()),
            pct_monomer=round(100 * (v.olig == 'monomer').mean(), 1), median_Matthews=round(v.matthews.median(), 2),
            median_solvent=round(v.solvent.median(), 1), median_Rfree=round(v.rfree.median(), 3),
            pct_P212121=round(100 * (v.sg == 'P 21 21 21').mean(), 1),
            top_orgs=v.org.value_counts().head(4).to_dict())
    out['confounder_profile'] = prof
    cp = {}
    for name, flag in [('MR', df.method == 'MR'), ('Ecoli', df.hostc == 'E. coli'), ('Ig', df.ig),
                       ('membrane', df.membrane), ('SGproj', df.sgproj), ('P212121', df.sg == 'P 21 21 21')]:
        cp[name] = float(S.chi2_contingency(pd.crosstab(df.cls, flag))[1])
    cp['year_kruskal'] = float(S.kruskal(*[df.loc[df.cls == c, 'year'] for c in CLASSES]).pvalue)
    out['confounder_p'] = cp

    # ---- stratified helix-rich vs beta-rich comparisons ----
    strat = {}
    for name, grp in [('method', df.method), ('year_bin', pd.cut(df.year, [0, 1999, 2009, 2014, 2019, 2030])),
                      ('MW_tertile', pd.qcut(df.mw, 3)), ('olig', df.olig), ('host', df.hostc)]:
        s = {}
        for k, v in df.groupby(grp, observed=True):
            h = v.loc[v.cls == 'helix-rich', 'res']; b = v.loc[v.cls == 'β-rich', 'res']
            if len(h) >= 30 and len(b) >= 30:
                s[str(k)] = dict(nH=len(h), nB=len(b), medH=round(h.median(), 2), medB=round(b.median(), 2),
                                 diff=round(h.median() - b.median(), 2), cliff=round(cliffs_delta(h.values, b.values), 3),
                                 p=float(S.mannwhitneyu(h, b).pvalue))
        strat[name] = s
    out['stratified'] = strat

    b = df[df.cls == 'β-rich']; h = df[df.cls == 'helix-rich']
    out['beta_Ig_vs_nonIg'] = dict(Ig=dict(N=int(b.ig.sum()), median=round(b[b.ig].res.median(), 3)),
                                   nonIg=dict(N=int((~b.ig).sum()), median=round(b[~b.ig].res.median(), 3)))
    out['helix_mem_vs_nonmem'] = dict(mem=dict(N=int(h.membrane.sum()), median=round(h[h.membrane].res.median(), 3)),
                                      nonmem=dict(N=int((~h.membrane).sum()), median=round(h[~h.membrane].res.median(), 3)))
    out['spearman'] = dict(sheet=[round(x, 4) for x in S.spearmanr(df.sheet, df.res)],
                           helix=[round(x, 4) for x in S.spearmanr(df.helix, df.res)])
    out['overall'] = dict(helix_res_weighted=round((df.helix * df.nres).sum() / df.nres.sum(), 3),
                          sheet_res_weighted=round((df.sheet * df.nres).sum() / df.nres.sum(), 3))

    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    json.dump(out, open(a.out, 'w', encoding='utf-8'), indent=1, ensure_ascii=False, default=str)
    s = out['summary_all']; t = out['tests_all']['helix-rich vs β-rich']; d30 = out['summary_dedup30']
    print(f"N={out['N_total']}  medians helix/mixed/beta = {s['helix-rich']['median']}/{s['mixed']['median']}/{s['β-rich']['median']} A")
    print(f"Cliff's delta {t['cliffs_delta']}  HL {t['HL_shift_A']} A  MWU p={t['MWU_p']:.1e}")
    print(f"30% clusters helix/beta = {d30['helix-rich']['median']}/{d30['β-rich']['median']} A")
    print(f"adjusted {reg['adjusted']['beta_vs_helix_pct']}%  +Rfree {reg['adjusted+Rfree(sensitivity)']['beta_vs_helix_pct']}%")
    print('results ->', a.out)


if __name__ == '__main__':
    main()
