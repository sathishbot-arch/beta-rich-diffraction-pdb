#!/usr/bin/env python3
"""Independent re-calculation of the headline numbers, compared with results.json.

This script does NOT import anything from src/. It recomputes from entries_table.csv with separate,
simple code (plain numpy least squares, a hand-written HC3 covariance, all-pairs Cliff's delta) and
compares each number with what step 3 wrote to results.json. If both agree, an error in one
implementation would have to be repeated exactly in the other, which is unlikely.

Optionally (--expected) it also compares your results.json with the archived expected_results/results.json,
which shows whether your run reproduces the published numbers.

Usage
  python tests/crosscheck_independent.py --table data/entries_table.csv --results outputs/results.json \
         --expected expected_results/results.json
Exit code 0 = all checks passed, 1 = at least one failed.
"""
import argparse, json, sys
import numpy as np, pandas as pd, patsy
from scipy import stats

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')

ok = True


def check(name, a, b, tol):
    global ok
    good = abs(a - b) <= tol
    ok &= good
    print(f"  [{'PASS' if good else 'FAIL'}] {name:<42} independent={a:<12.6g} results.json={b:<12.6g} tol={tol}")


def ols_hc3(y, X):
    """Plain least squares with HC3 standard errors (MacKinnon & White 1985)."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    h = np.einsum('ij,jk,ik->i', X, XtX_inv, X)
    meat = X.T @ (X * (e ** 2 / (1 - h) ** 2)[:, None])
    V = XtX_inv @ meat @ XtX_inv
    return b, np.sqrt(np.diag(V))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--results', default='outputs/results.json')
    ap.add_argument('--expected', default=None, help='expected_results/results.json (optional)')
    a = ap.parse_args()
    df = pd.read_csv(a.table)
    R = json.load(open(a.results, encoding='utf-8'))

    print('1. Counts and medians per class')
    check('N total', len(df), R['N_total'], 0)
    for c in ['helix-rich', 'mixed', 'β-rich']:
        x = df.loc[df.cls == c, 'res']
        check(f'N {c}', len(x), R['summary_all'][c]['N'], 0)
        check(f'median resolution {c} (Å)', float(np.median(x)), R['summary_all'][c]['median'], 0.0005)

    print("\n2. Helix-rich vs β-rich tests")
    h = df.loc[df.cls == 'helix-rich', 'res'].values
    b = df.loc[df.cls == 'β-rich', 'res'].values
    T = R['tests_all']['helix-rich vs β-rich']
    # Cliff's delta from sorted ranks (exact, no sampling): P(h>b) - P(h<b)
    b_sorted = np.sort(b)
    gt = np.searchsorted(b_sorted, h, side='left').sum()          # pairs with b < h
    lt = (len(b_sorted) - np.searchsorted(b_sorted, h, side='right')).sum()  # pairs with b > h
    cd = (gt - lt) / (len(h) * len(b))
    check("Cliff's delta", cd, T['cliffs_delta'], 0.0005)
    check('median difference (Å)', float(np.median(h) - np.median(b)), T['median_diff'], 0.0005)
    p_mwu = stats.mannwhitneyu(h, b, alternative='two-sided').pvalue
    check('Mann-Whitney log10(p)', np.log10(max(p_mwu, 1e-300)), np.log10(max(T['MWU_p'], 1e-300)), 0.01)
    kw = stats.kruskal(*[df.loc[df.cls == c, 'res'] for c in ['helix-rich', 'mixed', 'β-rich']]).statistic
    check('Kruskal-Wallis H', kw, R['tests_all']['kruskal_H'], 0.01)

    print('\n3. Unadjusted regression of log(resolution) on class (numpy least squares + hand HC3)')
    y = np.log(df.res.values)
    X = np.column_stack([np.ones(len(df)), (df.cls == 'mixed').values, (df.cls == 'β-rich').values]).astype(float)
    coef, se = ols_hc3(y, X)
    pct = lambda v: 100 * (np.exp(v) - 1)
    U = R['regression']['unadjusted']
    check('β-rich vs helix-rich (%)', pct(coef[2]), U['beta_vs_helix_pct'], 0.006)
    check('lower 95% CI (%)', pct(coef[2] - 1.959964 * se[2]), U['CI95'][0], 0.006)
    check('upper 95% CI (%)', pct(coef[2] + 1.959964 * se[2]), U['CI95'][1], 0.006)

    print('\n4. Adjusted regression (same covariates as common.py, solved with numpy, hand HC3)')
    d = df.copy()
    d = d.dropna(subset=['matthews', 'mw']); d = d[d.matthews.between(1.5, 6)].copy()
    # covariate definitions rebuilt here from the Methods text
    d['logres'] = np.log(d.res); d['logmw'] = np.log(d.mw); d['lognch'] = np.log(d.nchains.clip(lower=1))
    d['loglen'] = np.log(d.meanlen); d['yr'] = d.year.clip(lower=1985)
    top_sg = df.sg.value_counts().index[:12]; top_org = df.org.value_counts().index[:10]
    d['sgc'] = np.where(d.sg.isin(top_sg), d.sg, 'other'); d['orgc'] = np.where(d.org.isin(top_org), d.org, 'other')
    d['cls'] = pd.Categorical(d.cls, categories=['helix-rich', 'mixed', 'β-rich'])
    f = ('logres ~ C(cls) + logmw + lognch + loglen + C(olig) + C(sgc) + matthews + bs(yr,df=5) + C(method) '
         '+ sgproj + C(orgc) + C(hostc) + ig + membrane + has_na')
    yv, Xm = patsy.dmatrices(f, d, return_type='dataframe')
    coef, se = ols_hc3(yv.values.ravel(), Xm.values)
    j = list(Xm.columns).index('C(cls)[T.β-rich]')
    A = R['regression']['adjusted']
    check('N in adjusted model', len(d), A['N'], 0)
    check('β-rich vs helix-rich, adjusted (%)', pct(coef[j]), A['beta_vs_helix_pct'], 0.006)
    check('lower 95% CI (%)', pct(coef[j] - 1.959964 * se[j]), A['CI95'][0], 0.006)
    check('upper 95% CI (%)', pct(coef[j] + 1.959964 * se[j]), A['CI95'][1], 0.006)

    if a.expected:
        print('\n5. Your run vs the archived expected results')
        E = json.load(open(a.expected, encoding='utf-8'))
        check('N total', R['N_total'], E['N_total'], 0)
        for c in ['helix-rich', 'mixed', 'β-rich']:
            check(f'N {c}', R['summary_all'][c]['N'], E['summary_all'][c]['N'], 0)
            check(f'median {c}', R['summary_all'][c]['median'], E['summary_all'][c]['median'], 0)
        check("Cliff's delta", R['tests_all']['helix-rich vs β-rich']['cliffs_delta'],
              E['tests_all']['helix-rich vs β-rich']['cliffs_delta'], 0)
        check('adjusted effect (%)', R['regression']['adjusted']['beta_vs_helix_pct'],
              E['regression']['adjusted']['beta_vs_helix_pct'], 0)

    print(f"\n{'ALL CHECKS PASSED' if ok else 'SOME CHECKS FAILED'}")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
