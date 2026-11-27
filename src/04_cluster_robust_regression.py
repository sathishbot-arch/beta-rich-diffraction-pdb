#!/usr/bin/env python3
"""Step 4 - Cluster-robust adjusted regression and class x molecular-weight interaction.

1. Fully adjusted OLS on log(resolution) (same formula as step 3) with standard errors clustered
   on the 30% sequence-identity group (c30), so homologous entries are not treated as independent.
2. Same model with a C(cls) x log(MW) interaction; prints the implied beta-rich vs helix-rich
   effect at 20, 53 and 170 kDa.

Usage: python src/04_cluster_robust_regression.py --table data/entries_table.csv --out outputs/cluster_robust.json
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf
sys.path.insert(0, os.path.dirname(__file__))
from common import F_ADJUSTED, prepare, regression_frame
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

BETA = 'C(cls)[T.β-rich]'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--out', default='outputs/cluster_robust.json')
    a = ap.parse_args()
    dd = regression_frame(prepare(pd.read_csv(a.table)))
    pct = lambda x: 100 * (np.exp(x) - 1)

    m = smf.ols(F_ADJUSTED, dd).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(dd.c30)[0]})
    cr = dict(N=int(m.nobs), n_clusters=int(dd.c30.nunique()), beta_vs_helix_pct=round(pct(m.params[BETA]), 2),
              CI95=[round(pct(x), 2) for x in m.conf_int().loc[BETA]], p=float(m.pvalues[BETA]))

    mi = smf.ols(F_ADJUSTED.replace('C(cls)', 'C(cls)*logmw'), dd).fit(cov_type='HC3')
    b0, b1 = mi.params[BETA], mi.params[BETA + ':logmw']
    inter = dict(beta_main=float(b0), beta_x_logmw=float(b1), p_interaction=float(mi.pvalues[BETA + ':logmw']),
                 implied_pct_at_kDa={str(k): round(pct(b0 + b1 * np.log(k)), 2) for k in (20, 53, 170)})

    out = {'cluster_robust_adjusted': cr, 'class_x_logMW_interaction': inter}
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    json.dump(out, open(a.out, 'w', encoding='utf-8'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
