#!/usr/bin/env python3
"""Known-answer validation of the statistics code (no network needed).

We take a table with the same columns as data/entries_table.csv, throw away its resolution values and
write in NEW resolution values where we choose the true beta-rich vs helix-rich effect ourselves. Then we
run the paper's own functions (ols() and cliffs_delta() from step 3, prepare() and the model formulas
from common.py) and check that they give back the effect we planted.

Checks
  1. Planted effect is recovered: mean estimate close to the truth (bias), and the 95% CI contains the
     truth in about 95% of replicates (coverage).
  2. Negative control: with NO planted effect, p < 0.05 in only about 5% of replicates (false positives).
  3. Confounding control: beta-rich rows get a smaller molecular weight, and molecular weight changes
     resolution. The unadjusted model should be biased; the adjusted model should recover the truth.
  4. Cliff's delta and Hodges-Lehmann helpers agree with brute-force (all-pairs) calculations.
  5. Class labels in the table follow the published rule (helix >= 0.50; else sheet >= 0.50; else mixed).

Each replicate k of a scenario uses its own random stream, numpy default_rng([scenario_seed, k]), so any
replicate can be re-run on its own and the result does not depend on how the run was split up.

Usage
  python tests/validate_known_answer.py --table tests/tmp/entries_table.csv            # synthetic table
  python tests/validate_known_answer.py --table data/entries_table.csv --reps 20       # your real table
                                                                                        # (covariates only;
                                                                                        #  real res ignored)
  # In a shell with a short time limit, add --reps-dir DIR --time-budget 35 and run the same command
  # again until it prints the summary; finished replicates are kept in DIR and skipped on the next call.
Exit code 0 = all checks passed, 1 = at least one failed, 2 = stopped early (time budget; run again).
"""
import argparse, importlib.util, json, os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', 'src')
sys.path.insert(0, SRC)
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
from common import F_UNADJUSTED, F_ADJUSTED, prepare  # noqa: E402

spec = importlib.util.spec_from_file_location('step3', os.path.join(SRC, '03_analyze_statistics.py'))
step3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(step3)

# (name, planted % effect, scenario seed, extra arguments for plant())
SCENARIOS = [('plain', -10, 11, {}), ('plain', -5, 12, {}), ('plain', -2, 13, {}), ('plain', 0, 14, {}),
             ('conf', -5, 21, dict(mw_factor=0.4, mw_coef=0.10))]


def plant(df, rng, pct, sd=0.25, mw_factor=1.0, mw_coef=0.0):
    """Return a copy of df with simulated resolution: log(res) = log(2) + log(1+pct/100)*[beta-rich]
    + mw_coef*log(mw) + noise.  mw_factor<1 shrinks the molecular weight of beta-rich rows (confounder)."""
    d = df.copy()
    isb = (d.cls == 'β-rich').values
    if mw_factor != 1.0:
        d.loc[isb, 'mw'] = d.loc[isb, 'mw'] * mw_factor
    logres = (np.log(2.0) + np.log(1 + pct / 100) * isb + mw_coef * (np.log(d.mw) - np.log(d.mw).mean())
              + rng.normal(0, sd, len(d)))
    d['res'] = np.round(np.exp(logres), 2).clip(0.5, 10)
    return d


def one_replicate(base, pct, seed, k, **kw):
    rng = np.random.default_rng([seed, k])
    d = prepare(plant(base, rng, pct, **kw))
    u, a = step3.ols(d, F_UNADJUSTED), step3.ols(d, F_ADJUSTED)
    return dict(rep=k, u=u['beta_vs_helix_pct'], uci=u['CI95'], up=u['p'],
                a=a['beta_vs_helix_pct'], aci=a['CI95'], ap=a['p'])


def run_all(base, reps, reps_dir, deadline):
    """Return {scenario key: list of replicate dicts}, or None if the time budget ran out."""
    res = {}
    for kind, pct, seed, kw in SCENARIOS:
        key = f'{kind}_{pct:g}'
        path = os.path.join(reps_dir, f'rep_{key}.jsonl') if reps_dir else None
        rows = [json.loads(l) for l in open(path, encoding='utf-8')] if path and os.path.exists(path) else []
        rows = rows[:reps]
        for k in range(len(rows), reps):
            if time.time() > deadline:
                return None
            r = one_replicate(base, pct, seed, k, **kw)
            rows.append(r)
            if path:
                with open(path, 'a', encoding='utf-8') as f:
                    f.write(json.dumps(r) + '\n')
        res[key] = rows
    return res


def summary(rows, pct):
    r = pd.DataFrame(rows)
    cov = lambda col: float(np.mean([lo <= pct <= hi for lo, hi in r[col]]))
    return dict(truth_pct=pct, reps=len(r),
                unadj_mean=round(r.u.mean(), 2), unadj_coverage=round(cov('uci'), 2),
                unadj_p_lt_05=round(float((r.up < .05).mean()), 2),
                adj_mean=round(r.a.mean(), 2), adj_sd=round(float(r.a.std()), 2),
                adj_coverage=round(cov('aci'), 2), adj_p_lt_05=round(float((r.ap < .05).mean()), 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='tests/tmp/entries_table.csv')
    ap.add_argument('--reps', type=int, default=100)
    ap.add_argument('--out', default='tests/tmp/validation_known_answer.json')
    ap.add_argument('--reps-dir', help='keep finished replicates here (JSONL) and resume from them')
    ap.add_argument('--time-budget', type=float, default=None, help='seconds; stop early and exit 2')
    a = ap.parse_args()
    t0 = time.time()
    deadline = t0 + a.time_budget if a.time_budget else float('inf')
    base = pd.read_csv(a.table)
    print(f'table: {a.table}  rows={len(base)}  classes={base.cls.value_counts().to_dict()}')
    if a.reps_dir:
        os.makedirs(a.reps_dir, exist_ok=True)
    reps = run_all(base, a.reps, a.reps_dir, deadline)
    if reps is None:
        print('time budget used up; finished replicates are saved. Run the same command again.')
        sys.exit(2)
    out, ok = {'table': a.table, 'reps': a.reps}, True

    def check(name, cond, detail):
        nonlocal ok
        ok &= bool(cond)
        print(f"  [{'PASS' if cond else 'FAIL'}] {name}: {detail}")
        out.setdefault('checks', []).append(dict(name=name, passed=bool(cond), detail=detail))

    # Monte Carlo tolerance: coverage from R reps has SE sqrt(.95*.05/R); allow ~3 SE
    tol_cov = 3 * np.sqrt(.95 * .05 / a.reps)
    tol_fp = 3 * np.sqrt(.05 * .95 / a.reps)

    print('\n1-2. Planted class effect, no confounding')
    for pct in [-10, -5, -2, 0]:
        s = summary(reps[f'plain_{pct:g}'], pct)
        out[f'planted_{pct}'] = s
        print(f'  truth {pct:+}%  -> adjusted mean {s["adj_mean"]:+.2f}% (SD {s["adj_sd"]:.2f})  '
              f'coverage {s["adj_coverage"]:.2f}  p<0.05 in {s["adj_p_lt_05"]:.0%} of runs')
        check(f'bias, truth {pct:+}%', abs(s['adj_mean'] - pct) < 0.6, f'mean {s["adj_mean"]:+.2f} vs {pct:+}')
        check(f'95% CI coverage, truth {pct:+}%', s['adj_coverage'] >= .95 - tol_cov, f'{s["adj_coverage"]:.2f}')
        if pct == 0:
            check('false-positive rate (no effect)', s['adj_p_lt_05'] <= .05 + tol_fp, f'{s["adj_p_lt_05"]:.2f}')

    print('\n3. Confounding by molecular weight (beta-rich rows given 0.4x MW; MW raises resolution value)')
    s = summary(reps['conf_-5'], -5)
    out['confounded_-5'] = s
    print(f'  truth -5%  -> unadjusted {s["unadj_mean"]:+.2f}% (coverage {s["unadj_coverage"]:.2f})   '
          f'adjusted {s["adj_mean"]:+.2f}% (coverage {s["adj_coverage"]:.2f})')
    check('unadjusted model is biased by the confounder', abs(s['unadj_mean'] + 5) > 3, f'{s["unadj_mean"]:+.2f}')
    check('adjusted model removes the confounder', abs(s['adj_mean'] + 5) < 0.6, f'{s["adj_mean"]:+.2f}')

    print("\n4. Effect-size helpers vs brute force")
    rng = np.random.default_rng(5)
    x = np.round(rng.normal(2.0, .4, 400), 2); y = np.round(rng.normal(1.9, .4, 300), 2)
    diff = x[:, None] - y[None, :]
    cd_bf = float((diff > 0).mean() - (diff < 0).mean())
    hl_bf = float(np.median(diff))
    cd = step3.cliffs_delta(x, y); hl = step3.hodges_lehmann(x, y)
    check("Cliff's delta = brute force", abs(cd - cd_bf) < 1e-9, f'{cd:.6f} vs {cd_bf:.6f}')
    check('Hodges-Lehmann = exact median of all pairs', abs(hl - hl_bf) <= 0.01, f'{hl:.3f} vs {hl_bf:.3f}')

    print('\n5. Classification rule')
    rule = np.where(base.helix >= .5, 'helix-rich', np.where(base.sheet >= .5, 'β-rich', 'mixed'))
    n_bad = int((rule != base.cls).sum())
    check('every row follows the 0.50 rule', n_bad == 0, f'{n_bad} mismatches')

    out['all_passed'] = ok
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    json.dump(out, open(a.out, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    print(f"\n{'ALL CHECKS PASSED' if ok else 'SOME CHECKS FAILED'}  -> {a.out}")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
