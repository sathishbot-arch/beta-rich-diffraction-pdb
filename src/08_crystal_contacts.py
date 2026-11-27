#!/usr/bin/env python3
"""Step 8 - Which secondary-structure elements make the crystal contacts? (exploratory, added in v1.1)

Sample: helix-rich and beta-rich entries that are monomeric with ONE protein chain in the asymmetric
unit, no antibody, membrane or nucleic-acid flag, resolution <= 3.0 A; one random entry per 30%
sequence-identity cluster (seed 0); at most --max-per-class entries per class (random, seed 0).
With one chain per asymmetric unit, every contact with a symmetry mate is a lattice contact.

For each entry (coordinates downloaded from files.rcsb.org and cached in data/mmcif/):
  * hydrogens, waters, ligands and alternative conformations are removed (gemmi);
  * crystal-contact residues: any heavy atom within 4.0 A of an atom in a symmetry-related copy
    (gemmi ContactSearch, contacts inside the asymmetric unit ignored);
  * secondary structure from the deposited HELIX / SHEET (struct_conf / struct_sheet_range) records;
  * exposed residues: relative solvent accessibility >= 0.20 (freesasa, single chain, no symmetry mates).
Per entry it reports the share of contact residues that are strand / helix, the same shares among
exposed residues, and contact residues per 100 residues.

Summary (outputs/crystal_contacts_summary.json):
  per class: medians of contact density and strand / helix shares (contacts vs exposed surface);
  pooled enrichment = (strand share among contact residues) / (strand share among exposed residues);
  Mann-Whitney test of contact density between classes; Spearman of contact density with resolution;
  OLS of log(resolution) on class + log MW, without and with contact density, to see how much of the
  class difference contact density accounts for in this sample.

Usage
  python src/08_crystal_contacts.py --table data/entries_table.csv --out outputs/crystal_contacts.csv \
      --summary outputs/crystal_contacts_summary.json [--max-per-class 1500] [--threads 8]
  Test on local files: --local-files a.pdb b.cif  (prints per-file results, no download)
"""
import argparse, gzip, json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, scipy.stats as S
import gemmi, freesasa
import statsmodels.formula.api as smf

sys.path.insert(0, os.path.dirname(__file__))
from common import dedup
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

URL = 'https://files.rcsb.org/download/{}.cif.gz'
RSA_EXPOSED = 0.20
CONTACT_CUTOFF = 4.0
freesasa.setVerbosity(freesasa.silent)


def download(pdb_id, cache):
    path = os.path.join(cache, f'{pdb_id}.cif.gz')
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    import requests
    for attempt in range(4):
        try:
            r = requests.get(URL.format(pdb_id), timeout=60)
            if r.status_code == 200:
                open(path, 'wb').write(r.content)
                return path
            if r.status_code == 404:
                return None
        except Exception:
            pass
        time.sleep(2 * (attempt + 1))
    return None


def ss_labels(st, chain):
    """'H' / 'E' / '-' for each residue of the chain, from the deposited HELIX/SHEET records."""
    idx = {(r.seqid.num, r.seqid.icode): i for i, r in enumerate(chain)}
    lab = ['-'] * len(chain)

    def mark(start, end, code):
        if start.chain_name != chain.name:
            return
        a = idx.get((start.res_id.seqid.num, start.res_id.seqid.icode))
        b = idx.get((end.res_id.seqid.num, end.res_id.seqid.icode))
        if a is None or b is None:
            return
        for i in range(min(a, b), max(a, b) + 1):
            if code == 'E' or lab[i] == '-':
                lab[i] = code
    for h in st.helices:
        mark(h.start, h.end, 'H')
    for sh in st.sheets:
        for s in sh.strands:
            mark(s.start, s.end, 'E')
    return lab


def rsa(chain):
    """Relative solvent accessibility per residue index (freesasa, isolated chain)."""
    s = freesasa.Structure()
    keys = []
    for i, r in enumerate(chain):
        key = f'{i:d}'
        keys.append(key)
        for at in r:
            name = at.name if len(at.name) == 4 else ' ' + at.name.ljust(3)
            s.addAtom(name, r.name, key, 'A', at.pos.x, at.pos.y, at.pos.z)
    areas = freesasa.calc(s).residueAreas().get('A', {})
    out = []
    for k in keys:
        a = areas.get(k)
        v = a.relativeTotal if a is not None else float('nan')
        out.append(v if v == v and v < 10 else float('nan'))   # non-standard residues give NaN / huge
    return out


def analyse(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_hydrogens(); st.remove_ligands_and_waters(); st.remove_alternative_conformations()
    st.remove_empty_chains()
    model = st[0]
    prot = [ch for ch in model if ch.get_polymer().check_polymer_type() in
            (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD)]
    if len(prot) != 1 or len(model) != 1:
        return dict(status=f'skipped: {len(model)} chains after cleaning')
    chain = prot[0]
    if st.cell.volume < 10:
        return dict(status='skipped: no unit cell')
    lab = ss_labels(st, chain)
    r_sa = rsa(chain)
    ns = gemmi.NeighborSearch(model, st.cell, 6).populate()
    cs = gemmi.ContactSearch(CONTACT_CUTOFF)
    cs.ignore = gemmi.ContactSearch.Ignore.SameAsu
    idx = {(r.seqid.num, r.seqid.icode): i for i, r in enumerate(chain)}
    contact = set()
    for c in cs.find_contacts(ns):
        for p in (c.partner1, c.partner2):
            i = idx.get((p.residue.seqid.num, p.residue.seqid.icode))
            if i is not None:
                contact.add(i)
    n = len(chain)
    lab = np.array(lab); expo = np.array([v >= RSA_EXPOSED if v == v else False for v in r_sa])
    con = np.zeros(n, bool); con[list(contact)] = True
    share = lambda mask, code: float((lab[mask] == code).mean()) if mask.sum() else float('nan')
    return dict(status='ok', n_res=n, n_exposed=int(expo.sum()), n_contact=int(con.sum()),
                n_E=int((lab == 'E').sum()), n_H=int((lab == 'H').sum()),
                n_E_exposed=int(((lab == 'E') & expo).sum()), n_H_exposed=int(((lab == 'H') & expo).sum()),
                n_E_contact=int(((lab == 'E') & con).sum()), n_H_contact=int(((lab == 'H') & con).sum()),
                fE_all=share(np.ones(n, bool), 'E'), fH_all=share(np.ones(n, bool), 'H'),
                fE_exposed=share(expo, 'E'), fH_exposed=share(expo, 'H'),
                fE_contact=share(con, 'E'), fH_contact=share(con, 'H'),
                contact_per100=100 * con.sum() / n)


def summarize(df):
    ok = df[df.status == 'ok'].copy()
    out = {'n_attempted': int(len(df)), 'n_ok': int(len(ok)),
           'skipped_reasons': df.loc[df.status != 'ok', 'status'].value_counts().to_dict()}
    per = {}
    for c in ('helix-rich', 'β-rich'):
        v = ok[ok.cls == c]
        if not len(v):
            continue
        pooled = lambda num, den: float(v[num].sum() / v[den].sum()) if v[den].sum() else float('nan')
        sE_c, sE_x = pooled('n_E_contact', 'n_contact'), pooled('n_E_exposed', 'n_exposed')
        sH_c, sH_x = pooled('n_H_contact', 'n_contact'), pooled('n_H_exposed', 'n_exposed')
        rs = S.spearmanr(v.contact_per100, v.res)
        per[c] = dict(N=int(len(v)), median_res=round(float(v.res.median()), 3),
                      median_contact_per100=round(float(v.contact_per100.median()), 2),
                      pooled_strand_share_contacts=round(sE_c, 3), pooled_strand_share_exposed=round(sE_x, 3),
                      strand_enrichment_in_contacts=round(sE_c / sE_x, 3) if sE_x else None,
                      pooled_helix_share_contacts=round(sH_c, 3), pooled_helix_share_exposed=round(sH_x, 3),
                      helix_enrichment_in_contacts=round(sH_c / sH_x, 3) if sH_x else None,
                      spearman_contact_density_vs_res=[round(float(rs[0]), 3), float(rs[1])])
    out['by_class'] = per
    h = ok.loc[ok.cls == 'helix-rich', 'contact_per100']; b = ok.loc[ok.cls == 'β-rich', 'contact_per100']
    if len(h) and len(b):
        out['contact_density_MWU_p'] = float(S.mannwhitneyu(h, b).pvalue)
        u = S.mannwhitneyu(b, h).statistic
        out['contact_density_cliffs_delta_beta_gt_helix'] = round(float(2 * u / (len(h) * len(b)) - 1), 3)
        ok['logres'] = np.log(ok.res); ok['logmw'] = np.log(ok.mw)
        ok['cls'] = pd.Categorical(ok.cls, categories=['helix-rich', 'β-rich'])
        term = 'C(cls)[T.β-rich]'
        pct = lambda x: round(float(100 * (np.exp(x) - 1)), 2)
        m0 = smf.ols('logres ~ C(cls) + logmw', ok).fit(cov_type='HC3')
        m1 = smf.ols('logres ~ C(cls) + logmw + contact_per100', ok).fit(cov_type='HC3')
        out['class_effect_pct_without_contacts'] = dict(effect=pct(m0.params[term]), CI95=[pct(x) for x in m0.conf_int().loc[term]])
        out['class_effect_pct_with_contacts'] = dict(effect=pct(m1.params[term]), CI95=[pct(x) for x in m1.conf_int().loc[term]])
        out['contact_density_coef_pct_per_unit'] = dict(effect=pct(m1.params['contact_per100']),
                                                        CI95=[pct(x) for x in m1.conf_int().loc['contact_per100']])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--out', default='outputs/crystal_contacts.csv')
    ap.add_argument('--summary', default='outputs/crystal_contacts_summary.json')
    ap.add_argument('--cache', default='data/mmcif')
    ap.add_argument('--max-per-class', type=int, default=1500)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--local-files', nargs='*')
    a = ap.parse_args()

    if a.local_files:
        for f in a.local_files:
            print(f, json.dumps(analyse(f)))
        return

    df = pd.read_csv(a.table)
    sel = df[df.cls.isin(['helix-rich', 'β-rich']) & (df.olig == 'monomer') & (df.nchains == 1) &
             ~df.ig & ~df.membrane & ~df.has_na & (df.res <= 3.0)]
    sel = dedup(sel, 'c30', 0)
    sel = pd.concat([g.sample(min(len(g), a.max_per_class), random_state=0) for _, g in sel.groupby('cls')])
    print('selected', sel.cls.value_counts().to_dict(), flush=True)
    os.makedirs(a.cache, exist_ok=True)

    def work(row):
        path = download(row.id, a.cache)
        if path is None:
            return dict(id=row.id, status='download failed')
        try:
            return dict(id=row.id, **analyse(path))
        except Exception as ex:
            return dict(id=row.id, status=f'error: {type(ex).__name__}')

    rows = []
    with ThreadPoolExecutor(a.threads) as ex:
        for k, r in enumerate(ex.map(work, sel.itertuples())):
            rows.append(r)
            if k % 200 == 0:
                print(f'{k}/{len(sel)}', flush=True)
    res = sel[['id', 'cls', 'res', 'mw', 'c30']].merge(pd.DataFrame(rows), on='id')
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    res.to_csv(a.out, index=False)
    summ = summarize(res)
    json.dump(summ, open(a.summary, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
    print(json.dumps(summ, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()
