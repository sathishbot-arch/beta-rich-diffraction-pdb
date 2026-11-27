#!/usr/bin/env python3
"""Step 6 - How much of the variation in log(resolution) each factor explains (Table S2).

For each factor: R² of a model with that factor alone, and the drop in R² when it is removed from
the fully adjusted model (drop-one delta R²). Run on all entries and on one random entry per 30%
sequence-identity cluster (seed 0). R-free is shown separately (sensitivity only).

Usage: python src/06_r2_decomposition.py --table data/entries_table.csv --out outputs/r2_decomposition.json
"""
import argparse,os,sys,json,numpy as np,pandas as pd,statsmodels.formula.api as smf
sys.path.insert(0,os.path.dirname(__file__))
from common import prepare, regression_frame, dedup, F_ADJUSTED
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles
BLOCKS={'Fold class':'C(cls)','Deposition year':'bs(yr,df=5)','Phasing method':'C(meth)',
 'Size (log MW, chains, chain length)':'logmw + lognch + loglen','Molecular weight alone':'logmw',
 'Oligomeric state':'C(olig)','Space group':'C(sgc)','Solvent content (Matthews)':'matthews',
 'Source organism':'C(orgc)','Expression host':'C(hostc)','Membrane flag':'membrane','Antibody flag':'ig',
 'Structural genomics flag':'sgproj','Nucleic acid flag':'has_na'}
FULL_TERMS=['C(cls)','logmw','lognch','loglen','C(olig)','C(sgc)','matthews','bs(yr,df=5)','C(meth)','sgproj','C(orgc)','C(hostc)','ig','membrane','has_na']
DROP={'Fold class':['C(cls)'],'Deposition year':['bs(yr,df=5)'],'Phasing method':['C(meth)'],'Size (log MW, chains, chain length)':['logmw','lognch','loglen'],
 'Oligomeric state':['C(olig)'],'Space group':['C(sgc)'],'Solvent content (Matthews)':['matthews'],'Source organism':['C(orgc)'],'Expression host':['C(hostc)'],
 'Membrane flag':['membrane'],'Antibody flag':['ig'],'Structural genomics flag':['sgproj'],'Nucleic acid flag':['has_na']}
def r2(d,rhs): return smf.ols('logres ~ '+rhs,d).fit().rsquared
def run(d):
    out={'N':len(d)}
    full=r2(d,' + '.join(FULL_TERMS)); out['full']=full
    out['single']={k:r2(d,v) for k,v in BLOCKS.items()}
    out['drop_one']={k:full-r2(d,' + '.join(t for t in FULL_TERMS if t not in v)) for k,v in DROP.items()}
    dr=d.dropna(subset=['rfree'])
    out['rfree']=dict(N=len(dr),single=r2(dr,'rfree'),full_plus_rfree=r2(dr,' + '.join(FULL_TERMS)+' + rfree'),full_same_rows=r2(dr,' + '.join(FULL_TERMS)))
    out['rfree']['fold_drop_with_rfree']=out['rfree']['full_plus_rfree']-r2(dr,' + '.join(t for t in FULL_TERMS if t!='C(cls)')+' + rfree')
    return out
ap=argparse.ArgumentParser();ap.add_argument('--table',default='data/entries_table.csv');ap.add_argument('--out',default='outputs/r2_decomposition.json');a=ap.parse_args()
df=prepare(pd.read_csv(a.table))
print('fold alone on all rows',r2(df,'C(cls)'),len(df))
res={'all':run(regression_frame(df)),'dedup30':run(regression_frame(dedup(df,'c30',0)))}
os.makedirs(os.path.dirname(a.out) or '.',exist_ok=True)
json.dump(res,open(a.out,'w',encoding='utf-8'),indent=1)
for k,v in res.items():
    print(k,'N',v['N'],'full %.4f'%v['full'])
    for b in BLOCKS: print('  %-38s single %.4f  drop %s'%(b,v['single'][b],'%.4f'%v['drop_one'][b] if b in v['drop_one'] else '-'))
    print('  rfree',{a:(round(b,4) if isinstance(b,float) else b) for a,b in v['rfree'].items()})
