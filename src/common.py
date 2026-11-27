"""Shared definitions for steps 3-5: class order, covariate preparation, model formulas, dedup."""
import numpy as np
import pandas as pd
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

CLASSES = ['helix-rich', 'mixed', 'β-rich']

# Unadjusted and fully adjusted models for log(resolution).
#   logmw  : log molecular weight (kDa)        lognch : log chains in asymmetric unit
#   loglen : log mean protein chain length     olig   : monomer / homo- / hetero-oligomer
#   sgc    : space group (top 12 + other)      matthews: Matthews coefficient (1.5-6 kept)
#   bs(yr) : B-spline (5 df) of deposition year meth  : phasing method group
#   sgproj : structural genomics flag          orgc   : source organism (top 10 + other)
#   hostc  : expression host class             ig, membrane, has_na : flags
F_UNADJUSTED = 'logres ~ C(cls)'
F_ADJUSTED = ('logres ~ C(cls) + logmw + lognch + loglen + C(olig) + C(sgc) + matthews + bs(yr,df=5) '
              '+ C(meth) + sgproj + C(orgc) + C(hostc) + ig + membrane + has_na')


def prepare(df):
    """Add transformed covariates and make 'cls' an ordered categorical (helix-rich = reference)."""
    d = df.copy()
    d['logres'] = np.log(d.res)
    d['logmw'] = np.log(d.mw)
    d['lognch'] = np.log(d.nchains.clip(lower=1))
    d['loglen'] = np.log(d.meanlen)
    top_sg = d.sg.value_counts().index[:12]
    d['sgc'] = np.where(d.sg.isin(top_sg), d.sg, 'other')
    top_org = d.org.value_counts().index[:10]
    d['orgc'] = np.where(d.org.isin(top_org), d.org, 'other')
    d['yr'] = d.year.clip(lower=1985)
    d['meth'] = d.method
    d['cls'] = pd.Categorical(d.cls, categories=CLASSES)
    return d


def regression_frame(d):
    """Rows usable for the adjusted model (non-missing MW and a plausible Matthews coefficient)."""
    dd = d.dropna(subset=['matthews', 'mw'])
    return dd[dd.matthews.between(1.5, 6)]


def dedup(d, cluster_col, seed):
    """Keep one random entry per sequence-identity cluster ('c30' or 'c50')."""
    return d.sample(frac=1, random_state=seed).drop_duplicates(cluster_col)
